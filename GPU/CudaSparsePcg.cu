#include "CudaSparsePcg.h"
#include "SharedCellMatrix.hh"
#include "TilePcg.cuh"

#include <cuda_runtime.h>

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <vector>

namespace Garfield {
namespace Numerics {
namespace LinAlg {
namespace {

constexpr int kBlockSize = 256;

bool Check(const cudaError_t status, const char* operation) {
  if (status == cudaSuccess) return true;
  std::cerr << "CudaSparsePcg: " << operation << ": "
            << cudaGetErrorString(status) << "\n";
  return false;
}

__global__ void SharedSpmv(const SharedCellView matrix, const double* x,
                           double* y, const size_t n) {
  const size_t row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row < n) y[row] = matrix.Row(static_cast<int>(row), x);
}

template <typename T>
bool Upload(T*& dst, const std::vector<T>& src, const char* label) {
  const size_t bytes = src.size() * sizeof(T);
  return Check(cudaMalloc(&dst, bytes), label) &&
         Check(cudaMemcpy(dst, src.data(), bytes, cudaMemcpyHostToDevice),
               label);
}

__global__ void Spmv(const int64_t* rowStart, const int* cols,
                     const double* vals, const double* x, double* y,
                     const size_t n) {
  const size_t row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row >= n) return;
  double sum = 0.;
  for (int64_t k = rowStart[row]; k < rowStart[row + 1]; ++k) {
    sum += vals[k] * x[cols[k]];
  }
  y[row] = sum;
}

__global__ void ResidualFromProduct(const double* rhs, const double* ax,
                                    double* residual, const size_t n) {
  const size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) residual[i] = rhs[i] - ax[i];
}

__global__ void DotPartial(const double* a, const double* b,
                           const size_t n, double* partial) {
  __shared__ double cache[kBlockSize];
  const unsigned int tid = threadIdx.x;
  double sum = 0.;
  const size_t first = static_cast<size_t>(blockIdx.x) * blockDim.x + tid;
  const size_t stride = static_cast<size_t>(gridDim.x) * blockDim.x;
  for (size_t i = first; i < n; i += stride) sum += a[i] * b[i];
  cache[tid] = sum;
  __syncthreads();
  for (unsigned int offset = blockDim.x / 2; offset > 0; offset >>= 1) {
    if (tid < offset) cache[tid] += cache[tid + offset];
    __syncthreads();
  }
  if (tid == 0) partial[blockIdx.x] = cache[0];
}

__global__ void SumPartial(const double* partial, const size_t n,
                           double* result) {
  __shared__ double cache[kBlockSize];
  const unsigned int tid = threadIdx.x;
  double sum = 0.;
  for (size_t i = tid; i < n; i += blockDim.x) sum += partial[i];
  cache[tid] = sum;
  __syncthreads();
  for (unsigned int offset = blockDim.x / 2; offset > 0; offset >>= 1) {
    if (tid < offset) cache[tid] += cache[tid + offset];
    __syncthreads();
  }
  if (tid == 0) *result = cache[0];
}

__global__ void ApplyJacobi(const double* residual, const double* diagonal,
                            double* preconditioned, const size_t n) {
  const size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) preconditioned[i] = residual[i] / diagonal[i];
}

__global__ void UpdateXResidual(double* x, double* residual, const double* p,
                                const double* q, const double alpha,
                                const size_t n) {
  const size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) {
    x[i] += alpha * p[i];
    residual[i] -= alpha * q[i];
  }
}

__global__ void UpdateDirection(double* p, const double* z,
                                const double beta, const size_t n) {
  const size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) p[i] = z[i] + beta * p[i];
}

}  // namespace

struct CudaSparsePcg::Impl {
  std::unique_ptr<tilepcg::Solver> tiled;
  size_t n = 0;
  bool hasSolution = false;
  size_t nBlocks = 0;
  SharedCellView view{};
  int *offset = nullptr, *ids = nullptr, *head = nullptr, *next = nullptr;
  int64_t* rowStart = nullptr;
  int* cols = nullptr;
  double* vals = nullptr;
  double* diagonal = nullptr;
  double* b = nullptr;
  double* x = nullptr;
  double* r = nullptr;
  double* z = nullptr;
  double* p = nullptr;
  double* q = nullptr;
  double* partial = nullptr;
  double* scalar = nullptr;

  ~Impl() {
    if (offset) cudaFree(offset);
    if (ids) cudaFree(ids);
    if (head) cudaFree(head);
    if (next) cudaFree(next);
    if (rowStart) cudaFree(rowStart);
    if (cols) cudaFree(cols);
    if (vals) cudaFree(vals);
    if (diagonal) cudaFree(diagonal);
    if (b) cudaFree(b);
    if (x) cudaFree(x);
    if (r) cudaFree(r);
    if (z) cudaFree(z);
    if (p) cudaFree(p);
    if (q) cudaFree(q);
    if (partial) cudaFree(partial);
    if (scalar) cudaFree(scalar);
  }

  bool AllocateWorkspace(const std::vector<double>& diag) {
    const size_t bytes = n * sizeof(double);
    return Upload(diagonal, diag, "upload diagonal") &&
           Check(cudaMalloc(&b, bytes), "allocate rhs") &&
           Check(cudaMalloc(&x, bytes), "allocate solution") &&
           Check(cudaMalloc(&r, bytes), "allocate residual") &&
           Check(cudaMalloc(&z, bytes), "allocate z") &&
           Check(cudaMalloc(&p, bytes), "allocate p") &&
           Check(cudaMalloc(&q, bytes), "allocate q") &&
           Check(cudaMalloc(&partial, nBlocks * sizeof(double)),
                 "allocate reduction workspace") &&
           Check(cudaMalloc(&scalar, sizeof(double)), "allocate scalar");
  }

  void Multiply(const double* input) const {
    if (offset) {
      SharedSpmv<<<nBlocks, kBlockSize>>>(view, input, q, n);
    } else {
      Spmv<<<nBlocks, kBlockSize>>>(rowStart, cols, vals, input, q, n);
    }
  }

  bool Dot(const double* a, const double* other, double& result) const {
    DotPartial<<<nBlocks, kBlockSize>>>(a, other, n, partial);
    if (!Check(cudaGetLastError(), "launch dot reduction")) return false;
    SumPartial<<<1, kBlockSize>>>(partial, nBlocks, scalar);
    if (!Check(cudaGetLastError(), "launch final reduction")) return false;
    return Check(cudaMemcpy(&result, scalar, sizeof(double),
                            cudaMemcpyDeviceToHost),
                 "copy dot product");
  }
};

CudaSparsePcg::CudaSparsePcg() : m_impl(std::make_unique<Impl>()) {}
CudaSparsePcg::~CudaSparsePcg() = default;

bool CudaSparsePcg::Compute(const size_t n,
                            const std::vector<size_t>& rowStart,
                            const std::vector<int>& cols,
                            const std::vector<double>& vals) {
  if (n == 0 || rowStart.size() != n + 1 || cols.size() != vals.size() ||
      rowStart.back() != vals.size()) {
    std::cerr << "CudaSparsePcg::Compute: invalid CSR matrix.\n";
    return false;
  }
  int device = 0;
  if (!Check(cudaGetDevice(&device), "get active device")) return false;
  cudaDeviceProp properties{};
  if (!Check(cudaGetDeviceProperties(&properties, device),
             "get device properties")) return false;
  std::cout << "CudaSparsePcg: using " << properties.name << ", n=" << n
            << ", nnz=" << vals.size() << "\n";

  m_impl = std::make_unique<Impl>();
  m_impl->n = n;
  m_impl->nBlocks = (n + kBlockSize - 1) / kBlockSize;
  std::vector<int64_t> offsets(n + 1);
  for (size_t i = 0; i <= n; ++i) offsets[i] = rowStart[i];
  std::vector<double> diagonal(n, 0.);
  for (size_t i = 0; i < n; ++i) {
    for (size_t k = rowStart[i]; k < rowStart[i + 1]; ++k) {
      if (cols[k] == static_cast<int>(i)) diagonal[i] = vals[k];
    }
    if (!(diagonal[i] > 0.) || !std::isfinite(diagonal[i])) {
      std::cerr << "CudaSparsePcg::Compute: invalid diagonal at row " << i
                << ".\n";
      return false;
    }
  }

  return Upload(m_impl->rowStart, offsets, "upload row offsets") &&
         Upload(m_impl->cols, cols, "upload column indices") &&
         Upload(m_impl->vals, vals, "upload matrix values") &&
         m_impl->AllocateWorkspace(diagonal);
}

bool CudaSparsePcg::ComputeSharedCells(const SharedCellMatrix& matrix) {
  m_impl = std::make_unique<Impl>();
  auto& d = *m_impl;
  d.n = matrix.head.size();
  d.nBlocks = (d.n + kBlockSize - 1) / kBlockSize;
  const auto* opt = std::getenv("GARFIELD_TILE_PCG");
  if (opt && std::string(opt) == "1" && matrix.width > 0 &&
      matrix.ids.size() == size_t(tilepcg::tiles) * matrix.width) {
    try {
      auto candidate = std::make_unique<tilepcg::Solver>();
      if (candidate->setup(matrix)) {
        d.tiled = std::move(candidate);
        std::cout << "CudaSparsePcg: using packed FP64 mirror cells.\n";
        return true;
      }
    } catch (const std::exception& e) {
      std::cerr << "CudaSparsePcg: setup failed: " << e.what() << "\n";
      m_impl = std::make_unique<Impl>();
      return false;
    }
  }
  if (!Upload(d.offset, matrix.offset, "upload local offsets") ||
      !Upload(d.cols, matrix.column, "upload local columns") ||
      !Upload(d.vals, matrix.value, "upload local values") ||
      !Upload(d.ids, matrix.ids, "upload cell maps") ||
      !Upload(d.head, matrix.head, "upload row heads") ||
      !Upload(d.next, matrix.next, "upload row links")) return false;
  d.view = {matrix.width, d.offset, d.cols, d.ids, d.head, d.next, d.vals};
  return d.AllocateWorkspace(matrix.diagonal);
}

bool CudaSparsePcg::Solve(const std::vector<double>& rhs,
                          std::vector<double>& solution,
                          const double tolerance,
                          const unsigned int maxIterations,
                          unsigned int& iterations,
                          double& relativeResidual) const {
  if (m_impl->n == 0 || rhs.size() != m_impl->n || tolerance <= 0. ||
      maxIterations == 0) {
    std::cerr << "CudaSparsePcg::Solve: invalid solver state or input.\n";
    return false;
  }
  const size_t n = m_impl->n;
  if (m_impl->tiled) {
    try {
      return m_impl->tiled->solve(rhs, solution, tolerance, maxIterations,
                                  iterations, relativeResidual);
    } catch (const std::exception& e) {
      std::cerr << "CudaSparsePcg: packed solve failed: " << e.what() << "\n";
      return false;
    }
  }
  const bool useWarmStart = m_impl->hasSolution;
  // If this solve fails, the partially updated vector must not be mistaken for
  // a converged initial guess on a subsequent call.
  m_impl->hasSolution = false;
  iterations = 0;
  relativeResidual = 0.;
  if (!Check(cudaMemcpy(m_impl->b, rhs.data(), n * sizeof(double),
                        cudaMemcpyHostToDevice), "copy rhs")) return false;

  double bnorm2 = 0.;
  if (!m_impl->Dot(m_impl->b, m_impl->b, bnorm2)) return false;
  if (bnorm2 == 0.) {
    if (!Check(cudaMemset(m_impl->x, 0, n * sizeof(double)), "clear zero solution")) return false;
    solution.assign(n, 0.);
    m_impl->hasSolution = true;
    return true;
  }

  double residual2 = bnorm2;
  if (useWarmStart) {
    // Reuse the previous solution, but recompute the residual for this RHS.
    m_impl->Multiply(m_impl->x);
    if (!Check(cudaGetLastError(), "launch warm-start residual SpMV")) return false;
    ResidualFromProduct<<<m_impl->nBlocks, kBlockSize>>>(
        m_impl->b, m_impl->q, m_impl->r, n);
    if (!Check(cudaGetLastError(), "initialize warm-start residual") ||
        !m_impl->Dot(m_impl->r, m_impl->r, residual2)) return false;
  } else {
    if (!Check(cudaMemset(m_impl->x, 0, n * sizeof(double)), "clear solution") ||
        !Check(cudaMemcpy(m_impl->r, m_impl->b, n * sizeof(double),
                          cudaMemcpyDeviceToDevice), "initialize residual")) {
      return false;
    }
  }
  if (!(residual2 >= 0.) || !std::isfinite(residual2)) return false;
  const double target2 = tolerance * tolerance * bnorm2;
  relativeResidual = std::sqrt(residual2 / bnorm2);
  if (residual2 <= target2) {
    solution.resize(n);
    if (!Check(cudaMemcpy(solution.data(), m_impl->x, n * sizeof(double),
                          cudaMemcpyDeviceToHost), "copy warm-start solution")) return false;
    m_impl->hasSolution = true;
    if (std::getenv("GARFIELD_CUDA_SOLVER_VERBOSE")) {
      std::cout << "CudaSparsePcg::Solve: warm-start converged in 0 iterations; "
                << "relative residual=" << relativeResidual << ".\n";
    }
    return true;
  }

  ApplyJacobi<<<m_impl->nBlocks, kBlockSize>>>(m_impl->r, m_impl->diagonal,
                                               m_impl->z, n);
  if (!Check(cudaGetLastError(), "apply initial preconditioner") ||
      !Check(cudaMemcpy(m_impl->p, m_impl->z, n * sizeof(double),
                        cudaMemcpyDeviceToDevice), "initialize direction")) {
    return false;
  }

  double rz = 0.;
  if (!m_impl->Dot(m_impl->r, m_impl->z, rz) || !(rz > 0.) || !std::isfinite(rz)) return false;
  bool converged = false;
  for (unsigned int iter = 0; iter < maxIterations && !converged; ++iter) {
    m_impl->Multiply(m_impl->p);
    if (!Check(cudaGetLastError(), "launch CSR matrix-vector product")) {
      return false;
    }
    double pq = 0.;
    if (!m_impl->Dot(m_impl->p, m_impl->q, pq) || !(pq > 0.) ||
        !std::isfinite(pq)) {
      std::cerr << "CudaSparsePcg::Solve: non-positive p.Ap.\n";
      return false;
    }
    const double alpha = rz / pq;
    UpdateXResidual<<<m_impl->nBlocks, kBlockSize>>>(
        m_impl->x, m_impl->r, m_impl->p, m_impl->q, alpha, n);
    if (!Check(cudaGetLastError(), "update solution and residual") ||
        !m_impl->Dot(m_impl->r, m_impl->r, residual2)) return false;
    iterations = iter + 1;
    relativeResidual = std::sqrt(residual2 / bnorm2);
    if (residual2 <= target2) {
      converged = true;
      break;
    }
    ApplyJacobi<<<m_impl->nBlocks, kBlockSize>>>(m_impl->r, m_impl->diagonal,
                                                 m_impl->z, n);
    if (!Check(cudaGetLastError(), "apply Jacobi preconditioner")) return false;
    double rzNew = 0.;
    if (!m_impl->Dot(m_impl->r, m_impl->z, rzNew) || !(rzNew >= 0.) ||
        !std::isfinite(rzNew)) return false;
    const double beta = rzNew / rz;
    UpdateDirection<<<m_impl->nBlocks, kBlockSize>>>(
        m_impl->p, m_impl->z, beta, n);
    if (!Check(cudaGetLastError(), "update search direction")) return false;
    rz = rzNew;
  }

  solution.resize(n);
  if (!Check(cudaMemcpy(solution.data(), m_impl->x, n * sizeof(double),
                        cudaMemcpyDeviceToHost), "copy solution")) return false;
  if (!converged) {
    std::cerr << "CudaSparsePcg::Solve: no convergence after " << iterations
              << " iterations; relative residual=" << relativeResidual << ".\n";
    return false;
  }
  m_impl->hasSolution = true;
  if (std::getenv("GARFIELD_CUDA_SOLVER_VERBOSE")) {
    std::cout << "CudaSparsePcg::Solve: converged in " << iterations
              << " iterations; relative residual=" << relativeResidual << ".\n";
  }
  return true;
}

}  // namespace LinAlg
}  // namespace Numerics
}  // namespace Garfield
