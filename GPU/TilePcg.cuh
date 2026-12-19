#pragma once
#include <cuda_runtime.h>

#include <cstdio>
#include <memory>
#include <string>

#include "Layout.hh"

namespace tilepcg {
constexpr int blockSize = 256;
constexpr int tiles = 42;
using Map = View<tiles>;
inline void checked(cudaError_t e) {
  if (e != cudaSuccess) throw std::runtime_error(cudaGetErrorString(e));
}
template <class T>
struct DeviceArray {
  T* data = nullptr;
  DeviceArray() = default;
  DeviceArray(const DeviceArray&) = delete;
  DeviceArray& operator=(const DeviceArray&) = delete;
  ~DeviceArray() {
    if (data) cudaFree(data);
  }
  void allocate(size_t n) { checked(cudaMalloc(&data, n * sizeof(T))); }
  void upload(const std::vector<T>& v) {
    allocate(v.size());
    checked(cudaMemcpy(data, v.data(), v.size() * sizeof(T),
                       cudaMemcpyHostToDevice));
  }
};

// Reduction shared by the dot product and paired residual norms.
template <bool both>
__device__ void reduce(double a, double b, double2* out) {
  __shared__ double2 s[blockSize / 32];
  const int i = threadIdx.x, lane = i % 32;
  for (int d = 16; d; d >>= 1) {
    a += __shfl_down_sync(0xffffffff, a, d);
    if (both) b += __shfl_down_sync(0xffffffff, b, d);
  }
  if (!lane) s[i / 32] = make_double2(a, b);
  __syncthreads();
  if (i < 32) {
    const double2 part = i < blockSize / 32 ? s[i] : make_double2(0., 0.);
    a = part.x;
    b = part.y;
    for (int d = blockSize / 64; d; d >>= 1) {
      a += __shfl_down_sync(0xffffffff, a, d);
      if (both) b += __shfl_down_sync(0xffffffff, b, d);
    }
    if (!i) *out = make_double2(a, b);
  }
}
__global__ void finish(const double2* src, int n, double2* dst) {
  double a = 0., b = 0.;
  for (int i = threadIdx.x; i < n; i += blockDim.x) {
    a += src[i].x;
    b += src[i].y;
  }
  reduce<true>(a, b, dst);
}
template <bool seam, bool warm>
__global__ void apply(Map mat, int start, int end, const double* __restrict__ p,
                      double* __restrict__ q, double2* partial) {
  const int i = start + blockIdx.x * blockDim.x + threadIdx.x;
  double dot = 0.;
  if (i < end) {
    double y = mat.product<seam>(i, p);
    if (warm)
      q[i] -= y;
    else {
      q[i] = y;
      dot = p[i] * y;
    }
  }
  if (!warm) reduce<false>(dot, 0., partial + blockIdx.x);
}
__global__ void norm(int n, const double* r, double2* partial) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  double v = i < n ? r[i] : 0.;
  reduce<false>(v * v, 0., partial + blockIdx.x);
}
// Compute r.r and r.M^-1.r together. Recreate z on the fly in updateP,
// saving a full vector allocation and its read/write round trip.
template <bool initial>
__global__ void update(Map mat, int n, double alpha, double* __restrict__ x,
                       double* __restrict__ r, double* __restrict__ p,
                       const double* __restrict__ q, double2* partial) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  double v = 0., z = 0.;
  if (i < n) {
    v = r[i];
    if (!initial) {
      x[i] += alpha * p[i];
      v -= alpha * q[i];
      r[i] = v;
    }
    z = v / mat.diagonal(i);
    if (initial) p[i] = z;
  }
  reduce<true>(v * v, v * z, partial + blockIdx.x);
}
__global__ void updateP(Map mat, int n, double beta,
                        const double* __restrict__ r, double* __restrict__ p) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) p[i] = r[i] / mat.diagonal(i) + beta * p[i];
}

class Solver {
  int n = 0, split = 0, blocks = 0;
  std::vector<int> perm;
  DeviceArray<int> row, col;
  DeviceArray<double> val, diag, x, r, p, q;
  DeviceArray<double2> partial, total;
  Map mat{};
  bool valid = false;
  static int grid(int n) { return (n + blockSize - 1) / blockSize; }
  double2 sum(int count) {
    finish<<<1, blockSize>>>(partial.data, count, total.data);
    checked(cudaGetLastError());
    double2 v;
    checked(cudaMemcpy(&v, total.data, sizeof(v), cudaMemcpyDeviceToHost));
    return v;
  }
  template <bool warm>
  int multiply(const double* src, double* dest) {
    int a = grid(split), b = grid(n - split);
    if (a)
      apply<false, warm>
          <<<a, blockSize>>>(mat, 0, split, src, dest, partial.data);
    if (b)
      apply<true, warm>
          <<<b, blockSize>>>(mat, split, n, src, dest, partial.data + a);
    checked(cudaGetLastError());
    return a + b;
  }

 public:
  bool setup(const SharedCellMatrix& m) {
    Layout<tiles> l;
    if (!l.build(m)) return false;
    perm.swap(l.perm);
    n = perm.size();
    split = tiles * l.interior;
    blocks = grid(n);
    row.upload(l.offsets);
    col.upload(l.cols);
    val.upload(l.values);
    diag.upload(l.diagonal);
    mat = {l.interior, l.paired, row.data, col.data, val.data, diag.data};
    x.allocate(n);
    r.allocate(n);
    p.allocate(n);
    q.allocate(n);
    partial.allocate(blocks + 1);
    total.allocate(1);
    return true;
  }
  bool solve(const std::vector<double>& rhs, std::vector<double>& sol,
             double tolerance, unsigned maxIt, unsigned& it, double& rel) {
    if (!n || rhs.size() != size_t(n) || !(tolerance > 0) || !maxIt)
      return false;
    const bool warm = valid;
    valid = false;
    it = 0;
    rel = 0.;
    std::vector<double> buf(n);
    for (int i = 0; i < n; ++i) buf[i] = rhs[perm[i]];
    checked(cudaMemcpy(r.data, buf.data(), n * sizeof(double),
                       cudaMemcpyHostToDevice));
    norm<<<blocks, blockSize>>>(n, r.data, partial.data);
    double b2 = sum(blocks).x;
    if (!std::isfinite(b2)) return false;
    if (!b2 || !warm) checked(cudaMemset(x.data, 0, n * sizeof(double)));
    if (!b2) {
      sol.assign(n, 0.);
      valid = true;
      return true;
    }
    if (warm) multiply<true>(x.data, r.data);
    update<true><<<blocks, blockSize>>>(mat, n, 0, x.data, r.data, p.data,
                                        q.data, partial.data);
    double2 stats = sum(blocks);
    const double goal = tolerance * tolerance * b2;
    while (stats.x > goal && it < maxIt) {
      if (!(stats.y > 0.) || !std::isfinite(stats.y)) return false;
      const double pq = sum(multiply<false>(p.data, q.data)).x;
      if (!(pq > 0.) || !std::isfinite(pq)) return false;
      const double rz = stats.y;
      update<false><<<blocks, blockSize>>>(mat, n, rz / pq, x.data, r.data,
                                           p.data, q.data, partial.data);
      stats = sum(blocks);
      ++it;
      if (stats.x > goal && it < maxIt)
        updateP<<<blocks, blockSize>>>(mat, n, stats.y / rz, r.data, p.data);
    }
    rel = std::sqrt(stats.x / b2);
    if (!(stats.x <= goal) || !std::isfinite(rel)) return false;
    checked(cudaMemcpy(buf.data(), x.data, n * sizeof(double),
                       cudaMemcpyDeviceToHost));
    sol.resize(n);
    for (int i = 0; i < n; ++i) sol[perm[i]] = buf[i];
    valid = true;
    return true;
  }
};
}  // namespace tilepcg
