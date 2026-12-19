#pragma once
#include <cuda_runtime.h>

#include <climits>
#include <stdexcept>
#include <string>

#include "Garfield/MicroscopicBatch.hh"

namespace Garfield {
namespace BatchDetail {
inline void Check(cudaError_t code) {
  if (code != cudaSuccess)
    throw std::runtime_error(std::string("MicroscopicBatch: ") +
                             cudaGetErrorString(code));
}
template <class T>
class Buffer {
 public:
  T* ptr = nullptr;
  size_t capacity = 0;
  Buffer() = default;
  Buffer(const Buffer&) = delete;
  Buffer& operator=(const Buffer&) = delete;
  ~Buffer() {
    if (ptr) cudaFree(ptr);
  }
  void Reserve(size_t n) {
    if (n <= capacity) return;
    if (ptr) Check(cudaFree(ptr));
    ptr = nullptr;
    capacity = 0;
    Check(cudaMalloc(&ptr, n * sizeof(T)));
    capacity = n;
  }
  T* Copy(const T* src, size_t n) {
    Reserve(n);
    Check(cudaMemcpy(ptr, src, n * sizeof(T), cudaMemcpyHostToDevice));
    return ptr;
  }
  T* Copy(const std::vector<T>& v) { return Copy(v.data(), v.size()); }
};
template <class Field>
__global__ void Step(MicroscopicBatch::Table table, Field field,
                     MicroscopicBatch::Electron* state, const int* ids,
                     int count, int* active, int* size, double end,
                     unsigned steps) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= count) return;
  const int id = ids ? ids[i] : i;
  auto p = state[id];
  if (!p.status) table.advance(p, field, end, steps);
  if (!p.status && p.collisions >= 100000000u)
    p.status = StatusCalculationAbandoned;
  if (!p.status) active[atomicAdd(size, 1)] = id;
  state[id] = p;
}
}  // namespace BatchDetail
/// Allocate for the requested batch only. Keep the gas tables resident.
/// Non-owning field views must contain device pointers. Results retain input
/// order.
class CudaMicroscopicBatch {
  using Electron = MicroscopicBatch::Electron;
  BatchDetail::Buffer<double> rates, cdf, cut, par;
  BatchDetail::Buffer<MicroscopicBatch::Level> levels;
  BatchDetail::Buffer<int> a, b, count;
  BatchDetail::Buffer<Electron> particles;
  MicroscopicBatch::Table tab;

 public:
  MicroscopicBatch::Table View() const { return tab; }
  explicit CudaMicroscopicBatch(const MicroscopicBatch& gas) : tab(gas.View()) {
    const size_t n = size_t(tab.terms) * tab.bins;
    // Append local majorants without changing the host Table ABI.
    std::vector<double> bounded(2 * tab.bins);
    for (int i = 0; i < tab.bins; ++i) {
      bounded[i] = tab.rates[i];
      double top = 0.;
      for (int j = i - TableRadius; j <= i + TableRadius; ++j)
        if (j >= 0 && j < tab.bins) top = fmax(top, tab.rates[j]);
      bounded[tab.bins + i] = top > 0. ? top : tab.limit;
    }
    tab.rates = rates.Copy(bounded);
    tab.levels = levels.Copy(tab.levels, tab.terms);
    tab.cdf = cdf.Copy(tab.cdf, n);
    tab.cut = cut.Copy(tab.cut, n);
    tab.par = par.Copy(tab.par, n);
    count.Reserve(1);
  }
  template <class Field>
  void DriftElectronsBatch(std::vector<Electron>& electrons, Field field,
                           double end, unsigned steps = 512) {
    using BatchDetail::Check;
    if (electrons.empty()) return;
    if (electrons.size() > INT_MAX - 256 || !steps || steps > 4096)
      throw std::invalid_argument("invalid CUDA batch size or segment");
    int left = int(electrons.size());
    particles.Copy(electrons);
    a.Reserve(left);
    b.Reserve(left);
    int* current = nullptr;
    int* next = a.ptr;
    while (left > 0) {
      Check(cudaMemset(count.ptr, 0, sizeof(int)));
      BatchDetail::Step<<<(left + 127) / 128, 128>>>(tab, field, particles.ptr,
                                                     current, left, next,
                                                     count.ptr, end, steps);
      Check(cudaGetLastError());
      Check(cudaMemcpy(&left, count.ptr, sizeof(int), cudaMemcpyDeviceToHost));
      current = next;
      next = current == a.ptr ? b.ptr : a.ptr;
    }
    Check(cudaMemcpy(electrons.data(), particles.ptr,
                     electrons.size() * sizeof(Electron),
                     cudaMemcpyDeviceToHost));
  }
};
}  // namespace Garfield
