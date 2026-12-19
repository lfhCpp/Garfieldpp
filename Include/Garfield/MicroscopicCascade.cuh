#pragma once
#include "Garfield/MicroscopicBatch.cuh"
#include "Garfield/MicroscopicCascade.hh"
namespace Garfield {
namespace BatchDetail {
template <class Field>
__global__ void CascadeStep(MicroscopicCascade::Table t, Field f,
                            MicroscopicCascade::Queue q, const unsigned* ids,
                            unsigned n) {
  unsigned i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) t.process(ids ? ids[i] : i, f, q);
}
}  // namespace BatchDetail
class CudaMicroscopicCascade {
  using C = MicroscopicCascade;
  CudaMicroscopicBatch gas;
  BatchDetail::Buffer<C::State> states;
  BatchDetail::Buffer<C::Shell> shells;
  BatchDetail::Buffer<C::Channel> channels;
  BatchDetail::Buffer<double> profiles, cdf, ion;
  BatchDetail::Buffer<C::Track> tracks;
  BatchDetail::Buffer<unsigned> a, b;
  BatchDetail::Buffer<C::Counts> counts;
  C::Table t;

 public:
  explicit CudaMicroscopicCascade(const C& m) : gas(m.gas), t(m.View()) {
    t.electrons = gas.View();
    t.states = states.Copy(m.states);
    t.shells = shells.Copy(m.shells);
    t.channels = channels.Copy(m.channels);
    t.profiles = m.profiles.empty() ? nullptr : profiles.Copy(m.profiles);
    t.cdf = cdf.Copy(m.cdf);
    t.ion = ion.Copy(m.ion);
  }
  template <class Field>
  C::Tracks Transport(const C::Tracks& seeds, Field field,
                      CascadeOptions opt = {}) {
    using BatchDetail::Check;
    C::Check(seeds, opt);
    t.profiles = opt.trapping ? profiles.ptr : nullptr;
    if (seeds.empty()) return {};
    tracks.Reserve(opt.capacity);
    tracks.Copy(seeds);
    a.Reserve(opt.capacity);
    b.Reserve(opt.capacity);
    unsigned n = seeds.size();
    C::Counts c{n, 0, 0};
    unsigned *current = nullptr, *next = a.ptr;
    while (n) {
      c.next = 0;
      counts.Copy(&c, 1);
      C::Queue q{tracks.ptr, next, counts.ptr, opt};
      BatchDetail::CascadeStep<<<(n + 127) / 128, 128>>>(t, field, q, current,
                                                         n);
      Check(cudaGetLastError());
      Check(cudaMemcpy(&c, counts.ptr, sizeof(c), cudaMemcpyDeviceToHost));
      C::CheckError(c.error);
      current = next;
      next = current == a.ptr ? b.ptr : a.ptr;
      n = c.next;
    }
    C::Tracks out(c.total);
    Check(cudaMemcpy(out.data(), tracks.ptr, c.total * sizeof(C::Track),
                     cudaMemcpyDeviceToHost));
    return out;
  }
  template <class Field = C::Gap>
  static C::Tracks Run(MediumMagboltz& medium, const C::Tracks& seeds,
                       Field field = {}, CascadeOptions opt = {}) {
    return CudaMicroscopicCascade(C(medium, opt.trapping))
        .Transport(seeds, field, opt);
  }
};
}  // namespace Garfield
