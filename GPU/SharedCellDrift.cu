#include <memory>

#include "Garfield/DeviceMemory.hh"
#include "Garfield/MicroscopicCascade.cuh"
#include "SharedDriftView.hh"
namespace Garfield::BatchDetail {
namespace {
using Cascade = MicroscopicCascade;
using ElectronState = MicroscopicBatch::Electron;
__global__ void query(FrozenView f, V* points, int count) {
  const int id = blockIdx.x * blockDim.x + threadIdx.x;
  if (id >= count) return;
  int last = -1;
  V E{};
  points[id] = f(points[id], last, E) == 1 ? E : V{NAN, NAN, NAN};
}
struct GPU final : SharedDevice {
  std::unique_ptr<Garfield::CudaMicroscopicBatch> engine;
  std::unique_ptr<Garfield::CudaMicroscopicCascade> full;
  Cascade::Tracks Transport(const Cascade::Tracks& seeds,
                            Garfield::CascadeOptions o) override {
    return full->Transport(seeds, f, o);
  }
  Buffer<V> nodes, points;
  Buffer<Tet> tet;
  Buffer<Box> tree;
  Buffer<int> map;
  Buffer<double> bias, delta;
  FrozenView f{};
  GPU(const MirrorMesh& g, const MicroscopicBatch* gas, const Cascade* c) {
    if (c)
      full.reset(new Garfield::CudaMicroscopicCascade(*c));
    else
      engine.reset(new Garfield::CudaMicroscopicBatch(*gas));
    f = {nodes.Copy(g.nodes),
         tet.Copy(g.tet),
         tree.Copy(g.tree),
         map.Copy(g.map),
         nullptr,
         nullptr,
         int(g.nodes.size()),
         int(g.tree.size()),
         int(g.tet.size()),
         g.geometry};
  }
  void UpdateField(const std::vector<double>& b,
                   const std::vector<double>& d) override {
    f.bias = bias.Copy(b);
    f.delta = delta.Copy(d);
  }
  void DriftElectrons(std::vector<ElectronState>& e, double end,
                      unsigned steps) override {
    engine->DriftElectronsBatch(e, f, end, steps);
  }
  void ElectricFields(std::vector<V>& p) override {
    points.Copy(p);
    query<<<(p.size() + 127) / 128, 128>>>(f, points.ptr, p.size());
    Garfield::BatchDetail::Check(cudaGetLastError());
    Garfield::BatchDetail::Check(cudaMemcpy(
        p.data(), points.ptr, p.size() * sizeof(V), cudaMemcpyDeviceToHost));
  }
};
}  // namespace
std::unique_ptr<SharedDevice> MakeSharedDevice(
    const MirrorMesh& mesh, const MicroscopicBatch* gas,
    const MicroscopicCascade* cascade) {
  return std::make_unique<GPU>(mesh, gas, cascade);
}
}  // namespace Garfield::BatchDetail
namespace Garfield {
bool GetDeviceMemory(size_t& available, size_t& total) {
  return cudaMemGetInfo(&available, &total) == cudaSuccess;
}
}  // namespace Garfield
