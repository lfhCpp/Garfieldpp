#pragma once
#include <memory>

#include "Garfield/MicroscopicCascade.hh"

namespace Garfield {
/// A rectangular chain of mirrored tet2 cells, periodic along y.
/// The local x,y coordinates start at zero. The optional opaque wire plane
/// contains equally spaced y-parallel wires between x=0 and x=xMax.
struct MirrorGeometry {
  int columns = 0, layers = 1;
  double pitch = 0., xMax = 0., zMin = 0., zMax = 0.;
  double wirePitch = 0., wireZ = 0., wireRadius = 0.;
  double seamInset = 0., surfaceTolerance = 0., wireTolerance = 0.;
};
/// Nodes use cm and Garfield tet2 ordering. A negative neighbour means no
/// shortcut. Boxes are a preorder BVH with one-past-subtree escape indices.
/// Map is cell-major, same IDs as ComputeSharedCells (-1 for fixed nodes).
struct MirrorMesh {
  struct Tet {
    int node[10], nb[4];
  };
  struct Box {
    double lo[3], hi[3];
    int element, skip;
  };
  MirrorGeometry geometry;
  std::vector<MicroscopicBatch::Vec> nodes;
  std::vector<Tet> tet;
  std::vector<Box> tree;
  std::vector<int> map;
};
namespace BatchDetail {
class SharedDevice;
}
/// Transport in a frozen field. The mesh is owned by this object.
/// UpdateField copies the bias and space-charge potential (V) for each frame.
class SharedCellDrift {
 public:
  using Vec = MicroscopicBatch::Vec;
  using Electron = MicroscopicBatch::Electron;
  using Tracks = MicroscopicCascade::Tracks;
  enum class Mode { Primary, Cascade };
  SharedCellDrift(MediumMagboltz& gas, MirrorMesh mesh,
                  Mode mode = Mode::Primary);
  ~SharedCellDrift();
  void SetUseCuda(bool on = true);
  void UpdateField(const std::vector<double>& bias,
                   const std::vector<double>& delta);
  void DriftElectrons(std::vector<Electron>&, double end, unsigned steps = 512);
  Tracks Transport(const Tracks&, CascadeOptions options = {});
  void ElectricFields(std::vector<Vec>& points);
  static bool InWire(const MirrorGeometry&, double x, double z);
  static double Distance(const MirrorGeometry&, Vec point, Vec direction);

 private:
  void CheckReady() const;
  MirrorMesh m_mesh;
  std::unique_ptr<MicroscopicBatch> m_primary;
  std::unique_ptr<MicroscopicCascade> m_cascade;
  std::unique_ptr<BatchDetail::SharedDevice> m_gpu;
  std::vector<double> m_bias, m_delta;
  size_t m_size = 0;
  bool m_ready = false;
};
}  // namespace Garfield
