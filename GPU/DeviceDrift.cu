#include <algorithm>

#include "DeviceDrift.hh"
#include "Garfield/ComponentComsol.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/MicroscopicBatch.cuh"

namespace Garfield::BatchDetail {
namespace {
using V = MicroscopicBatch::Vec;
struct Tet {
  int node[10];
};
struct Bounds {
  double lo[3], hi[3];
  int leaf, skip;
  void include(V p) {
    double a[] = {p.x, p.y, p.z};
    for (int j = 0; j < 3; ++j) {
      lo[j] = std::min(lo[j], a[j]);
      hi[j] = std::max(hi[j], a[j]);
    }
  }
};
struct View {
  const V* nodes;
  const Tet* tet;
  const Bounds* boxes;
  const double* potential;
  int count;
  double lo[3], hi[3];
  bool periodic[3], mirror[3];

  __host__ __device__ static V cross(V a, V b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z,
            a.x * b.y - a.y * b.x};
  }
  // Invert the quadratic isoparametric map, then differentiate the nodal
  // potential with the same inverse Jacobian. Node order is Garfield's.
  __host__ __device__ bool sample(int id, V p, V& E) const {
    const int* n = tet[id].node;
    V origin = nodes[n[0]], x = nodes[n[1]] - origin, y = nodes[n[2]] - origin,
      z = nodes[n[3]] - origin;
    V q = p - origin;
    double det = x.dot(cross(y, z));
    if (fabs(det) < 1.e-25) return false;
    double t[4] = {0., q.dot(cross(y, z)) / det, q.dot(cross(z, x)) / det,
                   q.dot(cross(x, y)) / det};
    t[0] = 1. - t[1] - t[2] - t[3];
    const int I[] = {0, 0, 0, 1, 1, 2}, J[] = {1, 2, 3, 2, 3, 3};
    V inv[3];
    for (int iter = 0;; ++iter) {
      V r = p, g[4];
      for (int k = 0; k < 4; k++) {
        V a = nodes[n[k]];
        r = r - a * (t[k] * (2 * t[k] - 1));
        g[k] = a * (4 * t[k] - 1);
      }
      for (int k = 0; k < 6; k++) {
        int i = I[k], j = J[k];
        V a = nodes[n[k + 4]] * 4.;
        r = r - a * (t[i] * t[j]);
        g[i] = g[i] + a * t[j];
        g[j] = g[j] + a * t[i];
      }
      V a = g[1] - g[0], b = g[2] - g[0], c = g[3] - g[0];
      det = a.dot(cross(b, c));
      if (!(fabs(det) > 1.e-25)) return false;
      inv[0] = cross(b, c) * (1. / det);
      inv[1] = cross(c, a) * (1. / det);
      inv[2] = cross(a, b) * (1. / det);
      if (r.dot(r) < 1.e-27) break;
      if (iter >= 10) return false;
      for (int k = 0; k < 3; ++k) t[k + 1] += inv[k].dot(r);
      t[0] = 1. - t[1] - t[2] - t[3];
    }
    for (int k = 0; k < 4; ++k)
      if (!(t[k] >= -1.e-10 && t[k] <= 1. + 1.e-10)) return false;
    double g[4];
    for (int k = 0; k < 10; k++) {
      const double v = potential[n[k]];
      if (k < 4)
        g[k] = v * (4 * t[k] - 1);
      else {
        int i = I[k - 4], j = J[k - 4];
        g[i] += 4 * v * t[j];
        g[j] += 4 * v * t[i];
      }
    }
    E = inv[0] * (g[0] - g[1]) + inv[1] * (g[0] - g[2]) +
        inv[2] * (g[0] - g[3]);
    return true;
  }
  __host__ __device__ int operator()(V pos, int& last, V& E) const {
    double x[] = {pos.x, pos.y, pos.z}, sign[] = {1., 1., 1.};
    for (int i = 0; i < 3; ++i) {
      if (!periodic[i] && !mirror[i]) continue;
      const double width = hi[i] - lo[i];
      const double k = floor((x[i] - lo[i]) / width);
      x[i] -= width * k;
      if (mirror[i] && fmod(fabs(k), 2.) != 0.) {
        x[i] = hi[i] + lo[i] - x[i];
        sign[i] = -1.;
      }
    }
    V p{x[0], x[1], x[2]};
    if (last < 0 || last >= count || !sample(last, p, E)) {
      last = -1;
      // Preorder traversal skips entire subtrees without a device stack.
      for (int j = 0; j < boxes[0].skip;) {
        const auto& b = boxes[j];
        if (p.x < b.lo[0] || p.y < b.lo[1] || p.z < b.lo[2] || p.x > b.hi[0] ||
            p.y > b.hi[1] || p.z > b.hi[2]) {
          j = b.skip;
          continue;
        }
        if (b.leaf >= 0 && sample(b.leaf, p, E)) {
          last = b.leaf;
          break;
        }
        ++j;
      }
      if (last < 0) return 0;
    }
    E = {E.x * sign[0], E.y * sign[1], E.z * sign[2]};
    return 1;
  }
};

void build(std::vector<Bounds>& leaves, int first, int end,
           std::vector<Bounds>& tree) {
  const int root = tree.size();
  Bounds b = leaves[first];
  for (int i = first + 1; i < end; ++i)
    for (int j = 0; j < 3; ++j) {
      b.lo[j] = std::min(b.lo[j], leaves[i].lo[j]);
      b.hi[j] = std::max(b.hi[j], leaves[i].hi[j]);
    }
  tree.push_back(b);
  if (end - first > 1) {
    tree[root].leaf = -1;
    int axis = 0;
    for (int j = 1; j < 3; ++j)
      if (b.hi[j] - b.lo[j] > b.hi[axis] - b.lo[axis]) axis = j;
    const int mid = first + (end - first) / 2;
    std::nth_element(leaves.begin() + first, leaves.begin() + mid,
                     leaves.begin() + end,
                     [axis](const Bounds& a, const Bounds& b) {
                       return a.lo[axis] + a.hi[axis] < b.lo[axis] + b.hi[axis];
                     });
    build(leaves, first, mid, tree);
    build(leaves, mid, end, tree);
  }
  tree[root].skip = tree.size();
}

class ComsolDrift final : public DeviceDrift {
  ComponentComsol& field;
  CudaMicroscopicBatch engine;
  Buffer<V> nodes;
  Buffer<Tet> tet;
  Buffer<Bounds> boxes;
  Buffer<double> potential;
  std::vector<double> voltages;
  View view{};

 public:
  ComsolDrift(MediumMagboltz& gas, ComponentComsol& f,
              const MicroscopicBatch& tables)
      : field(f), engine(tables) {
    bool a, b, c;
    f.IsAxiallyPeriodic(a, b, c);
    if (a || b || c)
      throw std::invalid_argument("Axial periodicity unsupported");
    f.IsRotationSymmetric(a, b, c);
    if (a || b || c)
      throw std::invalid_argument("Rotational symmetry unsupported");
    f.IsPeriodic(view.periodic[0], view.periodic[1], view.periodic[2]);
    f.IsMirrorPeriodic(view.mirror[0], view.mirror[1], view.mirror[2]);
    if (!f.GetElementaryCell(view.lo[0], view.lo[1], view.lo[2], view.hi[0],
                             view.hi[1], view.hi[2]) ||
        f.GetNumberOfNodes() > INT_MAX || f.GetNumberOfElements() > INT_MAX / 2)
      throw std::invalid_argument("Invalid COMSOL mesh");
    std::vector<V> points(f.GetNumberOfNodes());
    for (size_t i = 0; i < points.size(); ++i) {
      auto& p = points[i];
      f.GetNode(i, p.x, p.y, p.z);
    }
    std::vector<Tet> cells;
    std::vector<Bounds> leaves, tree;
    std::vector<size_t> ids;
    for (size_t i = 0; i < f.GetNumberOfElements(); ++i) {
      size_t material;
      bool drift;
      f.GetElementRegion(i, material, drift);
      if (!drift || !f.GetMedium(material)) continue;
      if (f.GetMedium(material) != &gas)
        throw std::invalid_argument("Expected a single drift gas");
      f.GetElementNodes(i, ids, true);
      if (ids.size() != 10)
        throw std::invalid_argument("CUDA drift requires tet2 elements");
      Tet cell;
      std::copy(ids.begin(), ids.end(), cell.node);
      const auto p = points[ids[0]];
      Bounds box{{p.x, p.y, p.z}, {p.x, p.y, p.z}, int(cells.size()), 0};
      // Quadratic Bezier control points bound curved edges even when their
      // extrema lie beyond the mid-edge interpolation nodes.
      int k = 4;
      for (int u = 0; u < 4; ++u) {
        box.include(points[ids[u]]);
        for (int v = u + 1; v < 4; ++v)
          box.include(points[ids[k++]] * 2. -
                      (points[ids[u]] + points[ids[v]]) * .5);
      }
      cells.push_back(cell);
      leaves.push_back(box);
    }
    if (cells.empty())
      throw std::invalid_argument("No elements in the specified gas");
    build(leaves, 0, cells.size(), tree);
    view.nodes = nodes.Copy(points);
    view.tet = tet.Copy(cells);
    view.boxes = boxes.Copy(tree);
    view.count = cells.size();
    voltages.resize(points.size());
  }
  void Run(std::vector<MicroscopicBatch::Electron>& electrons,
           double end) override {
    if (field.GetNumberOfNodes() != voltages.size())
      throw std::runtime_error("Recreate drift after remeshing");
    for (size_t i = 0; i < voltages.size(); ++i)
      voltages[i] = field.GetPotential(i);
    view.potential = potential.Copy(voltages);
    engine.DriftElectronsBatch(electrons, view, end);
  }
};
}  // namespace
std::unique_ptr<DeviceDrift> MakeDeviceDrift(MediumMagboltz& gas,
                                             ComponentComsol& field,
                                             const MicroscopicBatch& tables) {
  return std::make_unique<ComsolDrift>(gas, field, tables);
}
}  // namespace Garfield::BatchDetail
