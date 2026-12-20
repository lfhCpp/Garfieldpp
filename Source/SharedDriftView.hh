#pragma once
#include "Garfield/SharedCellDrift.hh"
namespace Garfield::BatchDetail {
using V = MicroscopicBatch::Vec;
#ifdef __CUDACC__
#define GF_SHARED_HD __host__ __device__
#else
#define GF_SHARED_HD
#endif
using Tet = MirrorMesh::Tet;
using Box = MirrorMesh::Box;
struct FrozenView {
  const V* nodes;
  const Tet* tet;
  const Box* tree;
  const int* map;
  const double *bias, *delta;
  int width, boxes, elements;
  MirrorGeometry geometry;
  GF_SHARED_HD static V cross(V a, V b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z,
            a.x * b.y - a.y * b.x};
  }
  GF_SHARED_HD bool wire(double x, double z) const {
    if (geometry.wireRadius <= 0. ||
        fabs(z - geometry.wireZ) > geometry.wireRadius)
      return false;
    const double a = x - geometry.wirePitch * round(x / geometry.wirePitch),
                 b = z - geometry.wireZ;
    return a * a + b * b < geometry.wireRadius * geometry.wireRadius;
  }
  // Invert the ten-node isoparametric map using a linear initial guess.
  // In the reference coordinates the independent variables are t1,t2,t3.
  GF_SHARED_HD bool sample(int id, V p, int tile, V& E, int& near) const {
    const auto& el = tet[id];
    const int* n = el.node;
    V origin = nodes[n[0]], x = nodes[n[1]] - origin, y = nodes[n[2]] - origin,
      z = nodes[n[3]] - origin;
    V q = p - origin;
    double det = x.dot(cross(y, z));
    if (fabs(det) < 1.e-25) return false;
    double t[4] = {0., q.dot(cross(y, z)) / det, q.dot(cross(z, x)) / det,
                   q.dot(cross(x, y)) / det};
    t[0] = 1. - t[1] - t[2] - t[3];
    int face = 0;
    for (int k = 1; k < 4; k++)
      if (t[k] < t[face]) face = k;
    near = el.nb[face];
    if (t[face] < -.5) return false;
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
      const int l = n[k], b = map[tile * width + l];
      const double v = bias[l] + (b >= 0 ? delta[b] : 0.);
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
  // Exact first intersection with X/Z faces and opaque Y-parallel grid wires.
  GF_SHARED_HD double distance(V p, V v) const {
    double d = INFINITY;
    if (v.x != 0.) d = ((v.x > 0. ? geometry.xMax : 0.) - p.x) / v.x;
    if (v.z != 0.)
      d = fmin(d, ((v.z > 0. ? geometry.zMax : geometry.zMin) - p.z) / v.z);
    double a = v.x * v.x + v.z * v.z;
    if (a == 0. || geometry.wireRadius <= 0.) return d;
    for (int i = 0; i <= int(round(geometry.xMax / geometry.wirePitch)); ++i) {
      double x = p.x - geometry.wirePitch * i, z = p.z - geometry.wireZ;
      double b = x * v.x + z * v.z,
             c = x * x + z * z - geometry.wireRadius * geometry.wireRadius;
      double det = b * b - a * c;
      if (b < 0. && det >= 0.) d = fmin(d, c / (-b + sqrt(det)));
    }
    return d;
  }
  GF_SHARED_HD int operator()(V p, int& last, V& E) const {
    if (!(p.x > 0 && p.x < geometry.xMax && p.z > geometry.zMin &&
          p.z < geometry.zMax) ||
        wire(p.x, p.z))
      return 0;
    p.y -= (2 * geometry.pitch) * floor(p.y / (2 * geometry.pitch));
    int i = int(p.x / geometry.pitch);
    if (i >= geometry.columns) i = geometry.columns - 1;
    const int j = p.y >= geometry.pitch,
              tile = i + (geometry.layers == 2 ? geometry.columns * j : 0);
    const double sx = i % 2 ? -1. : 1., sy = j ? -1. : 1.;
    p.x =
        fmax(geometry.seamInset, fmin(geometry.pitch - geometry.seamInset,
                                      sx > 0 ? p.x - i * geometry.pitch
                                             : (i + 1) * geometry.pitch - p.x));
    p.y = fmax(geometry.seamInset, fmin(geometry.pitch - geometry.seamInset,
                                        j ? (2 * geometry.pitch) - p.y : p.y));
    int near = -1, dummy = -1, hit = -1;
    if (last >= 0 && last < elements && sample(last, p, tile, E, near))
      hit = last;
    else if (near >= 0 && sample(near, p, tile, E, dummy))
      hit = near;
    else
      for (int k = 0; k < boxes;) {
        const Box& b = tree[k];
        if (p.x < b.lo[0] || p.x > b.hi[0] || p.y < b.lo[1] || p.y > b.hi[1] ||
            p.z < b.lo[2] || p.z > b.hi[2]) {
          k = b.skip;
          continue;
        }
        if (b.element >= 0 && sample(b.element, p, tile, E, dummy)) {
          hit = b.element;
          break;
        }
        ++k;
      }
    if (hit < 0)
      return (geometry.wireRadius > 0. &&
              fabs(p.z - geometry.wireZ) <=
                  (geometry.wireRadius + geometry.wireTolerance)) ||
                     fmin(p.z - geometry.zMin, geometry.zMax - p.z) <=
                         geometry.surfaceTolerance
                 ? 0
                 : -1;
    last = hit;
    E.x *= sx;
    E.y *= sy;
    return fabs(E.x) + fabs(E.y) + fabs(E.z) < 1.e100 ? 1 : -1;
  }
};
#undef GF_SHARED_HD

class SharedDevice {
 public:
  virtual ~SharedDevice() = default;
  virtual void UpdateField(const std::vector<double>&,
                           const std::vector<double>&) = 0;
  virtual void DriftElectrons(std::vector<MicroscopicBatch::Electron>&, double,
                              unsigned) = 0;
  virtual MicroscopicCascade::Tracks Transport(
      const MicroscopicCascade::Tracks&, CascadeOptions) = 0;
  virtual void ElectricFields(std::vector<V>&) = 0;
};
std::unique_ptr<SharedDevice> MakeSharedDevice(const MirrorMesh&,
                                               const MicroscopicBatch*,
                                               const MicroscopicCascade*);
}  // namespace Garfield::BatchDetail
