#include "Garfield/InterfacePanels.hh"

#include <algorithm>
#include <cmath>
#include <iostream>

namespace {

// Twice the signed area of a 2D triangle.
double Area2(const std::array<double, 2>& a, const std::array<double, 2>& b,
             const std::array<double, 2>& c) {
  return (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
}

bool InsideTriangle(const std::array<double, 2>& a,
                    const std::array<double, 2>& b,
                    const std::array<double, 2>& c,
                    const std::array<double, 2>& p) {
  const double s1 = Area2(a, b, p);
  const double s2 = Area2(b, c, p);
  const double s3 = Area2(c, a, p);
  return (s1 >= 0. && s2 >= 0. && s3 >= 0.) ||
         (s1 <= 0. && s2 <= 0. && s3 <= 0.);
}

}  // namespace

namespace Garfield {

void InterfacePanels::AddTriangle(
    const std::array<std::array<double, 3>, 3>& tri) {
  m_triangles.push_back(tri);
  m_initialised = false;
}

bool InterfacePanels::AddPolygon(const std::vector<double>& xv,
                                 const std::vector<double>& yv,
                                 const std::vector<double>& zv) {
  const std::size_t n = xv.size();
  if (n < 3 || yv.size() != n || zv.size() != n) return false;
  if (n == 3) {
    AddTriangle({{{xv[0], yv[0], zv[0]},
                  {xv[1], yv[1], zv[1]},
                  {xv[2], yv[2], zv[2]}}});
    return true;
  }
  // Compute the (Newell) normal of the polygon.
  std::array<double, 3> nrm = {0., 0., 0.};
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t j = (i + 1) % n;
    nrm[0] += (yv[i] - yv[j]) * (zv[i] + zv[j]);
    nrm[1] += (zv[i] - zv[j]) * (xv[i] + xv[j]);
    nrm[2] += (xv[i] - xv[j]) * (yv[i] + yv[j]);
  }
  // Project on the dominant plane.
  const std::size_t kn = std::abs(nrm[0]) > std::abs(nrm[1])
                             ? (std::abs(nrm[0]) > std::abs(nrm[2]) ? 0 : 2)
                             : (std::abs(nrm[1]) > std::abs(nrm[2]) ? 1 : 2);
  const std::size_t ku = (kn + 1) % 3;
  const std::size_t kw = (kn + 2) % 3;
  auto coord = [&](const std::size_t i, const std::size_t k) {
    return k == 0 ? xv[i] : k == 1 ? yv[i] : zv[i];
  };
  std::vector<std::array<double, 2> > p2(n);
  std::vector<std::size_t> idx(n);
  double area = 0.;
  for (std::size_t i = 0; i < n; ++i) {
    p2[i] = {coord(i, ku), coord(i, kw)};
    idx[i] = i;
  }
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t j = (i + 1) % n;
    area += p2[i][0] * p2[j][1] - p2[j][0] * p2[i][1];
  }
  const double orient = area >= 0. ? 1. : -1.;
  // Ear clipping.
  auto tri3 = [&](const std::size_t a, const std::size_t b,
                  const std::size_t c) {
    AddTriangle({{{xv[a], yv[a], zv[a]},
                  {xv[b], yv[b], zv[b]},
                  {xv[c], yv[c], zv[c]}}});
  };
  std::size_t guard = 0;
  while (idx.size() > 3 && guard < n * n) {
    bool clipped = false;
    const std::size_t m = idx.size();
    for (std::size_t i = 0; i < m; ++i) {
      const std::size_t ia = idx[(i + m - 1) % m];
      const std::size_t ib = idx[i];
      const std::size_t ic = idx[(i + 1) % m];
      // Ear must be convex.
      if (orient * Area2(p2[ia], p2[ib], p2[ic]) <= 0.) continue;
      // No other vertex may lie inside the ear.
      bool ok = true;
      for (const std::size_t j : idx) {
        if (j == ia || j == ib || j == ic) continue;
        if (InsideTriangle(p2[ia], p2[ib], p2[ic], p2[j])) {
          ok = false;
          break;
        }
      }
      if (!ok) continue;
      tri3(ia, ib, ic);
      idx.erase(idx.begin() + i);
      clipped = true;
      break;
    }
    if (!clipped) break;
    ++guard;
  }
  if (idx.size() == 3) {
    tri3(idx[0], idx[1], idx[2]);
    return true;
  }
  // Triangulation failed (degenerate polygon); fall back to a fan.
  for (std::size_t i = 1; i + 1 < idx.size(); ++i) {
    tri3(idx[0], idx[i], idx[i + 1]);
  }
  return false;
}

void InterfacePanels::AddSegment(const std::array<double, 2>& p0,
                                 const std::array<double, 2>& p1) {
  m_segments.push_back({p0, p1});
  m_initialised = false;
}

void InterfacePanels::Clear() {
  m_triangles.clear();
  m_segments.clear();
  m_gridCells.clear();
  m_initialised = false;
}

std::size_t InterfacePanels::CellIndex(const double v,
                                       const std::size_t k) const {
  const auto i =
      static_cast<std::ptrdiff_t>((v - m_gridX0[k]) * m_gridInvDx[k]);
  return std::min<std::size_t>(
      m_gridN[k] - 1,
      static_cast<std::size_t>(std::max<std::ptrdiff_t>(0, i)));
}

bool InterfacePanels::Initialise() {
  m_gridCells.clear();
  m_initialised = false;
  if (!m_triangles.empty() && !m_segments.empty()) {
    std::cerr << "InterfacePanels::Initialise:\n"
              << "    Triangles and segments cannot be mixed.\n";
    return false;
  }
  if (!m_segments.empty()) return Initialise2d();
  const std::size_t nTri = m_triangles.size();
  if (nTri == 0) return false;
  // Bounding box of the triangles.
  std::array<double, 3> bbMin, bbMax;
  for (std::size_t k = 0; k < 3; ++k) {
    bbMin[k] = m_triangles[0][0][k];
    bbMax[k] = m_triangles[0][0][k];
  }
  for (const auto& tri : m_triangles) {
    for (const auto& v : tri) {
      for (std::size_t k = 0; k < 3; ++k) {
        bbMin[k] = std::min(bbMin[k], v[k]);
        bbMax[k] = std::max(bbMax[k], v[k]);
      }
    }
  }
  std::array<double, 3> extent, tol;
  double volume = 1.;
  double dmax = 0.;
  for (std::size_t k = 0; k < 3; ++k) {
    dmax = std::max(dmax, bbMax[k] - bbMin[k]);
  }
  if (!(dmax > 0.)) return false;
  for (std::size_t k = 0; k < 3; ++k) {
    tol[k] = 1.e-6 * dmax;
    extent[k] = std::max(bbMax[k] - bbMin[k], 10. * tol[k]);
    volume *= extent[k];
  }
  // Aim at a few triangles per occupied cell.
  const double s = std::cbrt(volume / (2. * nTri));
  for (std::size_t k = 0; k < 3; ++k) {
    m_gridN[k] = std::min<std::size_t>(
        256, std::max<std::size_t>(1, std::ceil(extent[k] / s)));
    m_gridX0[k] = bbMin[k] - tol[k];
    m_gridInvDx[k] = m_gridN[k] / (extent[k] + 2. * tol[k]);
  }
  m_gridCells.assign(m_gridN[0] * m_gridN[1] * m_gridN[2],
                     std::vector<int>());
  for (std::size_t it = 0; it < nTri; ++it) {
    const auto& tri = m_triangles[it];
    std::array<std::size_t, 3> i0, i1;
    for (std::size_t k = 0; k < 3; ++k) {
      const double vmin =
          std::min({tri[0][k], tri[1][k], tri[2][k]}) - tol[k];
      const double vmax =
          std::max({tri[0][k], tri[1][k], tri[2][k]}) + tol[k];
      i0[k] = CellIndex(vmin, k);
      i1[k] = CellIndex(vmax, k);
    }
    for (std::size_t ix = i0[0]; ix <= i1[0]; ++ix) {
      for (std::size_t iy = i0[1]; iy <= i1[1]; ++iy) {
        for (std::size_t iz = i0[2]; iz <= i1[2]; ++iz) {
          m_gridCells[(ix * m_gridN[1] + iy) * m_gridN[2] + iz].push_back(
              static_cast<int>(it));
        }
      }
    }
  }
  m_initialised = true;
  return true;
}

bool InterfacePanels::Initialise2d() {
  const std::size_t nSeg = m_segments.size();
  // Bounding box of the segments.
  std::array<double, 2> bbMin, bbMax;
  for (std::size_t k = 0; k < 2; ++k) {
    bbMin[k] = m_segments[0][0][k];
    bbMax[k] = m_segments[0][0][k];
  }
  for (const auto& seg : m_segments) {
    for (const auto& v : seg) {
      for (std::size_t k = 0; k < 2; ++k) {
        bbMin[k] = std::min(bbMin[k], v[k]);
        bbMax[k] = std::max(bbMax[k], v[k]);
      }
    }
  }
  const double dmax =
      std::max(bbMax[0] - bbMin[0], bbMax[1] - bbMin[1]);
  if (!(dmax > 0.)) return false;
  const double tol = 1.e-6 * dmax;
  double area = 1.;
  std::array<double, 2> extent;
  for (std::size_t k = 0; k < 2; ++k) {
    extent[k] = std::max(bbMax[k] - bbMin[k], 10. * tol);
    area *= extent[k];
  }
  // Aim at a few segments per occupied cell.
  const double s = std::sqrt(area / (2. * nSeg));
  for (std::size_t k = 0; k < 2; ++k) {
    m_gridN[k] = std::min<std::size_t>(
        256, std::max<std::size_t>(1, std::ceil(extent[k] / s)));
    m_gridX0[k] = bbMin[k] - tol;
    m_gridInvDx[k] = m_gridN[k] / (extent[k] + 2. * tol);
  }
  m_gridN[2] = 1;
  m_gridCells.assign(m_gridN[0] * m_gridN[1], std::vector<int>());
  for (std::size_t is = 0; is < nSeg; ++is) {
    const auto& seg = m_segments[is];
    std::array<std::size_t, 2> i0, i1;
    for (std::size_t k = 0; k < 2; ++k) {
      i0[k] = CellIndex(std::min(seg[0][k], seg[1][k]) - tol, k);
      i1[k] = CellIndex(std::max(seg[0][k], seg[1][k]) + tol, k);
    }
    for (std::size_t ix = i0[0]; ix <= i1[0]; ++ix) {
      for (std::size_t iy = i0[1]; iy <= i1[1]; ++iy) {
        m_gridCells[ix * m_gridN[1] + iy].push_back(static_cast<int>(is));
      }
    }
  }
  m_initialised = true;
  return true;
}

bool InterfacePanels::Crossed2d(const std::array<double, 3>& xa,
                                const std::array<double, 3>& xb,
                                double& tc) const {
  // Project the step on the x-y plane; the interfaces are
  // z-invariant, so the parametric crossing position in the
  // projection also applies to the three-dimensional step.
  std::array<std::size_t, 2> i0, i1;
  for (std::size_t k = 0; k < 2; ++k) {
    i0[k] = CellIndex(std::min(xa[k], xb[k]), k);
    i1[k] = CellIndex(std::max(xa[k], xb[k]), k);
  }
  const double dx = xb[0] - xa[0];
  const double dy = xb[1] - xa[1];
  double tBest = 2.;
  // Avoid retriggering on a panel the segment starts on, but accept
  // a small overshoot beyond the end point (clamped below), so that
  // a panel can not fall in a gap between the acceptance windows of
  // two subsequent steps (e.g. a step ending on the panel within
  // roundoff).
  constexpr double tMin = 1.e-9;
  constexpr double tOver = 1.e-6;
  constexpr double eps = 1.e-10;
  for (std::size_t ix = i0[0]; ix <= i1[0]; ++ix) {
    for (std::size_t iy = i0[1]; iy <= i1[1]; ++iy) {
      const auto& cell = m_gridCells[ix * m_gridN[1] + iy];
      for (const int is : cell) {
        const auto& seg = m_segments[is];
        const double ex = seg[1][0] - seg[0][0];
        const double ey = seg[1][1] - seg[0][1];
        const double denom = dx * ey - dy * ex;
        if (std::abs(denom) < 1.e-300) continue;
        const double invDenom = 1. / denom;
        const double sx = seg[0][0] - xa[0];
        const double sy = seg[0][1] - xa[1];
        const double t = (sx * ey - sy * ex) * invDenom;
        if (t < tMin || t > 1. + tOver) continue;
        const double u = (sx * dy - sy * dx) * invDenom;
        if (u < -eps || u > 1. + eps) continue;
        if (t < tBest) tBest = t;
      }
    }
  }
  if (tBest > 1. + tOver) return false;
  tc = std::min(tBest, 1.);
  return true;
}

bool InterfacePanels::CrossedRotational(const std::array<double, 3>& xa,
                                        const std::array<double, 3>& xb,
                                        const std::size_t axis,
                                        double& tc) const {
  if (!m_initialised || m_segments.empty()) return false;
  const std::size_t k1 = (axis + 1) % 3;
  const std::size_t k2 = (axis + 2) % 3;
  // Coordinate along the axis (linear in the parametric position t).
  const double z0 = xa[axis];
  const double dz = xb[axis] - xa[axis];
  // Distance from the axis: r^2(t) = c2 t^2 + c1 t + c0.
  const double u0 = xa[k1], v0 = xa[k2];
  const double du = xb[k1] - xa[k1], dv = xb[k2] - xa[k2];
  const double c2 = du * du + dv * dv;
  const double c1 = 2. * (u0 * du + v0 * dv);
  const double c0 = u0 * u0 + v0 * v0;
  auto rOf = [&](const double t) {
    return std::sqrt(std::max(0., c0 + t * (c1 + t * c2)));
  };
  // Range of r and z along the step (r can have an interior minimum).
  double rmin = std::min(rOf(0.), rOf(1.));
  const double rmax = std::max(rOf(0.), rOf(1.));
  if (c2 > 0.) {
    const double tm = -0.5 * c1 / c2;
    if (tm > 0. && tm < 1.) rmin = std::min(rmin, rOf(tm));
  }
  std::array<std::size_t, 2> i0, i1;
  i0[0] = CellIndex(rmin, 0);
  i1[0] = CellIndex(rmax, 0);
  i0[1] = CellIndex(std::min(z0, z0 + dz), 1);
  i1[1] = CellIndex(std::max(z0, z0 + dz), 1);
  double tBest = 2.;
  constexpr double tMin = 1.e-9;
  constexpr double tOver = 1.e-6;
  constexpr double eps = 1.e-10;
  for (std::size_t ix = i0[0]; ix <= i1[0]; ++ix) {
    for (std::size_t iy = i0[1]; iy <= i1[1]; ++iy) {
      const auto& cell = m_gridCells[ix * m_gridN[1] + iy];
      for (const int is : cell) {
        const auto& seg = m_segments[is];
        const double sr0 = seg[0][0], sz0 = seg[0][1];
        const double er = seg[1][0] - sr0, ez = seg[1][1] - sz0;
        const double len2 = er * er + ez * ez;
        if (!(len2 > 0.)) continue;
        // Line through the segment: ez * r - er * z = k.
        const double k = ez * sr0 - er * sz0;
        // Substitute r(t), z(t) and square both sides:
        // ez^2 r^2(t) = (er z(t) + k)^2 -> A t^2 + B t + C = 0.
        const double p0 = er * z0 + k;
        const double p1 = er * dz;
        const double A = ez * ez * c2 - p1 * p1;
        const double B = ez * ez * c1 - 2. * p0 * p1;
        const double C = ez * ez * c0 - p0 * p0;
        std::array<double, 2> roots;
        int nr = 0;
        if (std::abs(A) > 1.e-300) {
          double disc = B * B - 4. * A * C;
          if (disc < 0.) {
            // Double roots (e.g. a step crossing a flat disc at
            // constant distance from the axis) can yield a slightly
            // negative discriminant due to roundoff.
            const double scale = B * B + std::abs(4. * A * C);
            if (disc < -1.e-12 * scale) continue;
            disc = 0.;
          }
          const double sq = std::sqrt(disc);
          const double q = -0.5 * (B + (B >= 0. ? sq : -sq));
          roots[nr++] = q / A;
          if (std::abs(q) > 1.e-300) {
            roots[nr++] = C / q;
          } else {
            roots[nr++] = -B / A;
          }
        } else if (std::abs(B) > 1.e-300) {
          roots[nr++] = -C / B;
        } else {
          continue;
        }
        const double tol = 1.e-6 * std::sqrt(len2);
        for (int ir = 0; ir < nr; ++ir) {
          const double t = roots[ir];
          if (t < tMin || t > 1. + tOver || t >= tBest) continue;
          const double r = rOf(t);
          const double z = z0 + dz * t;
          // Reject solutions of the squared equation with r < 0.
          if (std::abs(ez * r - er * z - k) > tol) continue;
          // Check that the crossing lies within the segment.
          const double w = ((r - sr0) * er + (z - sz0) * ez) / len2;
          if (w < -eps || w > 1. + eps) continue;
          tBest = t;
        }
      }
    }
  }
  if (tBest > 1. + tOver) return false;
  tc = std::min(tBest, 1.);
  return true;
}

bool InterfacePanels::Crossed(const std::array<double, 3>& xa,
                              const std::array<double, 3>& xb,
                              double& tc) const {
  if (!m_initialised) return false;
  if (!m_segments.empty()) return Crossed2d(xa, xb, tc);
  std::array<std::size_t, 3> i0, i1;
  for (std::size_t k = 0; k < 3; ++k) {
    i0[k] = CellIndex(std::min(xa[k], xb[k]), k);
    i1[k] = CellIndex(std::max(xa[k], xb[k]), k);
  }
  const std::array<double, 3> dir = {xb[0] - xa[0], xb[1] - xa[1],
                                     xb[2] - xa[2]};
  double tBest = 2.;
  // Avoid retriggering on a panel the segment starts on, but accept
  // a small overshoot beyond the end point (clamped below), so that
  // a panel can not fall in a gap between the acceptance windows of
  // two subsequent steps (e.g. a step ending on the panel within
  // roundoff).
  constexpr double tMin = 1.e-9;
  constexpr double tOver = 1.e-6;
  constexpr double eps = 1.e-10;
  for (std::size_t ix = i0[0]; ix <= i1[0]; ++ix) {
    for (std::size_t iy = i0[1]; iy <= i1[1]; ++iy) {
      for (std::size_t iz = i0[2]; iz <= i1[2]; ++iz) {
        const auto& cell =
            m_gridCells[(ix * m_gridN[1] + iy) * m_gridN[2] + iz];
        for (const int it : cell) {
          const auto& tri = m_triangles[it];
          // Moeller-Trumbore segment/triangle intersection.
          const std::array<double, 3> e1 = {tri[1][0] - tri[0][0],
                                            tri[1][1] - tri[0][1],
                                            tri[1][2] - tri[0][2]};
          const std::array<double, 3> e2 = {tri[2][0] - tri[0][0],
                                            tri[2][1] - tri[0][1],
                                            tri[2][2] - tri[0][2]};
          const std::array<double, 3> p = {
              dir[1] * e2[2] - dir[2] * e2[1],
              dir[2] * e2[0] - dir[0] * e2[2],
              dir[0] * e2[1] - dir[1] * e2[0]};
          const double det = e1[0] * p[0] + e1[1] * p[1] + e1[2] * p[2];
          if (std::abs(det) < 1.e-300) continue;
          const double invDet = 1. / det;
          const std::array<double, 3> sv = {xa[0] - tri[0][0],
                                            xa[1] - tri[0][1],
                                            xa[2] - tri[0][2]};
          const double u =
              (sv[0] * p[0] + sv[1] * p[1] + sv[2] * p[2]) * invDet;
          if (u < -eps || u > 1. + eps) continue;
          const std::array<double, 3> q = {
              sv[1] * e1[2] - sv[2] * e1[1],
              sv[2] * e1[0] - sv[0] * e1[2],
              sv[0] * e1[1] - sv[1] * e1[0]};
          const double v =
              (dir[0] * q[0] + dir[1] * q[1] + dir[2] * q[2]) * invDet;
          if (v < -eps || u + v > 1. + eps) continue;
          const double t =
              (e2[0] * q[0] + e2[1] * q[1] + e2[2] * q[2]) * invDet;
          if (t < tMin || t > 1. + tOver) continue;
          if (t < tBest) tBest = t;
        }
      }
    }
  }
  if (tBest > 1. + tOver) return false;
  tc = std::min(tBest, 1.);
  return true;
}

}  // namespace Garfield
