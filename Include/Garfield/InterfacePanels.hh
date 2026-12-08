#ifndef G_INTERFACE_PANELS_H
#define G_INTERFACE_PANELS_H

#include <array>
#include <cstddef>
#include <vector>

namespace Garfield {

/// Set of triangles describing the interfaces between active and
/// non-active regions, with a uniform-grid accelerator for
/// segment-crossing queries.

class InterfacePanels {
 public:
  InterfacePanels() = default;
  ~InterfacePanels() = default;

  /// Add a triangle (three vertices).
  void AddTriangle(const std::array<std::array<double, 3>, 3>& tri);
  /** Add a segment in the x-y plane (two-dimensional interfaces,
   * assumed to extend to infinity along z). Triangles and segments
   * cannot be mixed. */
  void AddSegment(const std::array<double, 2>& p0,
                  const std::array<double, 2>& p1);
  /** Add a planar, simple polygon; it is triangulated internally.
   * Returns false if the polygon could not be triangulated. */
  bool AddPolygon(const std::vector<double>& xv, const std::vector<double>& yv,
                  const std::vector<double>& zv);
  /// Return the number of stored panels (triangles or segments).
  std::size_t GetNumberOfPanels() const {
    return m_triangles.size() + m_segments.size();
  }
  /// Return a stored triangle.
  const std::array<std::array<double, 3>, 3>& GetPanel(
      const std::size_t i) const {
    return m_triangles[i];
  }
  /// Remove a stored triangle. Invalidates the acceleration grid.
  void RemovePanel(const std::size_t i) {
    m_triangles.erase(m_triangles.begin() + i);
    m_initialised = false;
  }
  /// Remove all triangles (and the grid).
  void Clear();
  /// Build the acceleration grid (to be called after adding all
  /// triangles).
  bool Initialise();
  /// Grid built and ready for queries?
  bool IsInitialised() const { return m_initialised; }

  /** Determine whether the segment from xa to xb crosses one of the
   * panels. If so, the smallest parametric crossing position
   * tc in [0, 1] along the segment is returned. */
  bool Crossed(const std::array<double, 3>& xa,
               const std::array<double, 3>& xb, double& tc) const;
  /** Determine whether the segment from xa to xb crosses one of the
   * panels of a rotationally symmetric map (segments in the (r, z)
   * half-plane, revolved around the given axis). The intersections
   * with the surfaces of revolution are computed exactly (the radius
   * along the step is the square root of a quadratic function of the
   * parametric position). */
  bool CrossedRotational(const std::array<double, 3>& xa,
                         const std::array<double, 3>& xb,
                         const std::size_t axis, double& tc) const;
  /** Determine whether the segment from xa to xb (in global
   * coordinates) crosses one of the panels of a periodically or
   * mirror-symmetrically repeated layout. The provided function maps
   * a point to base-cell coordinates; the segment is bisected at
   * symmetry folds until the mapping is affine on a sub-segment
   * (verified via the mapped midpoint), processing sub-segments
   * closest to xa first. If a crossing is found, the parametric
   * crossing position tc along the global segment is returned. */
  template <typename MapFn>
  bool CrossedFolded(const std::array<double, 3>& xa,
                     const std::array<double, 3>& xb, MapFn&& mapPoint,
                     double& tc) const {
    if (!m_initialised) return false;
    auto interp = [](const std::array<double, 3>& a,
                     const std::array<double, 3>& b, const double f) {
      return std::array<double, 3>{a[0] + f * (b[0] - a[0]),
                                   a[1] + f * (b[1] - a[1]),
                                   a[2] + f * (b[2] - a[2])};
    };
    // Parameter intervals of the segment still to be processed.
    std::vector<std::array<double, 3> > stack;  // {ta, tb, depth}
    stack.push_back({0., 1., 0.});
    constexpr int maxDepth = 20;
    while (!stack.empty()) {
      const auto seg = stack.back();
      stack.pop_back();
      const double ta = seg[0], tb = seg[1];
      const int depth = static_cast<int>(seg[2]);
      const auto ma = mapPoint(interp(xa, xb, ta));
      const auto mb = mapPoint(interp(xa, xb, tb));
      const auto mm = mapPoint(interp(xa, xb, 0.5 * (ta + tb)));
      double d2 = 0., l2 = 0.;
      for (std::size_t k = 0; k < 3; ++k) {
        const double dm = mm[k] - 0.5 * (ma[k] + mb[k]);
        const double dl = mb[k] - ma[k];
        d2 += dm * dm;
        l2 += dl * dl;
      }
      if (d2 >= 1.e-12 * l2 + 1.e-24) {
        // The mapping is not affine on this sub-segment.
        if (depth >= maxDepth) {
          // A sliver around a symmetry fold, of relative length
          // 2^-maxDepth. Skip it: its mapped end points sit on opposite
          // sides of the fold, so the straight line between them sweeps
          // across the base cell and would cross panels the step does
          // not go anywhere near.
          continue;
        }
        const double tm = 0.5 * (ta + tb);
        // Push the far half first so that the near half is processed
        // first.
        stack.push_back({tm, tb, double(depth + 1)});
        stack.push_back({ta, tm, double(depth + 1)});
        continue;
      }
      double tLeaf = 0.;
      if (Crossed(ma, mb, tLeaf)) {
        // The mapping is affine on this sub-segment, so the
        // parametric crossing position also applies to the global
        // segment.
        tc = ta + tLeaf * (tb - ta);
        return true;
      }
    }
    return false;
  }

 private:
  std::vector<std::array<std::array<double, 3>, 3> > m_triangles;
  std::vector<std::array<std::array<double, 2>, 2> > m_segments;
  bool m_initialised = false;
  // Uniform grid (2D grid: m_gridN[2] = 1).
  std::array<std::size_t, 3> m_gridN{{1, 1, 1}};
  std::array<double, 3> m_gridX0{{0., 0., 0.}};
  std::array<double, 3> m_gridInvDx{{0., 0., 0.}};
  std::vector<std::vector<int> > m_gridCells;

  std::size_t CellIndex(const double v, const std::size_t k) const;
  bool Initialise2d();
  bool Crossed2d(const std::array<double, 3>& xa,
                 const std::array<double, 3>& xb, double& tc) const;
};
}  // namespace Garfield

#endif
