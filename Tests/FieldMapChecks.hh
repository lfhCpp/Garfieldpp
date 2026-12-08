#ifndef G_TEST_FIELDMAP_CHECKS_H
#define G_TEST_FIELDMAP_CHECKS_H

/// Checks that hold for a field map whatever format it was imported from:
/// the nodes are inside the bounding box and carry potentials in the range
/// the map reports, the interpolation at a node returns that nodal
/// potential, the field is minus the gradient of the potential, and a point
/// outside the mesh is flagged rather than extrapolated.
///
/// Used by FieldMapFormats.test (the small maps) and
/// FieldMapFormatsNightly.test (the ones that take a while to read).

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

#include "Assert.hh"
#include "Garfield/ComponentFieldMap.hh"
#include "Garfield/Medium.hh"

namespace Testing {

using Garfield::ComponentFieldMap;
using Garfield::Medium;

/// Directory holding the field maps of the examples.
inline std::string MapDir(const std::string& sub) {
  const char* dir = std::getenv("GARFIELD_MAP_DIR");
  if (!dir) {
    std::cerr << "GARFIELD_MAP_DIR is not set.\n";
    return "";
  }
  return std::string(dir) + "/" + sub + "/";
}

/// Give every material that is not a conductor a medium, so that the field
/// is flagged as usable there. Not every map contains a gas: the strip map
/// below is all silicon and metal, and SetGas would find nothing.
inline void AssignMedium(ComponentFieldMap& cmp, Medium* medium) {
  const std::size_t nMaterials = cmp.GetNumberOfMaterials();
  EXPECT_GT(nMaterials, std::size_t(0));
  std::size_t nAssigned = 0;
  for (std::size_t i = 0; i < nMaterials; ++i) {
    // Conductors are given a permittivity of 1e10 in these maps.
    if (cmp.GetPermittivity(i) > 100.) continue;
    cmp.SetMedium(i, medium);
    EXPECT_TRUE(cmp.GetMedium(i) == medium);
    ++nAssigned;
  }
  EXPECT_GT(nAssigned, std::size_t(0));
}

/// Checks that hold for any imported map. The tolerance on the potential
/// interpolated at a node is relative to the range of the map; 1e-4 covers
/// the accuracy of the element mappings, see below.
inline void CheckMap(ComponentFieldMap& cmp, const std::string& name,
                     const double tol = 1.e-6) {
  const std::size_t nNodes = cmp.GetNumberOfNodes();
  const std::size_t nElements = cmp.GetNumberOfElements();
  std::cout << name << ": " << nNodes << " nodes, " << nElements
            << " elements.\n";
  if (!EXPECT_GT(nNodes, std::size_t(0))) return;
  if (!EXPECT_GT(nElements, std::size_t(0))) return;

  // The potentials of the nodes must lie in the range the map reports.
  double vmin = 0., vmax = 0.;
  if (!EXPECT_TRUE(cmp.GetVoltageRange(vmin, vmax))) return;
  EXPECT_LT(vmin, vmax);

  // Sample nodes across the map.
  const std::size_t step = std::max<std::size_t>(1, nNodes / 50);
  double xmin = 0., ymin = 0., zmin = 0., xmax = 0., ymax = 0., zmax = 0.;
  if (!EXPECT_TRUE(cmp.GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax))) {
    return;
  }
  std::size_t nInside = 0;
  double maxdv = 0.;
  for (std::size_t i = 0; i < nNodes; i += step) {
    double x = 0., y = 0., z = 0.;
    if (!EXPECT_TRUE(cmp.GetNode(i, x, y, z))) break;
    // The node must be inside the bounding box of the map.
    EXPECT_GE(x, xmin);
    EXPECT_LE(x, xmax);
    EXPECT_GE(y, ymin);
    EXPECT_LE(y, ymax);
    EXPECT_GE(z, zmin);
    EXPECT_LE(z, zmax);
    const double v = cmp.GetPotential(i);
    EXPECT_GE(v, vmin);
    EXPECT_LE(v, vmax);
    // The interpolation at the position of a node must return the
    // potential of that node.
    double ex = 0., ey = 0., ez = 0., vi = 0.;
    Medium* medium = nullptr;
    int status = -99;
    cmp.ElectricField(x, y, z, ex, ey, ez, vi, medium, status);
    // Nodes on the surface of a conductor belong to elements that have
    // been removed from the mesh; only the nodes in the active region are
    // required to be found.
    if (status != 0) continue;
    EXPECT_TRUE(medium != nullptr);
    ++nInside;
    maxdv = std::max(maxdv, std::abs(vi - v) /
                                std::max(1., std::abs(vmax - vmin)));
  }
  std::cout << "  " << nInside << " sampled nodes in the active region, "
            << "largest deviation of the interpolated potential " << maxdv
            << ".\n";
  if (!EXPECT_GT(nInside, std::size_t(0))) return;
  // The local coordinates of a point in a curved (isoparametric) element
  // are found by a Newton iteration which stops when the correction is
  // below 1e-5 (Coordinates3/5/13 in ComponentFieldMap), so the
  // interpolation carries an error of that order. Elements with their
  // mid-side nodes on the straight edges are mapped exactly in one step,
  // which is why the ANSYS and Comsol maps come out at machine precision
  // and the Elmer ones do not.
  EXPECT_LE(maxdv, tol);
}

/// The field must be minus the gradient of the potential.
inline void CheckGradient(ComponentFieldMap& cmp, const std::string& name,
                   const double h) {
  double xmin = 0., ymin = 0., zmin = 0., xmax = 0., ymax = 0., zmax = 0.;
  if (!EXPECT_TRUE(cmp.GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax))) {
    return;
  }
  std::size_t nChecked = 0;
  double maxdev = 0.;
  double scale = 0.;
  // Probe on a coarse grid inside the map, keeping away from the edges.
  for (int i = 1; i < 4; ++i) {
    for (int j = 1; j < 4; ++j) {
      for (int k = 1; k < 4; ++k) {
        const double x = xmin + 0.25 * i * (xmax - xmin);
        const double y = ymin + 0.25 * j * (ymax - ymin);
        const double z = zmin + 0.25 * k * (zmax - zmin);
        double ex = 0., ey = 0., ez = 0., v0 = 0.;
        Medium* medium = nullptr;
        int status = -99;
        cmp.ElectricField(x, y, z, ex, ey, ez, v0, medium, status);
        if (status != 0) continue;
        // Finite differences, skipping points where a neighbour falls
        // outside the active region or in another element with a
        // different material.
        double grad[3] = {0., 0., 0.};
        bool ok = true;
        for (std::size_t c = 0; c < 3 && ok; ++c) {
          double xp[3] = {x, y, z};
          double xm[3] = {x, y, z};
          xp[c] += h;
          xm[c] -= h;
          double e1 = 0., e2 = 0., e3 = 0., vp = 0., vm = 0.;
          int s1 = -99, s2 = -99;
          cmp.ElectricField(xp[0], xp[1], xp[2], e1, e2, e3, vp, medium, s1);
          cmp.ElectricField(xm[0], xm[1], xm[2], e1, e2, e3, vm, medium, s2);
          if (s1 != 0 || s2 != 0) {
            ok = false;
            break;
          }
          grad[c] = -(vp - vm) / (2. * h);
        }
        if (!ok) continue;
        ++nChecked;
        const double e[3] = {ex, ey, ez};
        for (std::size_t c = 0; c < 3; ++c) {
          maxdev = std::max(maxdev, std::abs(grad[c] - e[c]));
          scale = std::max(scale, std::abs(e[c]));
        }
      }
    }
  }
  std::cout << "  " << name << ": E vs -grad V at " << nChecked
            << " points, largest deviation " << maxdev << " V/cm (field up to "
            << scale << " V/cm).\n";
  if (!EXPECT_GT(nChecked, std::size_t(0))) return;
  if (!EXPECT_GT(scale, 0.)) return;
  // The elements are quadratic, so the potential is not linear inside them
  // and the finite difference is only an approximation.
  EXPECT_LE(maxdev, 0.05 * scale);
}

/// A point well outside the mesh must be flagged, not extrapolated.
inline void CheckOutside(ComponentFieldMap& cmp) {
  double xmin = 0., ymin = 0., zmin = 0., xmax = 0., ymax = 0., zmax = 0.;
  if (!EXPECT_TRUE(cmp.GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax))) {
    return;
  }
  const double dx = xmax - xmin;
  double ex = 0., ey = 0., ez = 0., v = 0.;
  Medium* medium = nullptr;
  int status = 0;
  cmp.ElectricField(xmax + dx, 0.5 * (ymin + ymax), 0.5 * (zmin + zmax), ex,
                    ey, ez, v, medium, status);
  EXPECT_EQUAL(status, -6);
}

}  // namespace Testing

#endif
