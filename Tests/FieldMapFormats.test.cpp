// Importers for the field-map formats.
//
// One harness, applied to each format: whatever the reader, the map it
// produces has to be self-consistent. The nodes must come back where the
// file put them and carry the potentials the file gives them; the
// interpolated potential at a node must be that nodal value; the field must
// be minus the gradient of the potential; a point outside the mesh must be
// flagged as such; and the length unit must scale the geometry and nothing
// else.
//
// The maps are the ones that come with the examples, so the test does not
// have to carry its own; CMake points GARFIELD_MAP_DIR at them. The Elmer
// meshes are tens of megabytes, but reading one takes little more than a
// second, so they are checked here with the rest rather than separately.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "FieldMapChecks.hh"
#include "Garfield/ComponentAnsys121.hh"
#include "Garfield/ComponentAnsys123.hh"
#include "Garfield/ComponentComsol.hh"
#include "Garfield/ComponentElmer.hh"
#include "Garfield/ComponentElmer2d.hh"
#include "Garfield/ComponentFieldMap.hh"
#include "Garfield/MediumMagboltz.hh"

using namespace Garfield;

namespace {

using Testing::AssignMedium;
using Testing::CheckGradient;
using Testing::CheckMap;
using Testing::CheckOutside;
using Testing::MapDir;

void TestAnsys121() {
  const std::string dir = MapDir("Ansys121/fieldmaps/strip");
  if (dir.empty()) return;
  MediumMagboltz gas;
  ComponentAnsys121 cmp;
  // The map is in microns, as in the example that comes with it.
  if (!EXPECT_TRUE(cmp.Initialise(dir + "ELIST.lis", dir + "NLIST.lis",
                                  dir + "MPLIST.lis", dir + "PRNSOL.lis",
                                  "micron"))) {
    return;
  }
  AssignMedium(cmp, &gas);
  CheckMap(cmp, "Ansys121 (strip)");
  CheckGradient(cmp, "Ansys121", 1.e-5);
  CheckOutside(cmp);

  // The unit given at import scales the geometry: the same map read in
  // millimetres is a thousand times as large as in microns.
  ComponentAnsys121 inCm;
  if (!EXPECT_TRUE(inCm.Initialise(dir + "ELIST.lis", dir + "NLIST.lis",
                                   dir + "MPLIST.lis", dir + "PRNSOL.lis",
                                   "mm"))) {
    return;
  }
  double x0 = 0., y0 = 0., z0 = 0., x1 = 0., y1 = 0., z1 = 0.;
  double u0 = 0., v0 = 0., w0 = 0., u1 = 0., v1 = 0., w1 = 0.;
  if (EXPECT_TRUE(cmp.GetBoundingBox(x0, y0, z0, x1, y1, z1)) &&
      EXPECT_TRUE(inCm.GetBoundingBox(u0, v0, w0, u1, v1, w1))) {
    EXPECT_CLOSE(u1 - u0, 1000. * (x1 - x0), 1.e-6);
    EXPECT_CLOSE(v1 - v0, 1000. * (y1 - y0), 1.e-6);
  }
  // The potentials are unaffected by the length unit.
  double vmin = 0., vmax = 0., vminCm = 0., vmaxCm = 0.;
  if (EXPECT_TRUE(cmp.GetVoltageRange(vmin, vmax)) &&
      EXPECT_TRUE(inCm.GetVoltageRange(vminCm, vmaxCm))) {
    EXPECT_NEAR(vminCm, vmin, 1.e-9);
    EXPECT_NEAR(vmaxCm, vmax, 1.e-9);
  }
}

void TestAnsys123() {
  const std::string dir = MapDir("Ansys123/fieldmaps/micromegas");
  if (dir.empty()) return;
  MediumMagboltz gas;
  ComponentAnsys123 cmp;
  if (!EXPECT_TRUE(cmp.Initialise(dir + "ELIST.lis", dir + "NLIST.lis",
                                  dir + "MPLIST.lis", dir + "PRNSOL.lis",
                                  "mm"))) {
    return;
  }
  AssignMedium(cmp, &gas);
  CheckMap(cmp, "Ansys123 (micromegas)");
  CheckGradient(cmp, "Ansys123", 1.e-4);
  CheckOutside(cmp);
}

void TestComsol() {
  const std::string dir = MapDir("Comsol");
  if (dir.empty()) return;
  MediumMagboltz gas;
  ComponentComsol cmp;
  if (!EXPECT_TRUE(cmp.Initialise(dir + "mesh.mphtxt", dir + "dielectrics.dat",
                                  dir + "potential.txt", "mm"))) {
    return;
  }
  AssignMedium(cmp, &gas);
  CheckMap(cmp, "Comsol (GEM)");
  CheckGradient(cmp, "Comsol", 1.e-4);
  CheckOutside(cmp);
}

/// Three-dimensional Elmer map: the GEM cell of the example.
void TestElmer() {
  const std::string dir = MapDir("Elmer/lem/gemcell");
  if (dir.empty()) return;
  MediumMagboltz gas;
  ComponentElmer cmp(dir + "mesh.header", dir + "mesh.elements",
                     dir + "mesh.nodes", dir + "dielectrics.dat",
                     dir + "gemcell.result", "cm");
  AssignMedium(cmp, &gas);
  CheckMap(cmp, "Elmer (GEM cell)");
  CheckGradient(cmp, "Elmer", 1.e-4);
  CheckOutside(cmp);
}

/// Two-dimensional Elmer map, to be revolved around an axis: the counter
/// cylinder of the example.
void TestElmer2d() {
  const std::string dir = MapDir("Elmer/rotation_symmetry_2d/counter_cylinder");
  if (dir.empty()) return;
  MediumMagboltz gas;
  ComponentElmer2d cmp(dir + "mesh.header", dir + "mesh.elements",
                       dir + "mesh.nodes", dir + "dielectrics.dat",
                       dir + "counter_cylinder.result", "mm");
  AssignMedium(cmp, &gas);
  // The elements of this mesh are curved, so the interpolation is only as
  // accurate as the tolerance of the coordinate inversion.
  CheckMap(cmp, "Elmer2d (counter cylinder)", 1.e-4);
  CheckGradient(cmp, "Elmer2d", 1.e-4);
  CheckOutside(cmp);

  // The map describes a coaxial cell, so with the rotation symmetry
  // switched on the potential must depend on the distance from the axis
  // only, not on the azimuth.
  cmp.EnableRotationSymmetryY(true);
  double xmin = 0., ymin = 0., zmin = 0., xmax = 0., ymax = 0., zmax = 0.;
  if (!EXPECT_TRUE(cmp.GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax))) {
    return;
  }
  const double y = 0.5 * (ymin + ymax);
  std::size_t nChecked = 0;
  double maxdv = 0.;
  double scale = 0.;
  for (const double f : {0.3, 0.5, 0.7}) {
    const double r = xmin + f * (xmax - xmin);
    double ex = 0., ey = 0., ez = 0., v0 = 0.;
    Medium* medium = nullptr;
    int status = -99;
    cmp.ElectricField(r, y, 0., ex, ey, ez, v0, medium, status);
    if (status != 0) continue;
    scale = std::max(scale, std::abs(v0));
    // The same distance from the axis, at other azimuths.
    for (const double phi : {0.4, 1.9, 3.5}) {
      double vp = 0.;
      int statusp = -99;
      cmp.ElectricField(r * cos(phi), y, r * sin(phi), ex, ey, ez, vp, medium,
                        statusp);
      if (!EXPECT_EQUAL(statusp, 0)) continue;
      ++nChecked;
      maxdv = std::max(maxdv, std::abs(vp - v0));
    }
  }
  std::cout << "  Elmer2d: potential at " << nChecked
            << " points rotated about the axis, largest spread " << maxdv
            << " V (potential up to " << scale << " V).\n";
  if (!EXPECT_GT(nChecked, std::size_t(0))) return;
  EXPECT_LE(maxdv, 1.e-6 * std::max(1., scale));
}

}  // namespace

int main() {
  TestAnsys121();
  TestAnsys123();
  TestComsol();
  TestElmer();
  TestElmer2d();
  return TEST_SUMMARY("FieldMapFormats.test");
}
