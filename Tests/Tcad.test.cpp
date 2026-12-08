// Importers for Synopsys/Sentaurus TCAD field maps.
//
// The maps are the ones that come with the examples: a three-dimensional
// diode and a two-dimensional pixel sensor. CMake points GARFIELD_MAP_DIR
// at the Examples directory.
//
// A TCAD map holds the potential and the electric field as separate
// quantities, both read from the .dat file, so requiring the field to be
// minus the gradient of the potential is a check on the import and not a
// tautology.

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "FieldMapChecks.hh"
#include "Garfield/ComponentTcad2d.hh"
#include "Garfield/ComponentTcad3d.hh"
#include "Garfield/MediumSilicon.hh"

using namespace Garfield;

namespace {

using Testing::MapDir;

/// Potential and field at a point, if the point is in the map.
bool Field(Component& cmp, const double x, const double y, const double z,
           double& v, double e[3], Medium*& medium) {
  int status = -99;
  cmp.ElectricField(x, y, z, e[0], e[1], e[2], v, medium, status);
  return status == 0;
}

/// The field must be minus the gradient of the potential. The map is
/// interpolated linearly inside an element, so the finite difference is
/// taken over a distance small compared to the elements.
void CheckGradient(Component& cmp, const std::vector<std::array<double, 3> >&
                                       points, const double h) {
  std::size_t nChecked = 0;
  double maxdev = 0.;
  double scale = 0.;
  for (const auto& p : points) {
    double v0 = 0., e[3] = {0., 0., 0.};
    Medium* medium = nullptr;
    if (!Field(cmp, p[0], p[1], p[2], v0, e, medium)) continue;
    for (std::size_t k = 0; k < 3; ++k) {
      double xp[3] = {p[0], p[1], p[2]};
      double xm[3] = {p[0], p[1], p[2]};
      xp[k] += h;
      xm[k] -= h;
      double vp = 0., vm = 0., dummy[3] = {0., 0., 0.};
      if (!Field(cmp, xp[0], xp[1], xp[2], vp, dummy, medium)) continue;
      if (!Field(cmp, xm[0], xm[1], xm[2], vm, dummy, medium)) continue;
      ++nChecked;
      maxdev = std::max(maxdev, std::abs(-(vp - vm) / (2. * h) - e[k]));
      scale = std::max(scale, std::abs(e[k]));
    }
  }
  std::cout << "  E vs -grad V at " << nChecked << " points, largest "
            << "deviation " << maxdev << " V/cm (field up to " << scale
            << " V/cm).\n";
  if (!EXPECT_GT(nChecked, std::size_t(0))) return;
  if (!EXPECT_GT(scale, 0.)) return;
  EXPECT_LE(maxdev, 0.05 * scale);
}

/// Three-dimensional map: a diode.
void TestTcad3d() {
  const std::string dir = MapDir("Tcad/Diode3d");
  if (dir.empty()) return;
  MediumSilicon si;
  ComponentTcad3d cmp;
  if (!EXPECT_TRUE(cmp.Initialise(dir + "diode_msh.grd",
                                  dir + "diode_des.dat"))) {
    return;
  }
  std::cout << "Tcad3d (diode): " << cmp.GetNumberOfRegions() << " regions, "
            << cmp.GetNumberOfNodes() << " nodes, "
            << cmp.GetNumberOfElements() << " elements.\n";
  EXPECT_EQUAL(cmp.GetNumberOfRegions(), std::size_t(3));
  EXPECT_EQUAL(cmp.GetNumberOfNodes(), std::size_t(32));
  EXPECT_EQUAL(cmp.GetNumberOfElements(), std::size_t(58));

  // The names of the regions are the ones in the grid file -- including the
  // quotation marks that surround them there. Code that compares a region
  // name with a plain string will not match, which is why this is pinned
  // here.
  std::vector<std::string> names;
  for (std::size_t i = 0; i < cmp.GetNumberOfRegions(); ++i) {
    std::string name;
    bool active = false;
    cmp.GetRegion(i, name, active);
    names.push_back(name);
    // Every region is part of the drift volume unless it is switched off.
    EXPECT_TRUE(active);
  }
  if (EXPECT_EQUAL(names.size(), std::size_t(3))) {
    EXPECT_EQUAL(names[0], std::string("\"n-plus\""));
    EXPECT_EQUAL(names[1], std::string("\"p-plus\""));
    EXPECT_EQUAL(names[2], std::string("\"substrate\""));
  }

  double xmin = 0., ymin = 0., zmin = 0., xmax = 0., ymax = 0., zmax = 0.;
  if (!EXPECT_TRUE(cmp.GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax))) {
    return;
  }
  EXPECT_LT(xmin, xmax);
  EXPECT_LT(ymin, ymax);
  EXPECT_LT(zmin, zmax);
  double vmin = 0., vmax = 0.;
  if (EXPECT_TRUE(cmp.GetVoltageRange(vmin, vmax))) EXPECT_LT(vmin, vmax);

  // The medium can be attached by material name, as the examples do.
  cmp.SetMedium("Silicon", &si);
  const double xc = 0.5 * (xmin + xmax);
  const double yc = 0.5 * (ymin + ymax);
  const double zc = 0.5 * (zmin + zmax);
  double v = 0., e[3] = {0., 0., 0.};
  Medium* medium = nullptr;
  if (!EXPECT_TRUE(Field(cmp, xc, yc, zc, v, e, medium))) return;
  EXPECT_TRUE(medium == &si);
  EXPECT_GE(v, vmin);
  EXPECT_LE(v, vmax);

  // The diode is biased along z, so that is where the field is.
  EXPECT_GT(std::abs(e[2]), std::abs(e[0]));
  EXPECT_GT(std::abs(e[2]), std::abs(e[1]));

  std::vector<std::array<double, 3> > points;
  for (const double f : {0.3, 0.5, 0.7}) {
    points.push_back({xc, yc, zmin + f * (zmax - zmin)});
  }
  CheckGradient(cmp, points, 1.e-5);

  // Outside the mesh.
  int status = 0;
  double ex = 0., ey = 0., ez = 0.;
  cmp.ElectricField(xc, yc, zmax + (zmax - zmin), ex, ey, ez, v, medium,
                    status);
  EXPECT_EQUAL(status, -6);

  // A region that is not part of the drift volume has no medium, even
  // though the field there is defined.
  for (std::size_t i = 0; i < cmp.GetNumberOfRegions(); ++i) {
    cmp.UnsetDriftRegion(i);
  }
  cmp.ElectricField(xc, yc, zc, ex, ey, ez, v, medium, status);
  EXPECT_EQUAL(status, -5);
  for (std::size_t i = 0; i < cmp.GetNumberOfRegions(); ++i) {
    cmp.SetDriftRegion(i);
  }
  EXPECT_TRUE(Field(cmp, xc, yc, zc, v, e, medium));
}

/// Two-dimensional map: a pixel sensor.
void TestTcad2d() {
  const std::string dir = MapDir("Tcad");
  if (dir.empty()) return;
  MediumSilicon si;
  ComponentTcad2d cmp;
  if (!EXPECT_TRUE(cmp.Initialise(dir + "pixel_des.grd",
                                  dir + "pixel_des.dat"))) {
    return;
  }
  std::cout << "Tcad2d (pixel): " << cmp.GetNumberOfRegions() << " regions, "
            << cmp.GetNumberOfNodes() << " nodes, "
            << cmp.GetNumberOfElements() << " elements.\n";
  EXPECT_GT(cmp.GetNumberOfRegions(), std::size_t(1));
  EXPECT_GT(cmp.GetNumberOfNodes(), std::size_t(1000));
  EXPECT_GT(cmp.GetNumberOfElements(), std::size_t(1000));
  cmp.SetMedium("Silicon", &si);

  // Without a range along z, the envelope of a two-dimensional map is as
  // large as its extent in x and y -- it must be defined, whether or not
  // the user has set a range.
  double xmin = 0., ymin = 0., zmin = 0., xmax = 0., ymax = 0., zmax = 0.;
  if (!EXPECT_TRUE(cmp.GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax))) {
    return;
  }
  const double xymax = std::max({std::abs(xmin), std::abs(xmax),
                                 std::abs(ymin), std::abs(ymax)});
  EXPECT_NEAR(zmin, -xymax, 1.e-12);
  EXPECT_NEAR(zmax, +xymax, 1.e-12);

  const double xc = 0.5 * (xmin + xmax);
  const double yc = 0.5 * (ymin + ymax);
  double v = 0., e[3] = {0., 0., 0.};
  Medium* medium = nullptr;
  if (!EXPECT_TRUE(Field(cmp, xc, yc, 0., v, e, medium))) return;
  // The map is invariant along z as long as no range is set.
  double v2 = 0., e2[3] = {0., 0., 0.};
  if (EXPECT_TRUE(Field(cmp, xc, yc, 1., v2, e2, medium))) {
    EXPECT_NEAR(v2, v, 1.e-12);
    EXPECT_NEAR(e2[0], e[0], 1.e-12);
    EXPECT_NEAR(e2[1], e[1], 1.e-12);
  }
  // There is no field along the invariant direction.
  EXPECT_NEAR(e[2], 0., 1.e-12);

  std::vector<std::array<double, 3> > points;
  for (const double fx : {0.4, 0.5, 0.6}) {
    for (const double fy : {0.4, 0.6}) {
      points.push_back({xmin + fx * (xmax - xmin), ymin + fy * (ymax - ymin),
                        0.});
    }
  }
  CheckGradient(cmp, points, 1.e-6);

  // With a range set, the map is confined to it.
  cmp.SetRangeZ(-0.01, 0.01);
  if (EXPECT_TRUE(cmp.GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax))) {
    EXPECT_NEAR(zmin, -0.01, 1.e-12);
    EXPECT_NEAR(zmax, 0.01, 1.e-12);
  }
  EXPECT_TRUE(Field(cmp, xc, yc, 0., v, e, medium));
  EXPECT_FALSE(Field(cmp, xc, yc, 1., v, e, medium));
}

}  // namespace

int main() {
  TestTcad3d();
  TestTcad2d();
  return TEST_SUMMARY("Tcad.test");
}
