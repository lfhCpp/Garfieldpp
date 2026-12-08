// Interpolation in a regular mesh (ComponentGrid, and the delayed
// weighting potential of its sibling ComponentVoxel, which reads the same
// file format).
//
// The map is filled with an affine field, which trilinear interpolation
// reproduces exactly, so the expected value is known analytically at every
// point and not just at the nodes. The mesh is deliberately asymmetric --
// different numbers of nodes and different ranges along the three axes, and
// a different gradient for every field component -- so that mixing up the
// axes anywhere in the loader or in the lookup shows up immediately.

#include <array>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentGrid.hh"
#include "Garfield/ComponentVoxel.hh"
#include "Garfield/MediumSilicon.hh"

using namespace Garfield;

namespace {

// Number of nodes and range along each axis.
constexpr std::size_t nx = 5, ny = 7, nz = 3;
constexpr double xmin = 0., xmax = 1.;
constexpr double ymin = -2., ymax = 1.;
constexpr double zmin = 0.5, zmax = 2.;

double Ex(const double x, const double y, const double z) {
  return 1. + 2. * x + 3. * y + 4. * z;
}
double Ey(const double x, const double y, const double z) {
  return 5. + 6. * x + 7. * y + 8. * z;
}
double Ez(const double x, const double y, const double z) {
  return 9. + 10. * x + 11. * y + 12. * z;
}
double Potential(const double x, const double y, const double z) {
  return 13. + 14. * x + 15. * y + 16. * z;
}

/// Tabulate the field at the nodes of the mesh.
std::string WriteMap() {
  const std::string fname = "Grid.test.field.txt";
  std::ofstream outfile(fname);
  const double dx = (xmax - xmin) / (nx - 1);
  const double dy = (ymax - ymin) / (ny - 1);
  const double dz = (zmax - zmin) / (nz - 1);
  outfile.precision(12);
  for (std::size_t i = 0; i < nx; ++i) {
    const double x = xmin + i * dx;
    for (std::size_t j = 0; j < ny; ++j) {
      const double y = ymin + j * dy;
      for (std::size_t k = 0; k < nz; ++k) {
        const double z = zmin + k * dz;
        outfile << x << " " << y << " " << z << " " << Ex(x, y, z) << " "
                << Ey(x, y, z) << " " << Ez(x, y, z) << " "
                << Potential(x, y, z) << "\n";
      }
    }
  }
  return fname;
}

/// Points inside the mesh, none of them on a node.
const std::vector<std::array<double, 3> >& SamplePoints() {
  static const std::vector<std::array<double, 3> > pts = {
      {0.1, -1.7, 0.6},  {0.5, 0.0, 1.25}, {0.9, 0.8, 1.9},
      {0.37, -1.1, 1.4}, {0.62, 0.45, 0.8}};
  return pts;
}

/// Tolerance for quantities that are interpolated exactly.
constexpr double tol = 1.e-9;

/// Set up a grid component on the standard mesh and load the map.
bool Load(ComponentGrid& grid, const std::string& fname) {
  if (!EXPECT_TRUE(grid.SetMesh(nx, ny, nz, xmin, xmax, ymin, ymax, zmin,
                                zmax))) {
    return false;
  }
  constexpr bool withPotential = true;
  constexpr bool withFlag = false;
  return EXPECT_TRUE(
      grid.LoadElectricField(fname, "xyz", withPotential, withFlag));
}

/// The mesh must be given back as it was set up.
void TestMesh(ComponentGrid& grid) {
  double x0 = 0., y0 = 0., z0 = 0., x1 = 0., y1 = 0., z1 = 0.;
  if (!EXPECT_TRUE(grid.GetBoundingBox(x0, y0, z0, x1, y1, z1))) return;
  EXPECT_NEAR(x0, xmin, 1.e-12);
  EXPECT_NEAR(y0, ymin, 1.e-12);
  EXPECT_NEAR(z0, zmin, 1.e-12);
  EXPECT_NEAR(x1, xmax, 1.e-12);
  EXPECT_NEAR(y1, ymax, 1.e-12);
  EXPECT_NEAR(z1, zmax, 1.e-12);
}

/// An affine field is reproduced exactly by trilinear interpolation, so
/// every component must come back at every point, not just at the nodes.
void TestInterpolation(ComponentGrid& grid, Medium* si) {
  for (const auto& p : SamplePoints()) {
    double ex = 0., ey = 0., ez = 0., v = 0.;
    Medium* medium = nullptr;
    int status = -1;
    grid.ElectricField(p[0], p[1], p[2], ex, ey, ez, v, medium, status);
    EXPECT_EQUAL(status, 0);
    EXPECT_TRUE(medium == si);
    EXPECT_NEAR(ex, Ex(p[0], p[1], p[2]), tol);
    EXPECT_NEAR(ey, Ey(p[0], p[1], p[2]), tol);
    EXPECT_NEAR(ez, Ez(p[0], p[1], p[2]), tol);
    EXPECT_NEAR(v, Potential(p[0], p[1], p[2]), tol);
  }
}

/// Outside the mesh (and without periodicity) there is no field.
void TestOutside(ComponentGrid& grid) {
  double ex = 0., ey = 0., ez = 0., v = 0.;
  Medium* medium = nullptr;
  int status = 0;
  grid.ElectricField(xmax + 0.1, 0., 1., ex, ey, ez, v, medium, status);
  EXPECT_TRUE(status != 0);
}

/// Simple periodicity along one axis at a time: shifting the point by the
/// period must give the same field, and must not affect the other axes.
void TestPeriodicity(ComponentGrid& grid) {
  const std::array<double, 3> period = {xmax - xmin, ymax - ymin, zmax - zmin};
  for (std::size_t axis = 0; axis < 3; ++axis) {
    grid.EnablePeriodicityX(axis == 0);
    grid.EnablePeriodicityY(axis == 1);
    grid.EnablePeriodicityZ(axis == 2);
    for (const auto& p : SamplePoints()) {
      auto q = p;
      q[axis] += period[axis];
      double ex0 = 0., ey0 = 0., ez0 = 0., v0 = 0.;
      double ex1 = 0., ey1 = 0., ez1 = 0., v1 = 0.;
      Medium* m0 = nullptr;
      Medium* m1 = nullptr;
      int s0 = -1, s1 = -1;
      grid.ElectricField(p[0], p[1], p[2], ex0, ey0, ez0, v0, m0, s0);
      grid.ElectricField(q[0], q[1], q[2], ex1, ey1, ez1, v1, m1, s1);
      EXPECT_EQUAL(s0, 0);
      EXPECT_EQUAL(s1, 0);
      EXPECT_NEAR(ex1, ex0, tol);
      EXPECT_NEAR(ey1, ey0, tol);
      EXPECT_NEAR(ez1, ez0, tol);
    }
  }
  grid.EnablePeriodicityX(false);
  grid.EnablePeriodicityY(false);
  grid.EnablePeriodicityZ(false);
}

/// Mirror periodicity: reflecting about the upper edge of one axis must
/// flip the field component along that axis and leave the other two alone.
void TestMirrorPeriodicity(ComponentGrid& grid) {
  const std::array<double, 3> upper = {xmax, ymax, zmax};
  for (std::size_t axis = 0; axis < 3; ++axis) {
    grid.EnableMirrorPeriodicityX(axis == 0);
    grid.EnableMirrorPeriodicityY(axis == 1);
    grid.EnableMirrorPeriodicityZ(axis == 2);
    for (const auto& p : SamplePoints()) {
      auto q = p;
      // Reflection of p about the upper edge, i. e. in the adjacent cell.
      q[axis] = 2. * upper[axis] - p[axis];
      double e0[3] = {0., 0., 0.}, e1[3] = {0., 0., 0.};
      double v0 = 0., v1 = 0.;
      Medium* m0 = nullptr;
      Medium* m1 = nullptr;
      int s0 = -1, s1 = -1;
      grid.ElectricField(p[0], p[1], p[2], e0[0], e0[1], e0[2], v0, m0, s0);
      grid.ElectricField(q[0], q[1], q[2], e1[0], e1[1], e1[2], v1, m1, s1);
      EXPECT_EQUAL(s0, 0);
      EXPECT_EQUAL(s1, 0);
      for (std::size_t k = 0; k < 3; ++k) {
        EXPECT_NEAR(e1[k], k == axis ? -e0[k] : e0[k], tol);
      }
    }
  }
  grid.EnableMirrorPeriodicityX(false);
  grid.EnableMirrorPeriodicityY(false);
  grid.EnableMirrorPeriodicityZ(false);
}

/// Scalar tables (attachment maps) are addressed by column index and have
/// to come back unchanged, sign included: Garfield reads a negative
/// attachment coefficient as a rate per unit time rather than as an inverse
/// drift length, so a sign flip would change the meaning of the map.
void TestAttachmentMap(const std::string& fname) {
  ComponentGrid att;
  if (!EXPECT_TRUE(att.SetMesh(nx, ny, nz, xmin, xmax, ymin, ymax, zmin,
                               zmax))) {
    return;
  }
  // Columns 3 and 4 of the map are Ex and Ey; Ey is negative in part of the
  // volume, which is what makes it useful here.
  EXPECT_TRUE(att.LoadElectronAttachment(fname, "xyz", 3));
  EXPECT_TRUE(att.LoadHoleAttachment(fname, "xyz", 4));
  EXPECT_TRUE(att.HasAttachmentMap());
  bool negative = false;
  for (const auto& p : SamplePoints()) {
    double eta = 0.;
    EXPECT_TRUE(att.ElectronAttachment(p[0], p[1], p[2], eta));
    EXPECT_NEAR(eta, Ex(p[0], p[1], p[2]), tol);
    EXPECT_TRUE(att.HoleAttachment(p[0], p[1], p[2], eta));
    EXPECT_NEAR(eta, Ey(p[0], p[1], p[2]), tol);
    if (eta < 0.) negative = true;
  }
  // Make sure the sign was actually exercised.
  EXPECT_TRUE(negative);
}

/// A shifted weighting field must give, at the shifted point, what the
/// unshifted map gives at the original one.
void TestWeightingFieldOffset(const std::string& fname) {
  ComponentGrid wfield;
  if (!EXPECT_TRUE(wfield.SetMesh(nx, ny, nz, xmin, xmax, ymin, ymax, zmin,
                                  zmax))) {
    return;
  }
  constexpr bool withPotential = true;
  EXPECT_TRUE(wfield.LoadWeightingField(fname, "xyz", withPotential));
  constexpr double shift = 0.25;
  wfield.SetWeightingFieldOffset(shift, 0., 0.);
  for (const auto& p : SamplePoints()) {
    if (p[0] + shift > xmax) continue;
    double wx = 0., wy = 0., wz = 0.;
    wfield.WeightingField(p[0] + shift, p[1], p[2], wx, wy, wz, "");
    EXPECT_NEAR(wx, Ex(p[0], p[1], p[2]), tol);
    EXPECT_NEAR(wy, Ey(p[0], p[1], p[2]), tol);
    EXPECT_NEAR(wz, Ez(p[0], p[1], p[2]), tol);
    EXPECT_NEAR(wfield.WeightingPotential(p[0] + shift, p[1], p[2], ""),
                Potential(p[0], p[1], p[2]), tol);
  }
}


/// Delayed (time-dependent) weighting potential, for ComponentGrid and for
/// its sibling ComponentVoxel, which reads the same file format.
///
/// The maps are made spatially uniform, so that the value at a point depends
/// on the time alone and the two classes -- which place a map value at the
/// nodes of the mesh and at the centres of its cells respectively -- can be
/// held to the same expectation. What is under test is the handling of the
/// time argument: at a time the map was tabulated at, the value of that map
/// has to come back, and in between, the linear interpolation of its
/// neighbours. The times the map was tabulated at are the ones that matter:
/// Component::DelayedWeightingPotentials, which is what the Sensor calls,
/// asks for exactly those and nothing else.
const std::vector<double>& DelayedTimes() {
  static const std::vector<double> t = {0., 4., 10.};
  return t;
}
const std::vector<double>& DelayedPotentials() {
  static const std::vector<double> p = {0., 0.4, 0.6};
  return p;
}

/// Tabulate a uniform weighting field and potential at the nodes.
std::string WriteUniformMap(const std::size_t i) {
  const std::string fname = "Grid.test.dwp" + std::to_string(i) + ".txt";
  std::ofstream outfile(fname);
  const double dx = (xmax - xmin) / (nx - 1);
  const double dy = (ymax - ymin) / (ny - 1);
  const double dz = (zmax - zmin) / (nz - 1);
  outfile.precision(12);
  for (std::size_t ix = 0; ix < nx; ++ix) {
    for (std::size_t iy = 0; iy < ny; ++iy) {
      for (std::size_t iz = 0; iz < nz; ++iz) {
        outfile << xmin + ix * dx << " " << ymin + iy * dy << " "
                << zmin + iz * dz << " 0 " << DelayedPotentials()[i]
                << " 0 " << DelayedPotentials()[i] << "\n";
      }
    }
  }
  return fname;
}

void TestDelayedWeightingPotential() {
  const auto& times = DelayedTimes();
  const auto& pots = DelayedPotentials();
  ComponentGrid grid;
  ComponentVoxel voxel;
  EXPECT_TRUE(grid.SetMesh(nx, ny, nz, xmin, xmax, ymin, ymax, zmin, zmax));
  voxel.SetMesh(nx, ny, nz, xmin, xmax, ymin, ymax, zmin, zmax);
  constexpr bool withPotential = true;
  for (std::size_t i = 0; i < times.size(); ++i) {
    const std::string fname = WriteUniformMap(i);
    EXPECT_TRUE(grid.LoadWeightingField(fname, "xyz", times[i], withPotential));
    EXPECT_TRUE(voxel.LoadWeightingField(fname, "xyz", times[i],
                                         withPotential));
  }
  // A point well inside the mesh, away from any boundary.
  constexpr double x = 0.5, y = -0.5, z = 1.25;
  for (std::size_t i = 0; i < times.size(); ++i) {
    const double wg = grid.DelayedWeightingPotential(x, y, z, times[i], "");
    const double wv = voxel.DelayedWeightingPotential(x, y, z, times[i], "");
    std::cout << "    t = " << times[i] << " (tabulated): grid " << wg
              << ", voxel " << wv << ", expected " << pots[i] << "\n";
    EXPECT_NEAR(wg, pots[i], tol);
    EXPECT_NEAR(wv, pots[i], tol);
  }
  // Halfway between two tabulated times, the mean of the two.
  for (std::size_t i = 0; i + 1 < times.size(); ++i) {
    const double t = 0.5 * (times[i] + times[i + 1]);
    const double expected = 0.5 * (pots[i] + pots[i + 1]);
    const double wg = grid.DelayedWeightingPotential(x, y, z, t, "");
    const double wv = voxel.DelayedWeightingPotential(x, y, z, t, "");
    std::cout << "    t = " << t << " (interpolated): grid " << wg
              << ", voxel " << wv << ", expected " << expected << "\n";
    EXPECT_NEAR(wg, expected, tol);
    EXPECT_NEAR(wv, expected, tol);
  }
  // Before the first tabulated time there is no delayed response yet.
  EXPECT_NEAR(grid.DelayedWeightingPotential(x, y, z, times.front() - 1., ""),
              0., tol);
  EXPECT_NEAR(voxel.DelayedWeightingPotential(x, y, z, times.front() - 1., ""),
              0., tol);
}

}  // namespace

int main() {
  const std::string fname = WriteMap();

  MediumSilicon si;
  ComponentGrid grid;
  if (Load(grid, fname)) {
    grid.SetMedium(&si);
    TestMesh(grid);
    TestInterpolation(grid, &si);
    TestOutside(grid);
    TestPeriodicity(grid);
    TestMirrorPeriodicity(grid);
  }
  TestAttachmentMap(fname);
  TestWeightingFieldOffset(fname);
  TestDelayedWeightingPotential();
  return TEST_SUMMARY("Grid.test");
}
