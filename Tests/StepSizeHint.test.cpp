#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/ComponentCST.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/ComponentGrid.hh"
#include "Garfield/ComponentNeBem2d.hh"
#include "Garfield/ComponentNeBem3dMap.hh"
#include "Garfield/ComponentParallelPlate.hh"
#include "Garfield/ComponentUser.hh"
#include "Garfield/ComponentVoxel.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumSilicon.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

namespace {

/// The step size hint of a component is the length scale on which its
/// field is resolved: cell or element size of a map, smallest electrode
/// distance of an analytic field, thinnest layer of a stack. A component
/// without such a scale returns a negative value, and the sensor takes
/// the smallest positive hint over its components.
void TestHints() {
  std::cout << "Step size hints:\n";
  MediumSilicon si;

  // No scale at all.
  ComponentConstant constant;
  constant.SetElectricField(0., 0., 1000.);
  EXPECT_LT(constant.StepSizeHint(), 0.);
  EXPECT_LT(constant.StepSizeHint(0., 0., 0.), 0.);

  // Regular grid: 0.5 um cells along y, 10 um along x, a single node in z.
  ComponentGrid grid;
  EXPECT_TRUE(grid.SetMesh(11, 81, 1, -0.05, 0.05, 0., 40.e-4, -0.1, 0.1));
  EXPECT_CLOSE(grid.StepSizeHint(0., 20.e-4, 0.), 0.5e-4, 1.e-9);
  // Cylindrical mesh: the azimuthal spacing scales with the radius.
  ComponentGrid cyl;
  cyl.SetCylindricalCoordinates();
  EXPECT_TRUE(cyl.SetMesh(11, 37, 1, 0.1, 1.1, 0., TwoPi, -1., 1.));
  EXPECT_CLOSE(cyl.StepSizeHint(0.2, 0., 0.), std::min(0.1, 0.2 * TwoPi / 36.),
               1.e-9);
  EXPECT_CLOSE(cyl.StepSizeHint(1., 0., 0.), 0.1, 1.e-9);

  // Voxels: cells of 2 x 1 x 5 um.
  ComponentVoxel voxel;
  voxel.SetMesh(50, 100, 20, -0.005, 0.005, 0., 0.01, 0., 0.01);
  EXPECT_CLOSE(voxel.StepSizeHint(), 1.e-4, 1.e-9);

  // neBEM field map on a regular grid of nodes.
  ComponentNeBem3dMap nebemMap;
  nebemMap.SetMesh(11, 21, 2, 0., 1., 0., 1., 0., 1.);
  EXPECT_CLOSE(nebemMap.StepSizeHint(), 0.05, 1.e-9);

  // Parallel plates: a 0.3 mm gas gap between 2 mm and 0.5 mm of glass.
  ComponentParallelPlate plates;
  plates.Setup(3, {8., 1., 8.}, {0.2, 0.03, 0.05}, 1000.);
  EXPECT_CLOSE(plates.StepSizeHint(), 0.03, 1.e-9);

  // Analytic field: two wires 2 mm apart, a plane 1 mm from one of them.
  ComponentAnalyticField cell;
  cell.SetMedium(&si);
  cell.AddWire(0., 0., 0.002, 1000.);
  cell.AddWire(0.2, 0., 0.002, 1000.);
  cell.AddPlaneY(-0.1, 0.);
  EXPECT_CLOSE(cell.StepSizeHint(), 0.1, 1.e-9);
  // A wire off the axis of a tube: the wall is closer than the radius.
  ComponentAnalyticField tube;
  tube.SetMedium(&si);
  tube.AddTube(1., 0., 0);
  tube.AddWire(0.6, 0., 0.002, 1000.);
  EXPECT_CLOSE(tube.StepSizeHint(), 0.4, 1.e-9);

  // User component: whatever the function says.
  ComponentUser user;
  user.SetElectricField([](const double, const double, const double,
                           double& ex, double& ey, double& ez) {
    ex = ey = 0.;
    ez = 1000.;
  });
  EXPECT_LT(user.StepSizeHint(0., 0., 0.), 0.);
  user.SetStepSizeHint([](const double, const double y, const double) {
    return y > 0.5 ? 1.e-5 : 1.e-3;
  });
  EXPECT_CLOSE(user.StepSizeHint(0., 0.9, 0.), 1.e-5, 1.e-12);
  EXPECT_CLOSE(user.StepSizeHint(0., 0.1, 0.), 1.e-3, 1.e-12);

  // Boundary elements of a 2D BEM cell: a wire in a polygonal tube.
  ComponentNeBem2d bem;
  constexpr std::size_t n = 60;
  std::vector<double> xv(n, 0.), yv(n, 0.);
  for (std::size_t i = 0; i < n; ++i) {
    xv[i] = 2. * cos(i * TwoPi / n);
    yv[i] = 2. * sin(i * TwoPi / n);
  }
  bem.AddRegion(xv, yv, &si, 1, 0.);
  bem.AddWire(0., 0., 0.02, 5000.);
  bem.SetNumberOfDivisions(5);
  EXPECT_LT(bem.StepSizeHint(), 0.);  // Not initialised yet.
  EXPECT_TRUE(bem.Initialise());
  const double hBem = bem.StepSizeHint();
  std::cout << "  neBEM 2d: shortest element " << hBem << " cm.\n";
  EXPECT_GT(hBem, 0.);
  // No element is longer than a tube edge divided into 5.
  EXPECT_LT(hBem, 2. * 2. * sin(Pi / n) / 5. + 1.e-9);

  // CST map (structured hexahedral mesh): the shortest edge of the cell
  // containing the point, zero outside the map.
  if (const char* dir = std::getenv("GARFIELD_MAP_DIR")) {
    ComponentCST cst;
    const std::string fname =
        std::string(dir) + "/CST/drift_std_200_320_2500.efm";
    if (EXPECT_TRUE(cst.Initialise(fname, "m"))) {
      double xmin, ymin, zmin, xmax, ymax, zmax;
      EXPECT_TRUE(cst.GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax));
      const double h = cst.StepSizeHint(0.5 * (xmin + xmax), 0.5 * (ymin + ymax),
                                        0.5 * (zmin + zmax));
      std::cout << "  CST: cell edge at the centre " << h << " cm.\n";
      EXPECT_GT(h, 0.);
      EXPECT_LT(h, std::min({xmax - xmin, ymax - ymin, zmax - zmin}));
      EXPECT_EQUAL(cst.StepSizeHint(xmax + 1., ymin, zmin), 0.);
    }
  } else {
    std::cout << "  GARFIELD_MAP_DIR not set, CST map skipped.\n";
  }

  // The sensor takes the smallest positive hint of its components.
  Sensor sensor;
  sensor.AddComponent(&constant);
  sensor.AddComponent(&user);
  sensor.AddComponent(&grid);
  EXPECT_CLOSE(sensor.StepSizeHint(0., 0.9, 0.), 1.e-5, 1.e-12);
  EXPECT_CLOSE(sensor.StepSizeHint(0., 0.1, 0.), 0.5e-4, 1.e-9);
}

}  // namespace

int main() {
  TestHints();
  return TEST_SUMMARY("StepSizeHint.test");
}
