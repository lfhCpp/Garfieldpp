// The three-dimensional boundary-element solver (ComponentNeBem3d).
//
// A parallel-plate capacitor is the one geometry whose solution is known:
// between plates that are much wider than their separation the field is
// uniform and equal to the voltage difference over the gap, the potential
// falls linearly across it, and everything is symmetric about the axis.
// That is enough to tell a working solver from a broken one, and it is the
// regression guard the plan has been asking for since the neBEM work of
// 2026-06.
//
// Note that neBEM keeps its state in globals: there can be one
// ComponentNeBem3d per process, so the checks below share a single
// component and a single solution.

#include "Garfield/ComponentNeBem3d.hh"

#include <cmath>
#include <iostream>
#include <string>

#include "Assert.hh"
#include "Garfield/GeometrySimple.hh"
#include "Garfield/MediumSilicon.hh"
#include "Garfield/SolidBox.hh"

using namespace Garfield;

namespace {

// Plates of 10 x 10 cm, 2 mm thick, with their inner faces 8 mm apart.
constexpr double lPlate = 5.;
constexpr double tPlate = 0.1;
constexpr double zPlate = 0.5;
constexpr double gap = 2. * (zPlate - tPlate);
constexpr double v0 = 1000.;
/// Field between the plates: the voltage difference over the gap.
constexpr double eAna = v0 / gap;
const char* label = "readout";

/// Potential of the analytic solution at a height z.
double vAna(const double z) { return 0.5 * v0 - eAna * z; }

/// The field between the plates is uniform, along the axis, and of the
/// size the voltage difference and the gap prescribe.
void TestField(ComponentNeBem3d& cmp) {
  double maxdev = 0.;
  double maxTransverse = 0.;
  for (const double z : {-0.3, -0.15, 0., 0.15, 0.3}) {
    for (const double x : {0., 1.}) {
      const auto e = cmp.ElectricField(x, 0., z);
      maxdev = std::max(maxdev, std::abs(e[2] - eAna));
      maxTransverse = std::max(maxTransverse,
                               std::max(std::abs(e[0]), std::abs(e[1])));
    }
  }
  std::cout << "Field between the plates: largest deviation from " << eAna
            << " V/cm is " << maxdev << " V/cm, largest transverse component "
            << maxTransverse << " V/cm.\n";
  // The plates are wide compared with the gap, but not infinite.
  EXPECT_LE(maxdev, 0.01 * eAna);
  EXPECT_LE(maxTransverse, 0.01 * eAna);
}

/// The potential falls linearly across the gap, and is half the applied
/// voltage in the middle -- the latter by symmetry, so it must hold to
/// much better than the accuracy of the discretisation.
void TestPotential(ComponentNeBem3d& cmp) {
  EXPECT_NEAR(cmp.ElectricPotential(0., 0., 0.), 0.5 * v0, 1.e-6 * v0);
  double maxdev = 0.;
  for (const double z : {-0.3, -0.15, 0.15, 0.3}) {
    maxdev = std::max(maxdev, std::abs(cmp.ElectricPotential(0., 0., z) -
                                       vAna(z)));
  }
  std::cout << "Potential between the plates: largest deviation "
            << maxdev << " V.\n";
  EXPECT_LE(maxdev, 0.01 * v0);
}

/// The geometry is symmetric under a rotation by 180 degrees about the
/// axis and under reflection in the mid-plane (with the two potentials
/// exchanged). The solution has to be as well.
void TestSymmetry(ComponentNeBem3d& cmp) {
  double maxdev = 0.;
  double maxdevMirror = 0.;
  for (const double x : {0.5, 2.}) {
    for (const double z : {-0.2, 0.1}) {
      const double v = cmp.ElectricPotential(x, 0., z);
      maxdev = std::max(maxdev, std::abs(cmp.ElectricPotential(-x, 0., z) - v));
      maxdev = std::max(maxdev, std::abs(cmp.ElectricPotential(0., x, z) - v));
      // Reflecting in the mid-plane swaps the electrodes.
      maxdevMirror = std::max(maxdevMirror,
                              std::abs(cmp.ElectricPotential(x, 0., -z) -
                                       (v0 - v)));
    }
  }
  std::cout << "Symmetry: largest deviation " << maxdev
            << " V (rotation), " << maxdevMirror << " V (mirror).\n";
  EXPECT_LE(maxdev, 1.e-6 * v0);
  EXPECT_LE(maxdevMirror, 1.e-3 * v0);
}

/// The weighting potential of an electrode is the solution with that
/// electrode at one volt and the others grounded: between the plates it
/// falls linearly from one to zero.
void TestWeightingPotential(ComponentNeBem3d& cmp) {
  double maxdev = 0.;
  for (const double z : {-0.3, -0.15, 0., 0.15, 0.3}) {
    const double w = cmp.WeightingPotential(0., 0., z, label);
    // The labelled plate is the one at negative z.
    maxdev = std::max(maxdev, std::abs(w - (0.5 - z / gap)));
  }
  std::cout << "Weighting potential: largest deviation " << maxdev << ".\n";
  EXPECT_LE(maxdev, 0.01);
  // The weighting field is minus its gradient, and points along the axis.
  double wx = 0., wy = 0., wz = 0.;
  cmp.WeightingField(0., 0., 0., wx, wy, wz, label);
  std::cout << "Weighting field at the centre: (" << wx << ", " << wy << ", "
            << wz << ") 1/cm.\n";
  EXPECT_NEAR(wz, 1. / gap, 0.01 / gap);
  EXPECT_NEAR(wx, 0., 0.01 / gap);
  EXPECT_NEAR(wy, 0., 0.01 / gap);
  // An electrode that does not exist has no weighting potential.
  EXPECT_NEAR(cmp.WeightingPotential(0., 0., 0., "nonexistent"), 0., 1.e-12);
}

}  // namespace

int main() {
  MediumSilicon si;
  GeometrySimple geo;
  SolidBox lower(0., 0., -zPlate, lPlate, lPlate, tPlate);
  lower.SetBoundaryPotential(v0);
  lower.SetLabel(label);
  SolidBox upper(0., 0., zPlate, lPlate, lPlate, tPlate);
  upper.SetBoundaryPotential(0.);
  geo.AddSolid(&lower, &si);
  geo.AddSolid(&upper, &si);

  ComponentNeBem3d cmp;
  cmp.SetGeometry(&geo);
  // Coarse elements: the solution of this geometry does not need more, and
  // the solver inverts a dense matrix.
  cmp.SetTargetElementSize(2.5);
  if (!EXPECT_TRUE(cmp.Initialise())) {
    return TEST_SUMMARY("NeBem3d.test");
  }
  std::cout << cmp.GetNumberOfPrimitives() << " primitives, "
            << cmp.GetNumberOfElements() << " elements.\n";
  EXPECT_GT(cmp.GetNumberOfPrimitives(), std::size_t(0));
  EXPECT_GT(cmp.GetNumberOfElements(), cmp.GetNumberOfPrimitives());

  TestField(cmp);
  TestPotential(cmp);
  TestSymmetry(cmp);
  TestWeightingPotential(cmp);
  return TEST_SUMMARY("NeBem3d.test");
}
