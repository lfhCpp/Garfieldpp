#include <cmath>
#include <future>
#include <iostream>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentNeBem2d.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/MediumPlastic.hh"

using namespace Garfield;

namespace {

/// Build a coaxial cell: a wire in the centre of a (nearly) circular tube.
void Build(ComponentNeBem2d& cmp, Medium* medium) {
  constexpr double rTube = 2.;
  constexpr std::size_t n = 60;
  std::vector<double> xv(n, 0.);
  std::vector<double> yv(n, 0.);
  for (std::size_t i = 0; i < n; ++i) {
    const double phi = i * TwoPi / n;
    xv[i] = rTube * cos(phi);
    yv[i] = rTube * sin(phi);
  }
  cmp.AddRegion(xv, yv, medium, 1, 0.);
  cmp.AddWire(0., 0., 0.02, 5000.);
  cmp.SetNumberOfDivisions(5);
}

/// The solution used to be computed on the field-evaluation path, without a
/// lock: several threads evaluating the field of a cell that has not been
/// initialised yet would each run the whole boundary-element solve, writing
/// the elements and the influence matrix under one another.
void TestConcurrentInitialisation() {
  constexpr unsigned int nWorkers = 8;
  constexpr unsigned int nTrials = 10;
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  ComponentNeBem2d reference;
  Build(reference, &gas);
  double ex = 0., ey = 0., ez = 0., v = 0.;
  Medium* m = nullptr;
  int status = 0;
  reference.ElectricField(0.5, 0.3, 0., ex, ey, ez, v, m, status);
  std::printf("Concurrent initialisation: reference V = %.6f\n", v);

  unsigned int nBad = 0;
  for (unsigned int trial = 0; trial < nTrials; ++trial) {
    // A fresh cell each time: the first field evaluation initialises it.
    ComponentNeBem2d cmp;
    Build(cmp, &gas);
    std::vector<std::future<double>> futures;
    for (unsigned int i = 0; i < nWorkers; ++i) {
      futures.push_back(std::async(std::launch::async, [&cmp]() {
        double ex1 = 0., ey1 = 0., ez1 = 0., v1 = 0.;
        Medium* m1 = nullptr;
        int st = 0;
        cmp.ElectricField(0.5, 0.3, 0., ex1, ey1, ez1, v1, m1, st);
        return v1;
      }));
    }
    for (auto& future : futures) {
      if (future.get() != v) ++nBad;
    }
  }
  std::printf("Concurrent initialisation: %u of %u evaluations disagree\n",
              nBad, nWorkers * nTrials);
  EXPECT_EQUAL(nBad, 0u);
}

/// Wire in the centre of a (nearly) circular tube, compared with the
/// analytic solution for a coaxial line.
void TestCoaxial() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  ComponentNeBem2d cmp;
  // Tube, approximated by a regular polygon.
  constexpr double rTube = 2.;
  constexpr std::size_t n = 60;
  std::vector<double> xv(n, 0.);
  std::vector<double> yv(n, 0.);
  for (std::size_t i = 0; i < n; ++i) {
    const double phi = i * TwoPi / n;
    xv[i] = rTube * cos(phi);
    yv[i] = rTube * sin(phi);
  }
  cmp.AddRegion(xv, yv, &gas, 1, 0.);
  // Wire.
  constexpr double v0 = 5000.;
  constexpr double rWire = 0.01;
  cmp.AddWire(0., 0., 2 * rWire, v0);
  cmp.SetNumberOfDivisions(5);
  if (!EXPECT_TRUE(cmp.Initialise())) return;

  const double lnr = log(rTube / rWire);
  double maxdv = 0.;
  double maxdf = 0.;
  for (const double r : {0.05, 0.5, 1.}) {
    for (const double phi : {0., 0.4, 2.}) {
      const double x = r * cos(phi);
      const double y = r * sin(phi);
      double ex = 0., ey = 0., ez = 0., v = 0.;
      Medium* medium = nullptr;
      int status = 0;
      cmp.ElectricField(x, y, 0., ex, ey, ez, v, medium, status);
      if (!EXPECT_EQUAL(status, 0)) continue;
      const double vAna = v0 * log(rTube / r) / lnr;
      const double eAna = v0 / (r * lnr);
      const double er = (ex * x + ey * y) / r;
      maxdv = std::max(maxdv, std::fabs(v - vAna) / v0);
      maxdf = std::max(maxdf, std::fabs(er - eAna) / eAna);
    }
  }
  std::cout << "Coaxial: max. rel. deviations: potential " << maxdv
            << ", field " << maxdf << ".\n";
  EXPECT_LE(maxdv, 1.e-3);
  EXPECT_LE(maxdf, 1.e-3);
}

/// Parallel-plate capacitor with a dielectric slab in the middle,
/// compared with the analytic (1D) solution. Exercises both the
/// conductor and the dielectric-interface boundary conditions.
void TestDielectric() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);
  constexpr double eps = 5.;
  MediumPlastic plastic(eps);

  ComponentNeBem2d cmp;
  cmp.SetMedium(&gas);
  cmp.SetNumberOfDivisions(10);
  constexpr double delta = 1.;
  constexpr double v0 = 100.;
  const double yMin = -10 * delta;
  const double yMax = 10 * delta;
  // Left and right conducting plates.
  const double xMin = -1.5 * delta;
  const double xMax = 1.5 * delta;
  cmp.AddSegment(xMin, yMin, xMin, yMax, v0);
  cmp.AddSegment(xMax, yMin, xMax, yMax, -v0);
  // Dielectric slab.
  const double xD = 0.5 * delta;
  cmp.AddRegion({-xD, -xD, xD, xD}, {yMin, yMax, yMax, yMin}, &plastic);
  if (!EXPECT_TRUE(cmp.Initialise())) return;

  // Analytic solution (infinite plates).
  const double f1 = (2. * v0 / delta) / (2. + 1. / eps);
  const double f2 = f1 / eps;
  double maxdf = 0.;
  for (const double x : {-1., 0., 1.}) {
    const double eAna = std::fabs(x) > xD ? f1 : f2;
    double ex = 0., ey = 0., ez = 0., v = 0.;
    Medium* medium = nullptr;
    int status = 0;
    cmp.ElectricField(x, 0., 0., ex, ey, ez, v, medium, status);
    if (!EXPECT_EQUAL(status, 0)) continue;
    maxdf = std::max(maxdf, std::fabs(ex - eAna) / eAna);
    // The medium must be the one the point lies in.
    if (!EXPECT_TRUE(medium != nullptr)) continue;
    const std::string expected = std::fabs(x) > xD ? "Ar" : "Plastic";
    EXPECT_EQUAL(std::string(medium->GetName()), expected);
  }
  // Potential at the mid-plane should be zero by symmetry.
  double ex = 0., ey = 0., ez = 0., v = 0.;
  Medium* medium = nullptr;
  int status = 0;
  cmp.ElectricField(0., 0., 0., ex, ey, ez, v, medium, status);
  std::cout << "Dielectric: max. rel. field deviation " << maxdf
            << ", V(0, 0) = " << v << ".\n";
  EXPECT_LE(maxdf, 1.e-3);
  // The potential at the mid-plane is zero by symmetry.
  EXPECT_NEAR(v, 0., 1.e-3 * v0);
}

}  // namespace

int main() {
  TestCoaxial();
  TestDielectric();
  TestConcurrentInitialisation();
  return TEST_SUMMARY("NeBem2d.test");
}
