#include <cmath>
#include <iostream>
#include <string>

#include "Assert.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/ComponentPoisson2d.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

namespace {

constexpr double d = 0.1;  // Gap [cm].

/// Deposit line charges sampling a uniform density and compare with
/// the analytic solution.
void TestDeposition(Medium* gas) {
  constexpr double n0 = 1.e8;  // Ion density [cm-3].
  ComponentPoisson2d cmp;
  cmp.AddRegion({0., d, d, 0.}, {0., 0., d, d}, gas);
  cmp.AddElectrode(0., 0., d, 0., 0., "bottom");
  cmp.AddElectrode(0., d, d, d, 0., "top");
  cmp.SetMeshGranularity(0.005, 0.005);
  cmp.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(cmp.Initialise())) return;
  // Sample the uniform density on a regular grid of line charges.
  constexpr size_t nSamples = 100;
  constexpr double step = d / nSamples;
  constexpr double dq = n0 * step * step;  // [e / cm]
  size_t nDropped = 0;
  for (size_t i = 0; i < nSamples; ++i) {
    for (size_t j = 0; j < nSamples; ++j) {
      if (!cmp.AddCharge((i + 0.5) * step, (j + 0.5) * step, dq)) ++nDropped;
    }
  }
  EXPECT_EQUAL(nDropped, size_t(0));
  // The deposited charge must add up to the sampled one.
  EXPECT_CLOSE(cmp.GetTotalDepositedCharge(), n0 * d * d, 1.e-9);
  if (!EXPECT_TRUE(cmp.Solve())) return;
  const double rho = n0 * ElementaryCharge;
  double maxdv = 0.;
  for (const double y : {0.25 * d, 0.5 * d, 0.7 * d}) {
    double ex, ey, ez, v;
    Medium* medium = nullptr;
    int status = -1;
    cmp.ElectricField(0.5 * d, y, 0., ex, ey, ez, v, medium, status);
    if (!EXPECT_EQUAL(status, 0)) continue;
    const double vAna = 0.5 * rho * y * (d - y) / VacuumPermittivity;
    maxdv = std::max(maxdv, std::fabs(v - vAna) / vAna);
  }
  std::cout << "Deposition: max. rel. potential error " << maxdv << ".\n";
  EXPECT_LE(maxdv, 5.e-3);
  // Clearing the charge must restore the charge-free solution.
  cmp.ClearCharge();
  if (!EXPECT_TRUE(cmp.Solve())) return;
  double ex, ey, ez, v;
  Medium* medium = nullptr;
  int status = -1;
  cmp.ElectricField(0.5 * d, 0.5 * d, 0., ex, ey, ez, v, medium, status);
  EXPECT_NEAR(v, 0., 1.e-9);
}

/// Lazy weighting potentials: sum rule and explicit request.
void TestLazyWeighting(Medium* gas) {
  constexpr double vb = 100.;
  ComponentPoisson2d cmp;
  cmp.AddRegion({0., d, d, 0.}, {0., 0., d, d}, gas);
  cmp.AddElectrode(0., 0., d, 0., vb, "bottom");
  cmp.AddElectrode(0., d, d, d, 0., "top");
  cmp.SetMeshGranularity(0.01, 0.01);
  cmp.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(cmp.Initialise())) return;
  EXPECT_EQUAL(cmp.GetElectrodeLabels().size(), size_t(2));
  if (!EXPECT_TRUE(cmp.RequestWeightingPotential("top"))) return;
  double maxdev = 0.;
  for (const double y : {0.2 * d, 0.6 * d}) {
    const double sum = cmp.WeightingPotential(0.4 * d, y, 0., "bottom") +
                       cmp.WeightingPotential(0.4 * d, y, 0., "top");
    maxdev = std::max(maxdev, std::fabs(sum - 1.));
  }
  std::cout << "LazyWeighting: max. deviation of the sum " << maxdev << ".\n";
  // The weighting potentials of all electrodes must add up to one.
  EXPECT_LE(maxdev, 1.e-9);
  // Bias change after initialisation.
  cmp.SetVoltage("bottom", 2 * vb);
  if (!EXPECT_TRUE(cmp.Solve())) return;
  double ex, ey, ez, v;
  Medium* medium = nullptr;
  int status = -1;
  cmp.ElectricField(0.5 * d, 0.5 * d, 0., ex, ey, ez, v, medium, status);
  EXPECT_CLOSE(v, vb, 1.e-9);
}

/// Axisymmetric mode: uniformly charged cylinder inside a grounded
/// tube. The quadratic solution V(r) = rho (R^2 - r^2) / (4 eps) is
/// reproduced exactly. Also checks the Cartesian evaluation off the
/// (r, z) plane and ring-charge deposition.
void TestAxisymmetric(Medium* gas) {
  constexpr double rTube = 0.5;  // [cm]
  constexpr double length = 1.;  // [cm]
  constexpr double n0 = 1.e8;    // Ion density [cm-3].
  auto build = [&](ComponentPoisson2d& cmp) {
    cmp.SetAxisymmetric();
    cmp.AddRegion({0., rTube, rTube, 0.}, {0., 0., length, length}, gas);
    // Grounded tube wall (a cylinder in axisymmetric mode).
    cmp.AddElectrode(rTube, 0., rTube, length, 0., "wall");
    cmp.SetMeshGranularity(0.025, 0.025);
    cmp.SetTolerance(1.e-12);
  };
  ComponentPoisson2d cmp;
  build(cmp);
  cmp.SetSpaceCharge([](double, double) { return n0; });
  if (!EXPECT_TRUE(cmp.Initialise())) return;
  const double rho = n0 * ElementaryCharge;
  auto vAna = [&](const double r) {
    return 0.25 * rho * (rTube * rTube - r * r) / VacuumPermittivity;
  };
  double maxdv = 0., maxdf = 0.;
  // Evaluate at Cartesian points off the (r, z) plane.
  for (const double r : {0.1 * rTube, 0.5 * rTube, 0.85 * rTube}) {
    for (const double phi : {0., 0.7, 2.3}) {
      // Default symmetry axis: z; the radial plane is (x, y).
      const double x = r * cos(phi);
      const double y = r * sin(phi);
      double ex, ey, ez, v;
      Medium* medium = nullptr;
      int status = -1;
      cmp.ElectricField(x, y, 0.5 * length, ex, ey, ez, v, medium, status);
      if (!EXPECT_EQUAL(status, 0)) continue;
      maxdv = std::max(maxdv, std::fabs(v - vAna(r)));
      // Radial field: E_r = rho r / (2 eps); E must point radially.
      const double erAna = 0.5 * rho * r / VacuumPermittivity;
      const double er = (ex * x + ey * y) / r;
      const double et = (ey * x - ex * y) / r;
      maxdf = std::max(maxdf, std::fabs(er - erAna));
      maxdf = std::max(maxdf, std::fabs(et));
      maxdf = std::max(maxdf, std::fabs(ez));
    }
  }
  std::cout << "Axisymmetric: max. errors: potential " << maxdv
            << " V, field " << maxdf << " V/cm.\n";
  EXPECT_LE(maxdv, 1.e-6);
  EXPECT_LE(maxdf, 1.e-4);
  // Same charge, deposited as rings.
  ComponentPoisson2d cmp2;
  build(cmp2);
  if (!EXPECT_TRUE(cmp2.Initialise())) return;
  constexpr size_t nr = 100, nz = 100;
  constexpr double dr = rTube / nr;
  constexpr double dz = length / nz;
  for (size_t i = 0; i < nr; ++i) {
    const double r = (i + 0.5) * dr;
    const double dq = n0 * TwoPi * r * dr * dz;  // Ring charge [e].
    for (size_t j = 0; j < nz; ++j) {
      if (!EXPECT_TRUE(cmp2.AddCharge(r, (j + 0.5) * dz, dq))) return;
    }
  }
  if (!EXPECT_TRUE(cmp2.Solve())) return;
  double maxdv2 = 0.;
  for (const double r : {0.2 * rTube, 0.6 * rTube}) {
    double ex, ey, ez, v;
    Medium* medium = nullptr;
    int status = -1;
    cmp2.ElectricField(r, 0., 0.5 * length, ex, ey, ez, v, medium, status);
    if (!EXPECT_EQUAL(status, 0)) continue;
    maxdv2 = std::max(maxdv2, std::fabs(v - vAna(r)) / vAna(r));
  }
  std::cout << "Axisymmetric: max. rel. ring-deposition error " << maxdv2
            << ".\n";
  EXPECT_LE(maxdv2, 5.e-3);
}

/// Axisymmetric mode: coaxial capacitor (drift tube). The logarithmic
/// potential is not polynomial; check with a moderate tolerance.
void TestCoax(Medium* gas) {
  constexpr double rWire = 0.01;  // [cm]
  constexpr double rTube = 0.5;   // [cm]
  constexpr double length = 0.4;  // [cm]
  constexpr double v0 = 1000.;    // [V]
  ComponentPoisson2d cmp;
  cmp.SetAxisymmetric();
  cmp.AddRegion({rWire, rTube, rTube, rWire}, {0., 0., length, length}, gas);
  cmp.AddElectrode(rWire, 0., rWire, length, v0, "wire");
  cmp.AddElectrode(rTube, 0., rTube, length, 0., "tube");
  cmp.SetMeshGranularity(0.002, 0.02);
  cmp.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(cmp.Initialise())) return;
  const double lnr = log(rTube / rWire);
  double maxdv = 0.;
  for (const double r : {0.03, 0.1, 0.3}) {
    double ex, ey, ez, v;
    Medium* medium = nullptr;
    int status = -1;
    cmp.ElectricField(r, 0., 0.5 * length, ex, ey, ez, v, medium, status);
    if (!EXPECT_EQUAL(status, 0)) continue;
    const double vAna = v0 * log(rTube / r) / lnr;
    maxdv = std::max(maxdv, std::fabs(v - vAna) / v0);
  }
  std::cout << "Coax: max. rel. potential error " << maxdv << ".\n";
  EXPECT_LE(maxdv, 1.e-3);
}

/// Combine an analytic drift-tube field (wire along z) with the
/// space-charge contribution from the axisymmetric solver, superposed
/// via a Sensor.
void TestTubeSuperposition(Medium* gas) {
  constexpr double rWire = 0.01;  // [cm]
  constexpr double rTube = 0.5;   // [cm]
  constexpr double length = 0.4;  // [cm]
  constexpr double v0 = 1000.;    // [V]
  constexpr double n0 = 5.e7;     // Ion density [cm-3].
  // Analytic coaxial field.
  ComponentAnalyticField coax;
  coax.SetMedium(gas);
  coax.AddTube(rTube, 0., 0);
  coax.AddWire(0., 0., 2 * rWire, v0);
  // Space-charge contribution: annulus with uniform ion density,
  // both boundaries grounded (the bias lives in the analytic part).
  ComponentPoisson2d sc;
  sc.SetAxisymmetric();  // Axis along z, like the analytic field.
  sc.AddRegion({rWire, rTube, rTube, rWire}, {0., 0., length, length}, gas);
  sc.AddElectrode(rWire, 0., rWire, length, 0., "wire");
  sc.AddElectrode(rTube, 0., rTube, length, 0., "tube");
  sc.SetSpaceCharge([](double, double) { return n0; });
  sc.SetMeshGranularity(0.002, 0.01);
  sc.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(sc.Initialise())) return;
  Sensor sensor;
  sensor.AddComponent(&coax);
  sensor.AddComponent(&sc);
  // Analytic space-charge field in the annulus with phi(a) = phi(b) = 0:
  //   E_r(r) = rho r / (2 eps) - B / r,
  //   B = rho (b^2 - a^2) / (4 eps ln(b/a)).
  const double rho = n0 * ElementaryCharge;
  const double bCoef = 0.25 * rho * (rTube * rTube - rWire * rWire) /
                       (VacuumPermittivity * log(rTube / rWire));
  const double lnr = log(rTube / rWire);
  double maxdf = 0.;
  for (const double r : {0.05, 0.15, 0.35}) {
    for (const double phi : {0.3, 1.9}) {
      const double x = r * cos(phi);
      const double y = r * sin(phi);
      double ex, ey, ez;
      Medium* medium = nullptr;
      int status = -1;
      sensor.ElectricField(x, y, 0.5 * length, ex, ey, ez, medium, status);
      if (!EXPECT_EQUAL(status, 0)) continue;
      const double er = (ex * x + ey * y) / r;
      const double erAna = v0 / (r * lnr) +
                           0.5 * rho * r / VacuumPermittivity - bCoef / r;
      maxdf = std::max(maxdf, std::fabs(er - erAna) / std::fabs(erAna));
    }
  }
  std::cout << "TubeSuperposition: max. rel. field error " << maxdf << ".\n";
  EXPECT_LE(maxdf, 2.e-3);
}

}  // namespace

int main() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);
  TestDeposition(&gas);
  TestLazyWeighting(&gas);
  TestAxisymmetric(&gas);
  TestCoax(&gas);
  TestTubeSuperposition(&gas);
  return TEST_SUMMARY("Poisson2d.test");
}
