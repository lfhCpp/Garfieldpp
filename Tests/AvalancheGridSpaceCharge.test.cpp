// Tests of the grid-based avalanche calculation with space charge.
//
// The tests use a gas with field-independent transport parameters, so that
// the outcome can be compared to the analytic Townsend growth over the gap.
// Unless stated otherwise, diffusion and the space-charge effect are
// switched off; with a fixed seed the calculation is then reproducible,
// which is used to check that an instance can be reused.

#include "Garfield/AvalancheGridSpaceCharge.hh"

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "UniformGas.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/ComponentParallelPlate.hh"
#include "Garfield/Medium.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

namespace {

using Testing::UniformGas;

constexpr double dGas = 0.02;    ///< thickness of a gas gap [cm]
constexpr double dPlate = 0.02;  ///< thickness of a resistive plate [cm]
constexpr unsigned int seed = 4321;
constexpr int nz = 100;    ///< grid points across a gas gap
constexpr long nStart = 500;  ///< number of seed electrons

/// Stack of nGaps gas gaps separated by resistive plates.
struct Rpc {
  UniformGas gas;
  ComponentParallelPlate cmp;
  Sensor sensor;
  /// Centre of each gas gap.
  std::vector<double> centre;
  /// Do the electrons drift towards larger y?
  bool up = true;
  /// Magnitude of the background field in the gas gaps [V/cm].
  double ebkg = 0.;

  explicit Rpc(const unsigned int nGaps) {
    std::vector<double> d = {dPlate};
    std::vector<double> eps = {8.};
    for (unsigned int i = 0; i < nGaps; ++i) {
      d.push_back(dGas);
      eps.push_back(1.);
      d.push_back(dPlate);
      eps.push_back(8.);
    }
    cmp.Setup(d.size(), eps, d, -6000., {});
    cmp.SetMedium(&gas);
    sensor.AddComponent(&cmp);
    double y = dPlate;
    for (unsigned int i = 0; i < nGaps; ++i) {
      centre.push_back(y + 0.5 * dGas);
      y += dGas + dPlate;
    }
    // Determine the drift direction from the field in the first gap.
    double ex = 0., ey = 0., ez = 0.;
    Medium* medium = nullptr;
    int status = 0;
    sensor.ElectricField(0., centre[0], 0., ex, ey, ez, medium, status);
    up = ey < 0.;
    ebkg = std::abs(ey);
  }

  /// Number of grid steps of a grid covering all gas gaps.
  int Steps() const { return nz * (2 * int(centre.size()) - 1); }
  /// Spacing of that grid.
  double Dz() const {
    return (Top(centre.size() - 1) - Bottom(0)) / Steps();
  }

  /// Lower edge of a gas gap (just inside it).
  double Bottom(const size_t i) const { return centre[i] - 0.5 * dGas + 1.e-8; }
  /// Upper edge of a gas gap (just inside it).
  double Top(const size_t i) const { return centre[i] + 0.5 * dGas - 1.e-8; }
  /// Position at which the electrons enter the gap, on a grid node.
  double Cathode(const size_t i) const { return up ? Bottom(i) : Top(i); }
  /// Distance travelled by an electron crossing the gap.
  double Length() const { return Top(0) - Bottom(0); }
};

/// Expected number of ions created by n electrons drifting over a distance
/// d: dn/dx = alpha * n(x) with n(x) = n exp((alpha - eta) x).
double ExpectedIons(const double n, const double alpha, const double eta,
                    const double d) {
  if (std::abs(alpha) < 1.e-8) return 0.;
  if (std::abs(alpha - eta) < 1.e-8) return n * alpha * d;
  return n * alpha * std::expm1((alpha - eta) * d) / (alpha - eta);
}

/// Relative width of the avalanche-size distribution for n seed electrons.
double RelativeWidth(const double n, const double alpha, const double eta) {
  if (alpha < 1.e-8) return 1. / sqrt(n);
  const double k = eta / alpha;
  if (std::abs(k - 1.) < 1.e-8) return 1. / sqrt(n);
  return sqrt(std::abs((1. + k) / (1. - k)) / n);
}

/// Result of one avalanche, used to compare runs with each other.
struct Result {
  long ions = 0;
  std::vector<std::pair<double, long> > evolution;
  bool operator==(const Result& other) const {
    return ions == other.ions && evolution == other.evolution;
  }
};

Result Collect(const AvalancheGridSpaceCharge& aval) {
  Result result;
  result.ions = aval.GetAvalancheSize();
  result.evolution = aval.GetElectronEvolution();
  return result;
}

/// Set up the grid such that it covers the gas gaps of the chamber.
void SetGrid(AvalancheGridSpaceCharge& aval, const Rpc& rpc) {
  aval.Set2dGrid(rpc.Bottom(0), rpc.Top(rpc.centre.size() - 1), rpc.Steps(),
                 0.02, 20);
}

/// Reset the global generator, so that runs can be compared to each other.
void Seed() {
  static RandomEngineRoot engine(seed);
  engine.SetSeed(seed);
  Random::SetEngine(engine);
}

// ---------------------------------------------------------------------------
// Growth of the avalanche in a uniform field.
// ---------------------------------------------------------------------------

/// Check the number of ions and the time development of the electron number
/// against the analytic Townsend growth.
void TestGrowth(const double alpha, const double eta) {
  std::cout << "Growth (alpha = " << alpha << ", eta = " << eta << "):\n";
  Rpc rpc(1);
  rpc.gas.m_alpha = alpha;
  rpc.gas.m_eta = eta;
  AvalancheGridSpaceCharge aval(&rpc.sensor);
  SetGrid(aval, rpc);
  aval.EnableSpaceChargeEffect(false);
  aval.EnableDiffusion(false);
  Seed();
  aval.AddElectron(0., rpc.Cathode(0), 0., 0., nStart);
  aval.StartGridAvalanche();
  const auto result = Collect(aval);

  const double d = rpc.Length();
  // Number of ions created over the full gap.
  const double ions = ExpectedIons(nStart, alpha, eta, d);
  const double width = RelativeWidth(nStart, alpha, eta);
  std::cout << "  ions: " << result.ions << " (expected " << ions << ").\n";
  if (ions > 0.) {
    EXPECT_NEAR(double(result.ions) / ions, 1., 5. * width);
  } else {
    EXPECT_EQUAL(result.ions, 0L);
  }

  // The avalanche should end when the electrons reach the anode.
  EXPECT_TRUE(!result.evolution.empty());
  if (result.evolution.empty()) return;
  const double tEnd = result.evolution.back().first;
  std::cout << "  duration: " << tEnd << " ns (expected "
            << d / rpc.gas.m_vd << ").\n";
  EXPECT_CLOSE(tEnd, d / rpc.gas.m_vd, 0.02);

  // Sample the time development. After a time t the electrons have
  // travelled v t, so that n(t) = n0 exp((alpha - eta) v t).
  const size_t nSteps = result.evolution.size();
  for (const double f : {0.25, 0.5, 0.75}) {
    const size_t i = size_t(f * (nSteps - 1));
    const double t = result.evolution[i].first;
    const double n = double(result.evolution[i].second);
    const double expected =
        nStart * exp((alpha - eta) * rpc.gas.m_vd * t);
    std::cout << "    n(" << t << " ns) = " << n << " (expected " << expected
              << ").\n";
    // The relative width grows with the multiplication; use the width of
    // the distribution at this point.
    const double sigma = RelativeWidth(nStart, alpha, eta);
    EXPECT_NEAR(n / expected, 1., 5. * sigma + 0.05);
  }
}

/// Without multiplication and attachment the number of electrons is
/// constant and they all arrive at the anode at the same time.
void TestDrift() {
  std::cout << "Drift without multiplication:\n";
  Rpc rpc(1);
  rpc.gas.m_alpha = 0.;
  rpc.gas.m_eta = 0.;
  AvalancheGridSpaceCharge aval(&rpc.sensor);
  SetGrid(aval, rpc);
  aval.EnableSpaceChargeEffect(false);
  aval.EnableDiffusion(false);
  Seed();
  aval.AddElectron(0., rpc.Cathode(0), 0., 0., nStart);
  aval.StartGridAvalanche();
  const auto result = Collect(aval);
  EXPECT_EQUAL(result.ions, 0L);
  // The number of electrons in the gap stays the same until they arrive at
  // the anode, where they are absorbed.
  const size_t nSteps = result.evolution.size();
  EXPECT_TRUE(nSteps > 1);
  bool constant = true;
  for (size_t i = 0; i + 1 < nSteps; ++i) {
    if (result.evolution[i].second != nStart) constant = false;
  }
  std::cout << "  " << nSteps << " steps, electron number "
            << (constant ? "constant" : "varying") << " up to the last step ("
            << result.evolution.back().second << " left).\n";
  EXPECT_TRUE(constant);
  EXPECT_EQUAL(result.evolution.back().second, 0L);
  EXPECT_CLOSE(result.evolution.back().first, rpc.Length() / rpc.gas.m_vd,
               0.02);
}

/// The class can also be used with components other than a parallel plate.
void TestWithoutParallelPlate() {
  std::cout << "Uniform field without a parallel-plate component:\n";
  UniformGas gas;
  ComponentConstant cmp;
  cmp.SetMedium(&gas);
  cmp.SetArea(-1., -0.5 * dGas, -1., 1., 0.5 * dGas, 1.);
  cmp.SetElectricField(0., -30.e3, 0.);
  Sensor sensor;
  sensor.AddComponent(&cmp);

  AvalancheGridSpaceCharge aval(&sensor);
  const double zmin = -0.5 * dGas + 1.e-8;
  const double zmax = 0.5 * dGas - 1.e-8;
  aval.Set2dGrid(zmin, zmax, nz, 0.02, 20);
  aval.EnableSpaceChargeEffect(false);
  aval.EnableDiffusion(false);
  Seed();
  aval.AddElectron(0., zmin, 0., 0., nStart);
  aval.StartGridAvalanche();
  const auto result = Collect(aval);
  const double ions =
      ExpectedIons(nStart, gas.m_alpha, gas.m_eta, zmax - zmin);
  std::cout << "  ions: " << result.ions << " (expected " << ions << ").\n";
  EXPECT_NEAR(double(result.ions) / ions, 1.,
              5. * RelativeWidth(nStart, gas.m_alpha, gas.m_eta));
}

// ---------------------------------------------------------------------------
// Chambers with more than one gas gap.
// ---------------------------------------------------------------------------

/// In a multi-gap chamber the grid also covers the resistive plates between
/// the gaps, where there is no gas.
void TestMultiGap() {
  std::cout << "Multi-gap chamber:\n";
  constexpr unsigned int nGaps = 2;
  Rpc rpc(nGaps);
  // Start the avalanches a few grid points inside the gap; the node closest
  // to the edge of a gap may fall just outside it.
  const double offset = (rpc.up ? 2. : -2.) * rpc.Dz();

  // Run with electrons in the gaps listed in "gaps".
  auto run = [&](const std::vector<unsigned int>& gaps) {
    AvalancheGridSpaceCharge aval(&rpc.sensor);
    SetGrid(aval, rpc);
    aval.EnableSpaceChargeEffect(false);
    aval.EnableDiffusion(false);
    Seed();
    for (const unsigned int i : gaps) {
      aval.AddElectron(0., rpc.Cathode(i) + offset, 0., 0., nStart);
    }
    aval.StartGridAvalanche();
    return aval.GetAvalancheSize();
  };

  // The gaps are identical, so an avalanche in either of them should give
  // the same number of ions, and two avalanches twice as many. The absolute
  // scale is checked in the single-gap tests.
  const long ions0 = run({0});
  const long ions1 = run({1});
  const long ionsBoth = run({0, 1});
  std::cout << "  ions: " << ions0 << " (first gap), " << ions1
            << " (second gap), " << ionsBoth << " (both).\n";
  EXPECT_TRUE(ions0 > 0);
  EXPECT_TRUE(ions1 > 0);
  const double width = RelativeWidth(nStart, rpc.gas.m_alpha, rpc.gas.m_eta);
  EXPECT_NEAR(double(ions1) / double(ions0), 1., 5. * sqrt(2.) * width);
  EXPECT_NEAR(double(ionsBoth) / double(ions0 + ions1), 1., 5. * width);
}

// ---------------------------------------------------------------------------
// Space charge.
// ---------------------------------------------------------------------------

/// The field of the avalanche itself screens the applied field, so that the
/// avalanche grows more slowly than it would without space charge.
void TestSpaceCharge() {
  std::cout << "Space charge:\n";
  constexpr long n0 = 5000;
  std::vector<long> ions;
  for (const bool spaceCharge : {false, true}) {
    Rpc rpc(1);
    // Let the Townsend coefficient follow the field; otherwise the
    // space-charge field cannot affect the multiplication.
    rpc.gas.m_e0 = rpc.ebkg;
    AvalancheGridSpaceCharge aval(&rpc.sensor);
    SetGrid(aval, rpc);
    aval.EnableSpaceChargeEffect(spaceCharge);
    aval.EnableDiffusion(false);
    Seed();
    aval.AddElectron(0., rpc.Cathode(0), 0., 0., n0);
    aval.StartGridAvalanche();
    ions.push_back(aval.GetAvalancheSize());
    std::cout << "  space charge " << (spaceCharge ? "on" : "off")
              << ": ions = " << ions.back() << ".\n";
  }
  EXPECT_TRUE(ions[0] > 0 && ions[1] > 0);
  // The avalanche screens the applied field, so it grows more slowly.
  EXPECT_TRUE(ions[1] < ions[0]);
}

/// The streamer criterion may already be met in the first step, before any
/// entry has been added to the history of the avalanche size.
void TestStreamerCriterionInFirstStep() {
  std::cout << "Streamer criterion in the first step:\n";
  Rpc rpc(1);
  AvalancheGridSpaceCharge aval(&rpc.sensor);
  SetGrid(aval, rpc);
  aval.EnableSpaceChargeEffect(true);
  aval.SetStopAtK(true);
  Seed();
  // Place a large charge in two neighbouring nodes. A ring does not
  // contribute to the field at its own position, so the charge has to be
  // spread over more than one node.
  constexpr long n = 100000;
  const double dz = rpc.Length() / nz;
  aval.AddElectron(0., rpc.Cathode(0), 0., 0., n);
  aval.AddElectron(0., rpc.Cathode(0) + (rpc.up ? dz : -dz), 0., 0., n);
  aval.StartGridAvalanche();
  const long nK = aval.ReachedKPercent();
  std::cout << "  electrons when the threshold was reached: " << nK
            << " (placed " << 2 * n << ").\n";
  EXPECT_TRUE(nK > 0);
  EXPECT_NEAR(double(nK), double(2 * n), 0.01 * 2 * n);
}

// ---------------------------------------------------------------------------
// Reusing an instance.
// ---------------------------------------------------------------------------

/// Repeating the same avalanche must give the same result, whether the
/// instance is new, has been reset, or is simply used again.
void TestReuse() {
  std::cout << "Reusing an instance:\n";
  Rpc rpc(1);
  auto run = [&rpc](AvalancheGridSpaceCharge& aval) {
    Seed();
    aval.AddElectron(0., rpc.Cathode(0), 0., 0., nStart);
    aval.StartGridAvalanche();
    return Collect(aval);
  };

  AvalancheGridSpaceCharge aval(&rpc.sensor);
  SetGrid(aval, rpc);
  aval.EnableSpaceChargeEffect(false);
  aval.EnableDiffusion(false);
  const Result reference = run(aval);
  EXPECT_TRUE(reference.ions > 0);

  std::cout << "  after Reset.\n";
  aval.Reset();
  EXPECT_TRUE(run(aval) == reference);

  std::cout << "  without Reset.\n";
  EXPECT_TRUE(run(aval) == reference);

  std::cout << "  after redefining the grid.\n";
  AvalancheGridSpaceCharge aval2(&rpc.sensor);
  aval2.Set2dGrid(rpc.Bottom(0), rpc.Top(0), nz / 2, 0.01, 10);
  SetGrid(aval2, rpc);
  aval2.EnableSpaceChargeEffect(false);
  aval2.EnableDiffusion(false);
  EXPECT_TRUE(run(aval2) == reference);
}

}  // namespace

int main() {
  // Multiplication with and without attachment, attachment only.
  TestGrowth(300., 100.);
  TestGrowth(300., 0.);
  TestGrowth(0., 100.);
  TestDrift();
  TestWithoutParallelPlate();

  TestMultiGap();

  TestSpaceCharge();
  TestStreamerCriterionInFirstStep();

  TestReuse();

  return TEST_SUMMARY("AvalancheGridSpaceCharge.test");
}
