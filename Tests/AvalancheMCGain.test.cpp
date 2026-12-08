#include <cmath>
#include <cstdio>
#include <iostream>
#include <utility>

#include "Assert.hh"
#include "Garfield/AvalancheMC.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/ComponentUser.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumSilicon.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "UniformGas.hh"

using namespace Garfield;

namespace {

/// Silicon sensor with a flat-field multiplication layer buried between two
/// regions of low field, as in an LGAD: electrons drift towards +y, are
/// multiplied in the layer and leave through the top; the holes drift back
/// to the bottom. Thin, so that a run of many avalanches is quick.
struct GainLayer {
  explicit GainLayer(const double thickness) : d(thickness) {
    si.SetTemperature(293.);
    si.SetImpactIonisationModelVanOverstraetenDeMan();
    cmp.SetMedium(&si);
    cmp.SetArea(-0.01, 0., -0.01, 0.01, height, 0.01);
    const double y0 = yTop - d;
    cmp.SetElectricField([y0](const double, const double y, const double,
                              double& ex, double& ey, double& ez) {
      ex = ez = 0.;
      ey = (y >= y0 && y < yTop) ? -eHigh : -eLow;
    });
    sensor.AddComponent(&cmp);
  }
  /// Townsend coefficients of electrons and holes at the field of the layer.
  std::pair<double, double> Coefficients() {
    double alpha = 0., beta = 0.;
    si.ElectronTownsend(0., -eHigh, 0., 0., 0., 0., alpha);
    si.HoleTownsend(0., -eHigh, 0., 0., 0., 0., beta);
    return {alpha, beta};
  }
  static constexpr double height = 6.e-4;
  static constexpr double yTop = 4.e-4;
  static constexpr double eHigh = 332.075e3;
  static constexpr double eLow = 58.e3;
  double d;
  MediumSilicon si;
  ComponentUser cmp;
  Sensor sensor;
};

/// Mean size and excess noise factor F = <n^2> / <n>^2 of nEvents
/// avalanches started by an electron at the bottom of the sensor. The
/// holes are transported only if asked for (they are needed for feedback).
std::pair<double, double> GainAndNoise(AvalancheMC& aval,
                                       const std::size_t nEvents,
                                       const bool holes) {
  double sum = 0., sum2 = 0.;
  for (std::size_t i = 0; i < nEvents; ++i) {
    aval.AvalancheElectron(0., 1.e-4, 0., 0., holes);
    const double n = aval.GetAvalancheSize().first;
    sum += n;
    sum2 += n * n;
  }
  const double mean = sum / nEvents;
  return {mean, sum2 / nEvents / (mean * mean)};
}

/// The step size is not a physics parameter: the mean gain and the excess
/// noise factor of a multiplication layer must be the analytic ones
/// (Yule-Furry for electron-only multiplication, McIntyre with hole
/// feedback) at a step several times the layer thickness as well as at a
/// step well below it. Pinned by the stepping audit of September 2026; a
/// change of the stepper, of the diffusion treatment or of the way a step
/// is credited with ionisation shows up here.
void TestPinnedGain() {
  std::cout << "Pinned gain:\n";
  // Electron-only multiplication over a 1 um layer.
  {
    GainLayer layer(1.e-4);
    const double alpha = layer.Coefficients().first;
    const double gRef = std::exp(alpha * layer.d);
    const double fRef = 2. - 1. / gRef;
    std::printf("  Yule-Furry: alpha d = %.3f, G = %.3f, F = %.3f\n",
                alpha * layer.d, gRef, fRef);
    AvalancheMC aval(&layer.sensor);
    aval.EnableSignalCalculation(false);
    aval.DisableHoleAmplification();
    constexpr std::size_t nEvents = 20000;
    for (const double step : {2.e-4, 0.25e-4}) {
      Random::SetSeed(12345);
      aval.SetDistanceSteps(step);
      const auto [g, f] = GainAndNoise(aval, nEvents, false);
      // Relative error of the mean is sqrt((F - 1) / n) = 0.6%.
      std::printf("  step %.2f um: G = %.3f (%+.1f%%), F = %.3f (%+.1f%%)\n",
                  1.e4 * step, g, 100. * (g / gRef - 1.), f,
                  100. * (f / fRef - 1.));
      EXPECT_CLOSE(g, gRef, 0.02);
      EXPECT_CLOSE(f, fRef, 0.03);
    }
  }
  // Electrons and holes over a 0.5 um layer.
  {
    GainLayer layer(0.5e-4);
    const auto [alpha, beta] = layer.Coefficients();
    const double k = beta / alpha;
    const double gRef =
        (1. - k) / (std::exp(-(1. - k) * alpha * layer.d) - k);
    const double fRef = k * gRef + (2. - 1. / gRef) * (1. - k);
    std::printf("  McIntyre: alpha d = %.3f, k = %.3f, G = %.3f, F = %.3f\n",
                alpha * layer.d, k, gRef, fRef);
    AvalancheMC aval(&layer.sensor);
    aval.EnableSignalCalculation(false);
    aval.SetDistanceSteps(1.e-4);
    Random::SetSeed(12345);
    const auto [g, f] = GainAndNoise(aval, 20000, true);
    std::printf("  step 1.00 um: G = %.3f (%+.1f%%), F = %.3f (%+.1f%%)\n", g,
                100. * (g / gRef - 1.), f, 100. * (f / fRef - 1.));
    EXPECT_CLOSE(g, gRef, 0.03);
    EXPECT_CLOSE(f, fRef, 0.03);
  }
}

/// In a gas with strong diffusion the Townsend coefficient of the table
/// (the steady-state one, in Magboltz's convention) already contains the
/// effect of diffusion on the avalanche growth, so the mean gain over a
/// gap must be exp(alpha d) and the excess noise factor 2 - 1/G, with no
/// inflation by the random walk of the individual carriers -- even when
/// the diffusion kick per step is comparable to the step. The credited
/// ionisation of every line is the integral along its net drift
/// displacement: for a line crossing the gap, exactly alpha d.
void TestGasGain() {
  std::cout << "Gas gain with strong diffusion:\n";
  constexpr double d = 100.e-4;   // Multiplication length [cm].
  constexpr double z0 = 20.e-4;   // Seed height above the cathode [cm].
  Testing::UniformGas gas;
  gas.m_alpha = 300.;
  gas.m_eta = 0.;
  gas.m_dl = gas.m_dt = 0.02;     // 0.45 um kick per 5 um step.
  gas.m_vd = 0.005;
  ComponentConstant cmp;
  cmp.SetMedium(&gas);
  cmp.SetArea(-1., -1., 0., 1., 1., d + z0);
  cmp.SetElectricField(0., 0., -1000.);
  Sensor sensor(&cmp);
  sensor.SetArea(-1., -1., 0., 1., 1., d + z0);
  AvalancheMC aval(&sensor);
  aval.EnableSignalCalculation(false);
  aval.EnableDriftLines(true);
  aval.SetDistanceSteps(5.e-4);
  const double gRef = std::exp(gas.m_alpha * d);
  const double fRef = 2. - 1. / gRef;
  std::printf("  alpha d = %.2f, G = %.3f, F = %.3f\n", gas.m_alpha * d, gRef,
              fRef);
  Random::SetSeed(12345);
  constexpr std::size_t nEvents = 10000;
  double sum = 0., sum2 = 0.;
  double maxDev = 0.;
  for (std::size_t i = 0; i < nEvents; ++i) {
    aval.AvalancheElectron(0., 0., z0, 0., false);
    const double n = aval.GetAvalancheSize().first;
    sum += n;
    sum2 += n * n;
    // Credited integral of the seed electron's line vs its displacement.
    const auto& e = aval.GetElectrons().front();
    double a = 0.;
    for (const auto& pt : e.path) a += pt.alpha;
    const double zEnd = e.path.back().z;
    maxDev = std::max(maxDev, std::abs(a - gas.m_alpha * (zEnd - z0)));
  }
  const double g = sum / nEvents;
  const double f = sum2 / nEvents / (g * g);
  std::printf("  G = %.3f (%+.1f%%), F = %.3f (%+.1f%%), max |int alpha - "
              "alpha dz| = %.2e\n", g, 100. * (g / gRef - 1.), f,
              100. * (f / fRef - 1.), maxDev);
  // Relative error of the mean is sqrt((F - 1) / n) = 1%.
  EXPECT_CLOSE(g, gRef, 0.03);
  EXPECT_CLOSE(f, fRef, 0.04);
  EXPECT_LE(maxDev, 1.e-6);
}

}  // namespace

int main() {
  RandomEngineRoot engine(1234567);
  Random::SetEngine(engine);
  TestPinnedGain();
  TestGasGain();
  return TEST_SUMMARY("AvalancheMCGain.test");
}
