// Drift lines computed by Runge-Kutta-Fehlberg integration (DriftLineRKF).
//
// The cell is a parallel-plate gap (two y-planes of a ComponentAnalyticField)
// filled with a gas whose transport parameters do not depend on the field, so
// that everything the class computes along the drift line has a closed form.
// With a drift length L, a Townsend coefficient alpha and an attachment
// coefficient eta:
//
//   drift time             t     = L / v
//   path length                  = L
//   arrival time spread    sigma = D_L sqrt(L) / v
//   multiplication         gain  = exp(alpha L)
//   attachment             loss  = exp(-eta L)
//
// The weighting potential of the anode is y / gap, so the charge induced by
// a single electron released at y0 is e (1 - y0 / gap). When the electron
// multiplies, the swarm grows as exp((alpha - eta) s) along the way and the
// induced charge becomes e [exp((alpha - eta) L) - 1] / ((alpha - eta) gap).
//
// Nothing here is a value recorded from a previous run.

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/DriftLineRKF.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

namespace {

// Gap [cm], drift velocity [cm/ns] and diffusion coefficient [sqrt(cm)].
constexpr double gap = 0.1;
constexpr double v = 1.e-3;
constexpr double dl = 2.e-2;
// Multiplication and attachment over the full gap.
constexpr double gainFull = 100.;
constexpr double lossFull = 0.5;
// Stand-in for "no multiplication" / "no attachment": the tables hold the
// logarithms of the coefficients, so zero itself cannot be tabulated.
constexpr double negligible = 1.e-20;

/// Gas with field-independent transport parameters.
void SetupGas(MediumMagboltz& gas, const double gainOverGap,
              const double lossOverGap) {
  gas.SetComposition("ar", 100.);
  constexpr std::size_t nE = 10;
  gas.SetFieldGrid(100., 100.e3, nE, true);
  const double alpha = std::log(gainOverGap) / gap;
  const double eta = -std::log(lossOverGap) / gap;
  for (std::size_t i = 0; i < nE; ++i) {
    gas.SetElectronVelocityE(i, 0, 0, v);
    // The tables store the logarithms of alpha and eta.
    gas.SetElectronTownsend(i, 0, 0, std::log(std::max(alpha, negligible)));
    gas.SetElectronAttachment(i, 0, 0, std::log(std::max(eta, negligible)));
    gas.SetElectronLongitudinalDiffusion(i, 0, 0, dl);
    gas.SetElectronTransverseDiffusion(i, 0, 0, dl);
  }
}

/// Parallel-plate cell; the plane the electrons drift towards is read out.
void SetupCell(ComponentAnalyticField& cmp, MediumMagboltz& gas) {
  cmp.SetMedium(&gas);
  // Electrons drift from the plane at y = 0 towards the one at y = gap.
  cmp.AddPlaneY(0., 0., "cathode");
  cmp.AddPlaneY(gap, 1000., "anode");
}

/// Quantities that follow from the drift line itself.
void TestDriftLine() {
  std::cout << "Drift line:\n";
  MediumMagboltz gas;
  SetupGas(gas, gainFull, lossFull);
  ComponentAnalyticField cmp;
  SetupCell(cmp, gas);
  Sensor sensor(&cmp);
  DriftLineRKF drift(&sensor);
  drift.EnableSignalCalculation(false);

  for (const double y0 : {0.1 * gap, 0.5 * gap}) {
    const double len = gap - y0;
    EXPECT_TRUE(drift.DriftElectron(0., y0, 0., 0.));
    const double t = drift.GetDriftTime();
    const double path = drift.GetPathLength();
    const double sigma = drift.GetArrivalTimeSpread();
    const double gain = drift.GetGain();
    const double loss = drift.GetLoss();
    std::cout << "  from y = " << y0 << " cm: t = " << t << " ns, path = "
              << path << " cm, sigma = " << sigma << " ns, gain = " << gain
              << ", loss = " << loss << ".\n";
    EXPECT_CLOSE(t, len / v, 1.e-4);
    EXPECT_CLOSE(path, len, 1.e-4);
    EXPECT_CLOSE(sigma, dl * sqrt(len) / v, 1.e-3);
    EXPECT_CLOSE(gain, pow(gainFull, len / gap), 1.e-3);
    EXPECT_CLOSE(loss, pow(lossFull, len / gap), 1.e-3);
    // The electron must end up on the anode.
    double x1 = 0., y1 = 0., z1 = 0., t1 = 0.;
    int status = 0;
    drift.GetEndPoint(x1, y1, z1, t1, status);
    EXPECT_NEAR(y1, gap, 1.e-6);
    EXPECT_EQUAL(status, StatusLeftDriftArea);
  }
}

/// Charge induced on the anode, with and without multiplication.
void TestInducedCharge() {
  std::cout << "Induced charge:\n";
  for (const bool multiply : {false, true}) {
    MediumMagboltz gas;
    SetupGas(gas, multiply ? gainFull : 1., multiply ? lossFull : 1.);
    ComponentAnalyticField cmp;
    SetupCell(cmp, gas);
    Sensor sensor(&cmp);
    sensor.AddElectrode(&cmp, "anode");
    // Crossing the gap takes gap / v = 100 ns; leave the window some margin.
    sensor.SetTimeWindow(0., 1., 200);
    DriftLineRKF drift(&sensor);
    drift.EnableSignalCalculation(true);
    drift.UseWeightingPotential(true);
    // Keep the avalanche deterministic.
    drift.EnableAvalanche(multiply);

    // Growth constant of the swarm, alpha - eta.
    const double k = multiply ? (log(gainFull) + log(lossFull)) / gap : 0.;
    for (const double y0 : {0.1 * gap, 0.5 * gap}) {
      const double len = gap - y0;
      // Integral of the weighting potential over the (growing) swarm.
      const double n = multiply ? std::expm1(k * len) / (k * gap) : len / gap;
      const double expected = -ElementaryCharge * n;
      // A swarm that grows exponentially is only sampled to the accuracy of
      // the step size, so the result has to converge as the step is refined.
      // Without multiplication the step size does not matter.
      for (const double maxStep : {0., 1.e-4}) {
        if (maxStep > 0.) {
          drift.SetMaximumStepSize(maxStep);
        } else {
          drift.UnsetMaximumStepSize();
        }
        sensor.ClearSignal();
        EXPECT_TRUE(drift.DriftElectron(0., y0, 0., 0.));
        sensor.IntegrateSignal("anode");
        const double q = sensor.GetTotalInducedCharge("anode");
        std::cout << "  " << (multiply ? "with" : "without")
                  << " multiplication, from y = " << y0 << " cm, "
                  << (maxStep > 0. ? "refined" : "default") << " step: q = "
                  << q << " fC (expected " << expected << ").\n";
        EXPECT_CLOSE(q, expected, maxStep > 0. ? 1.e-3 : 1.e-2);
      }
    }
  }
}

/// Size of the avalanche, with and without gain fluctuations. Without
/// attachment the deterministic swarm reaching the anode is exp(alpha L)
/// electrons, having produced one ion less on the way.
void TestAvalanche() {
  std::cout << "Avalanche size:\n";
  MediumMagboltz gas;
  SetupGas(gas, gainFull, 1.);
  ComponentAnalyticField cmp;
  SetupCell(cmp, gas);
  Sensor sensor(&cmp);
  DriftLineRKF drift(&sensor);
  drift.EnableSignalCalculation(false);
  drift.EnableAvalanche(true);

  // Without fluctuations.
  EXPECT_TRUE(drift.DriftElectron(0., 1.e-6, 0., 0.));
  double ne = 0., ni = 0.;
  drift.GetAvalancheSize(ne, ni);
  std::cout << "  no fluctuations: " << ne << " electrons, " << ni
            << " ions (expected " << gainFull << " and " << gainFull - 1.
            << ").\n";
  EXPECT_CLOSE(ne, gainFull, 1.e-3);
  EXPECT_CLOSE(ni, gainFull - 1., 1.e-3);

  // With Polya-distributed fluctuations the number of ions is sampled with
  // mean m and relative variance 1 / (1 + theta).
  Random::SetSeed(4711);
  constexpr unsigned int nEvents = 2000;
  for (const double theta : {0., 1.}) {
    drift.SetGainFluctuationsPolya(theta, gainFull, true);
    double sum = 0., sum2 = 0.;
    for (unsigned int i = 0; i < nEvents; ++i) {
      drift.DriftElectron(0., 1.e-6, 0., 0.);
      drift.GetAvalancheSize(ne, ni);
      sum += ni;
      sum2 += ni * ni;
    }
    const double mean = sum / nEvents;
    const double var = sum2 / nEvents - mean * mean;
    const double relvar = var / (mean * mean);
    std::cout << "  theta = " << theta << ": mean = " << mean << " (expected "
              << gainFull << "), relative variance = " << relvar
              << " (expected " << 1. / (1. + theta) << ").\n";
    // The sampled gain is truncated at one electron and the rescaling of the
    // avalanche profile carries an offset of one ion, so allow a few percent.
    EXPECT_CLOSE(mean, gainFull, 0.05);
    EXPECT_CLOSE(relvar, 1. / (1. + theta), 0.15);
  }
}

/// A gain the exponential cannot hold is not a result: the avalanche is
/// truncated at exp(30), so the number the user gets back is not the gain of
/// this drift line, and the call says so.
void TestAvalancheOverflow() {
  std::cout << "Avalanche overflow:\n";
  MediumMagboltz gas;
  // alpha * gap = 40, i.e. above the exp(30) ceiling of the integration.
  SetupGas(gas, std::exp(40.), 1.);
  ComponentAnalyticField cmp;
  SetupCell(cmp, gas);
  Sensor sensor(&cmp);
  DriftLineRKF drift(&sensor);
  drift.EnableSignalCalculation(false);
  drift.EnableAvalanche(true);
  const bool ok = drift.DriftElectron(0., 1.e-6, 0., 0.);
  double ne = 0., ni = 0.;
  drift.GetAvalancheSize(ne, ni);
  std::cout << "  returned " << (ok ? "true" : "false") << ", " << ne
            << " electrons (the ceiling is " << std::exp(30.) << ").\n";
  EXPECT_FALSE(ok);
  // The drift line itself is fine - it is the avalanche along it that is
  // not.
  double xe = 0., ye = 0., ze = 0., te = 0.;
  int status = 0;
  drift.GetEndPoint(xe, ye, ze, te, status);
  EXPECT_FALSE(TransportFailed(status));
  EXPECT_CLOSE(ne, std::exp(30.), 1.e-6);

  // The same cell with a gain that fits: no complaint.
  MediumMagboltz gas2;
  SetupGas(gas2, gainFull, 1.);
  ComponentAnalyticField cmp2;
  SetupCell(cmp2, gas2);
  Sensor sensor2(&cmp2);
  DriftLineRKF drift2(&sensor2);
  drift2.EnableSignalCalculation(false);
  drift2.EnableAvalanche(true);
  EXPECT_TRUE(drift2.DriftElectron(0., 1.e-6, 0., 0.));
}

}  // namespace

int main() {
  TestDriftLine();
  TestInducedCharge();
  TestAvalanche();
  TestAvalancheOverflow();
  return TEST_SUMMARY("DriftLineRKF.test");
}
