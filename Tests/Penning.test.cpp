// Penning transfer.
//
// An excitation of one component of a mixture can ionise another one if its
// energy exceeds that component's ionisation potential. Garfield handles
// this in two places: the tabulated Townsend coefficient of a gas table is
// scaled up by the rate of such transfers, and the microscopic tracking
// converts individual excitations into ionisations. Both are checked here.
//
// The table part has exact ground truth. AdjustTownsendCoefficient replaces
// alpha by
//   alpha = alpha_0 (r_exc + r_ion) / r_ion,
// where r_ion is the sum of the ionisation rates and r_exc the sum of the
// excitation rates weighted with the transfer probabilities, and both sets
// of rates are published by the class. The test recomputes that sum itself.
//
// The reference gas table is Examples/GasFile/ar_93_co2_7.gas, which comes
// with excitation and ionisation rates; CMake points GARFIELD_GASFILE_DIR
// at the directory.

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "MagboltzGas.hh"

using namespace Garfield;

namespace {

const std::string gasFile = "ar_93_co2_7.gas";

/// Sum of the tabulated ionisation rates at a field point.
double IonisationRate(MediumMagboltz& gas, const std::size_t ie) {
  double sum = 0.;
  for (std::size_t k = 0; k < gas.GetNumberOfIonisationLevels(); ++k) {
    double f = 0.;
    if (!EXPECT_TRUE(gas.GetElectronIonisationRate(k, ie, 0, 0, f))) return 0.;
    sum += f;
  }
  return sum;
}

/// Sum of the tabulated excitation rates of the levels that can transfer,
/// i.e. those above the lowest ionisation potential in the table. If a gas
/// name is given, only the levels of that component are counted.
double ExcitationRate(MediumMagboltz& gas, const std::size_t ie,
                      const std::string& component = "") {
  double eIonMin = -1.;
  for (std::size_t k = 0; k < gas.GetNumberOfIonisationLevels(); ++k) {
    std::string label;
    double e = 0.;
    gas.GetIonisationLevel(k, label, e);
    if (eIonMin < 0. || e < eIonMin) eIonMin = e;
  }
  double sum = 0.;
  for (std::size_t k = 0; k < gas.GetNumberOfExcitationLevels(); ++k) {
    std::string label;
    double e = 0.;
    gas.GetExcitationLevel(k, label, e);
    if (e < eIonMin) continue;
    if (!component.empty() && label.find(component) != 0) continue;
    double f = 0.;
    if (!EXPECT_TRUE(gas.GetElectronExcitationRate(k, ie, 0, 0, f))) return 0.;
    sum += f;
  }
  return sum;
}

/// Townsend coefficient at a grid point of the field axis.
double Townsend(MediumMagboltz& gas, const double efield) {
  double alpha = 0.;
  if (!EXPECT_TRUE(gas.ElectronTownsend(0., 0., -efield, 0., 0., 0., alpha))) {
    return 0.;
  }
  return alpha;
}

/// Setting, reading back and clearing the transfer parameters.
void TestParameters(MediumMagboltz& gas) {
  constexpr double r = 0.4;
  constexpr double lambda = 0.01;
  EXPECT_TRUE(gas.EnablePenningTransfer(r, lambda, "Ar"));
  double rOut = 0., lambdaOut = 0.;
  if (EXPECT_TRUE(gas.GetPenningTransfer("Ar", rOut, lambdaOut))) {
    EXPECT_NEAR(rOut, r, 1.e-12);
    EXPECT_NEAR(lambdaOut, lambda, 1.e-12);
  }
  // The other component is unaffected.
  if (EXPECT_TRUE(gas.GetPenningTransfer("CO2", rOut, lambdaOut))) {
    EXPECT_NEAR(rOut, 0., 1.e-12);
  }
  // Switching it off for one component leaves the others alone.
  EXPECT_TRUE(gas.EnablePenningTransfer(0.3, 0., "CO2"));
  EXPECT_TRUE(gas.DisablePenningTransfer("Ar"));
  if (EXPECT_TRUE(gas.GetPenningTransfer("Ar", rOut, lambdaOut))) {
    EXPECT_NEAR(rOut, 0., 1.e-12);
  }
  if (EXPECT_TRUE(gas.GetPenningTransfer("CO2", rOut, lambdaOut))) {
    EXPECT_NEAR(rOut, 0.3, 1.e-12);
  }
  gas.DisablePenningTransfer();
  if (EXPECT_TRUE(gas.GetPenningTransfer("CO2", rOut, lambdaOut))) {
    EXPECT_NEAR(rOut, 0., 1.e-12);
  }

  // Refused: a negative probability, a gas that does not exist and one that
  // is not in the mixture.
  EXPECT_FALSE(gas.EnablePenningTransfer(-0.1, 0.));
  EXPECT_FALSE(gas.EnablePenningTransfer(0.5, 0., "unobtainium"));
  EXPECT_FALSE(gas.EnablePenningTransfer(0.5, 0., "He"));
  EXPECT_FALSE(gas.GetPenningTransfer("He", rOut, lambdaOut));
}

/// The Townsend coefficient must be scaled by (r_exc + r_ion) / r_ion.
void TestTownsendAdjustment(MediumMagboltz& gas) {
  std::vector<double> efields, bfields, angles;
  gas.GetFieldGrid(efields, bfields, angles);
  if (!EXPECT_GT(efields.size(), std::size_t(0))) return;

  // Field points where there is multiplication in the first place.
  std::vector<std::size_t> points;
  for (std::size_t ie = 0; ie < efields.size(); ++ie) {
    if (Townsend(gas, efields[ie]) > 1.) points.push_back(ie);
  }
  std::cout << points.size() << " field points with alpha > 1 /cm.\n";
  if (!EXPECT_GT(points.size(), std::size_t(2))) return;

  // Unadjusted values.
  gas.DisablePenningTransfer();
  std::vector<double> alpha0;
  for (const auto ie : points) alpha0.push_back(Townsend(gas, efields[ie]));

  for (const double r : {0.2, 0.5, 1.}) {
    EXPECT_TRUE(gas.EnablePenningTransfer(r, 0.));
    double maxdev = 0.;
    double maxRatio = 1.;
    for (std::size_t i = 0; i < points.size(); ++i) {
      const std::size_t ie = points[i];
      const double rion = IonisationRate(gas, ie);
      if (!EXPECT_GT(rion, 0.)) continue;
      const double rexc = ExcitationRate(gas, ie);
      const double expected = alpha0[i] * (1. + r * rexc / rion);
      const double alpha = Townsend(gas, efields[ie]);
      maxdev = std::max(maxdev, std::abs(alpha - expected) / expected);
      maxRatio = std::max(maxRatio, alpha / alpha0[i]);
    }
    std::cout << "  r = " << r << ": largest deviation from the expected "
              << "Townsend coefficient " << maxdev << ", largest increase "
              << maxRatio << ".\n";
    // The tables hold the logarithm of alpha, so the comparison is limited
    // by the round trip through log and exp.
    EXPECT_LE(maxdev, 1.e-9);
    // The transfer must make a difference at some field.
    EXPECT_GT(maxRatio, 1.01);
  }

  // Switching the transfer off restores the original coefficients.
  gas.DisablePenningTransfer();
  EXPECT_TRUE(gas.EnablePenningTransfer(0., 0.));
  for (std::size_t i = 0; i < points.size(); ++i) {
    EXPECT_NEAR(Townsend(gas, efields[points[i]]), alpha0[i],
                1.e-9 * alpha0[i]);
  }
}

/// Only the levels of the component the transfer was enabled for count.
void TestPerComponent(MediumMagboltz& gas) {
  std::vector<double> efields, bfields, angles;
  gas.GetFieldGrid(efields, bfields, angles);
  std::size_t ie = efields.size() - 1;
  gas.DisablePenningTransfer();
  const double alpha0 = Townsend(gas, efields[ie]);
  const double rion = IonisationRate(gas, ie);
  if (!EXPECT_GT(rion, 0.)) return;

  constexpr double r = 0.6;
  // In this mixture the levels that can transfer are the argon ones: the
  // lowest ionisation potential in the table is that of CO2, and the CO2
  // excitations are below it.
  const double rArgon = ExcitationRate(gas, ie, "Ar");
  const double rCO2 = ExcitationRate(gas, ie, "CO2");
  std::cout << "Eligible excitation rates: Ar " << rArgon << ", CO2 " << rCO2
            << ".\n";
  EXPECT_GT(rArgon, 0.);
  EXPECT_NEAR(rCO2, 0., 1.e-12);

  EXPECT_TRUE(gas.EnablePenningTransfer(r, 0., "Ar"));
  EXPECT_NEAR(Townsend(gas, efields[ie]), alpha0 * (1. + r * rArgon / rion),
              1.e-9 * alpha0);

  // Enabling it for the component without eligible levels changes nothing.
  gas.DisablePenningTransfer();
  EXPECT_TRUE(gas.EnablePenningTransfer(r, 0., "CO2"));
  EXPECT_NEAR(Townsend(gas, efields[ie]), alpha0, 1.e-9 * alpha0);
}

/// Ionisation rate and number of transfers from microscopic tracking.
struct Rates {
  double alpha = 0.;      ///< Ionising collisions per unit path [1/cm].
  double direct = 0.;     ///< Of which not due to a Penning transfer.
  std::size_t nPenning = 0;
  int nIonisation = 0;
};

/// Track a few electrons in a uniform field and count what happens.
Rates Track(MediumMagboltz& gas, Sensor& sensor) {
  Rates result;
  // The same stream for every setting, so that the numbers can be compared.
  RandomEngineRoot engine(1234567);
  Random::SetEngine(engine);
  gas.ResetCollisionCounters();
  AvalancheMicroscopic aval(&sensor);
  aval.SetTimeWindow(0., 25.);
  aval.SetUserHandleIonisation(
      [&result](double, double, double, double, int, int, Medium*) {
        ++result.nIonisation;
      });
  double path = 0.;
  constexpr int nEvents = 8;
  for (int i = 0; i < nEvents; ++i) {
    aval.DriftElectron(0., 0., 0., 0., 0.1);
    for (const auto& electron : aval.GetElectrons()) {
      path += electron.path.back().z - electron.path.front().z;
    }
  }
  if (!EXPECT_GT(path, 0.)) return result;
  result.nPenning = gas.GetNumberOfPenningTransfers();
  result.alpha = result.nIonisation / path;
  result.direct = (result.nIonisation - double(result.nPenning)) / path;
  return result;
}

/// In the microscopic simulation the transfer turns excitations into
/// ionisations, so the ionisation rate goes up while the rate of the
/// ionisations that are not transfers stays what it was.
void TestMicroscopic() {
  MediumMagboltz gas("ar", 93., "co2", 7.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  if (!EXPECT_TRUE(gas.Initialise(true))) return;
  ComponentConstant cmp;
  cmp.SetMedium(&gas);
  cmp.SetArea(-1., -1., -1., 1., 1., 1.);
  cmp.SetElectricField(0., 0., -25000.);
  Sensor sensor;
  sensor.AddComponent(&cmp);

  const auto off = Track(gas, sensor);
  std::cout << "Microscopic, no transfer: alpha = " << off.alpha
            << " /cm, " << off.nPenning << " transfers.\n";
  EXPECT_EQUAL(off.nPenning, std::size_t(0));
  if (!EXPECT_GT(off.alpha, 0.)) return;

  EXPECT_TRUE(gas.EnablePenningTransfer(1., 0.));
  const auto on = Track(gas, sensor);
  std::cout << "Microscopic, full transfer: alpha = " << on.alpha << " /cm ("
            << on.direct << " /cm without the transfers), " << on.nPenning
            << " transfers.\n";
  EXPECT_GT(on.nPenning, std::size_t(0));
  // The mixture is one where the transfer matters.
  EXPECT_GT(on.alpha, 1.5 * off.alpha);
  // The ionisations that are not transfers happen at the rate they did
  // before -- the transfer adds to the ionisation, it does not replace it.
  EXPECT_NEAR(on.direct, off.alpha, 0.3 * off.alpha);

  // Switching the transfer off again gives back exactly the original run.
  gas.DisablePenningTransfer();
  const auto back = Track(gas, sensor);
  EXPECT_EQUAL(back.nIonisation, off.nIonisation);
  EXPECT_EQUAL(back.nPenning, std::size_t(0));
}

}  // namespace

int main() {
  MediumMagboltz gas;
  if (!EXPECT_TRUE(Testing::LoadGasTable(gas, gasFile))) {
    return TEST_SUMMARY("Penning.test");
  }
  std::cout << gas.GetNumberOfExcitationLevels() << " excitation levels, "
            << gas.GetNumberOfIonisationLevels() << " ionisation levels.\n";
  if (!EXPECT_GT(gas.GetNumberOfExcitationLevels(), std::size_t(0))) {
    return TEST_SUMMARY("Penning.test");
  }

  TestParameters(gas);
  TestTownsendAdjustment(gas);
  TestPerComponent(gas);
  TestMicroscopic();
  return TEST_SUMMARY("Penning.test");
}
