// Behaviour of the MediumMagboltz interface: the composition it was given,
// the table of cross-section terms it builds from it, and the collisions it
// samples from that table.
//
// Extending the energy range rebuilds the whole table of scattering rates,
// which is expensive (and, in a multithreaded run, is done while the other
// threads are reading the tables). The range is therefore doubled rather
// than raised to just above the energy that was asked for, so that the next
// slightly hotter electron does not trigger another rebuild.

#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/Exceptions.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/OpticalData.hh"

using namespace Garfield;

namespace {

/// What the medium was told to be is what it reports, and the composition
/// is normalised.
void TestComposition() {
  std::cout << "Composition:\n";
  MediumMagboltz gas("ar", 80., "co2", 20.);
  EXPECT_EQUAL(gas.GetNumberOfComponents(), std::size_t(2));
  std::string gas1, gas2;
  double f1 = 0., f2 = 0.;
  gas.GetComponent(0, gas1, f1);
  gas.GetComponent(1, gas2, f2);
  EXPECT_EQUAL(gas1, std::string("Ar"));
  EXPECT_EQUAL(gas2, std::string("CO2"));
  EXPECT_CLOSE(f1, 0.8, 1.e-6);
  EXPECT_CLOSE(f2, 0.2, 1.e-6);
  EXPECT_CLOSE(f1 + f2, 1., 1.e-9);

  // Fractions that do not add up to one are renormalised, not rejected.
  MediumMagboltz gas2p("ne", 9., "cf4", 1.);
  gas2p.GetComponent(0, gas1, f1);
  gas2p.GetComponent(1, gas2, f2);
  EXPECT_CLOSE(f1, 0.9, 1.e-6);
  EXPECT_CLOSE(f2, 0.1, 1.e-6);

  // The number density follows the ideal gas law.
  MediumMagboltz gas3("ar");
  gas3.SetTemperature(293.15);
  gas3.SetPressure(760.);
  const double n0 = gas3.GetNumberDensity();
  EXPECT_GT(n0, 0.);
  gas3.SetPressure(1520.);
  EXPECT_CLOSE(gas3.GetNumberDensity(), 2. * n0, 1.e-6);
  gas3.SetPressure(760.);
  gas3.SetTemperature(2. * 293.15);
  EXPECT_CLOSE(gas3.GetNumberDensity(), 0.5 * n0, 1.e-6);
}

/// The table of cross-section terms: every term must be attributable to a
/// component of the gas and carry a description, and the gas must have the
/// terms the physics requires (elastic, excitation, ionisation).
void TestLevels() {
  std::cout << "Levels:\n";
  MediumMagboltz gas("ar", 90., "co2", 10.);
  if (!EXPECT_TRUE(gas.Initialise(false))) return;
  const std::size_t nLevels = gas.GetNumberOfLevels();
  std::cout << "  " << nLevels << " cross-section terms.\n";
  EXPECT_GT(nLevels, std::size_t(0));

  std::map<int, std::size_t> nByType;
  bool namesOk = true, gasIndexOk = true, thresholdOk = true;
  double eIonMin = 1.e10;
  for (std::size_t i = 0; i < nLevels; ++i) {
    int ngas = -1, type = -1;
    std::string descr;
    double e = -1.;
    if (!EXPECT_TRUE(gas.GetLevel(i, ngas, type, descr, e))) continue;
    ++nByType[type];
    if (descr.empty()) namesOk = false;
    // Each term belongs to one of the two components.
    if (ngas < 0 || ngas > 1) gasIndexOk = false;
    // Thresholds are energies, and only a superelastic collision can hand
    // energy to the electron rather than take it.
    if (e < 0. && type != ElectronCollisionTypeSuperelastic) {
      thresholdOk = false;
      std::cout << "    term " << i << " (" << descr << ", type " << type
                << "): threshold " << e << " eV.\n";
    }
    if (type == ElectronCollisionTypeSuperelastic && e >= 0.) {
      thresholdOk = false;
    }
    if (type == ElectronCollisionTypeIonisation) eIonMin = std::min(eIonMin, e);
  }
  EXPECT_TRUE(namesOk);
  EXPECT_TRUE(gasIndexOk);
  EXPECT_TRUE(thresholdOk);
  // A gas that can be ionised and excited must say so.
  EXPECT_GT(nByType[ElectronCollisionTypeElastic], std::size_t(0));
  EXPECT_GT(nByType[ElectronCollisionTypeExcitation], std::size_t(0));
  EXPECT_GT(nByType[ElectronCollisionTypeIonisation], std::size_t(0));
  // The lowest ionisation threshold is the one of CO2 (13.8 eV), not of
  // argon (15.8 eV).
  std::cout << "  lowest ionisation threshold " << eIonMin << " eV.\n";
  EXPECT_CLOSE(eIonMin, 13.8, 0.05);

  // Asking for a term that does not exist is an error, not a silent zero.
  int ngas = 0, type = 0;
  std::string descr;
  double e = 0.;
  EXPECT_THROW(gas.GetLevel(nLevels, ngas, type, descr, e), Garfield::Exception);
}

/// The total collision rate is the sum of the rates of the individual terms,
/// and it scales with the number density.
void TestCollisionRates() {
  std::cout << "Collision rates:\n";
  MediumMagboltz gas("ar", 90., "co2", 10.);
  if (!EXPECT_TRUE(gas.Initialise(false))) return;
  for (const double e : {0.5, 5., 20., 100.}) {
    const double total = gas.GetElectronCollisionRate(e, 0);
    // Ask for the number of terms *after* the total: an energy beyond the
    // current range rebuilds the table, and more terms come within reach.
    const std::size_t nLevels = gas.GetNumberOfLevels();
    double sum = 0.;
    for (std::size_t i = 0; i < nLevels; ++i) {
      const double rate = gas.GetElectronCollisionRate(e, i, 0);
      EXPECT_GE(rate, 0.);
      sum += rate;
    }
    std::cout << "  " << e << " eV: total " << total << " /ns, sum of terms "
              << sum << " /ns.\n";
    EXPECT_GT(total, 0.);
    EXPECT_CLOSE(sum, total, 1.e-6);
    // The null-collision rate must cover the real one.
    EXPECT_GE(gas.GetElectronNullCollisionRate(0), total);
  }

  // Rates are cross-section times density times speed: at twice the density
  // an electron of the same energy collides twice as often.
  const double rate1 = gas.GetElectronCollisionRate(10., 0);
  gas.SetPressure(2. * gas.GetPressure());
  EXPECT_CLOSE(gas.GetElectronCollisionRate(10., 0), 2. * rate1, 1.e-4);
}

/// Sampling collisions must reproduce the table they are drawn from: the
/// share of each term matches its rate, the energy loss matches its
/// threshold, and the outgoing direction is a unit vector.
void TestSampling() {
  std::cout << "Sampling:\n";
  MediumMagboltz gas("ar", 90., "co2", 10.);
  if (!EXPECT_TRUE(gas.Initialise(false))) return;
  const std::size_t nLevels = gas.GetNumberOfLevels();
  // Thresholds and names of the terms, to check the energy balance against.
  std::vector<double> thresholds(nLevels, 0.);
  std::vector<std::string> descriptions(nLevels);
  for (std::size_t i = 0; i < nLevels; ++i) {
    int ngas = 0, type = 0;
    gas.GetLevel(i, ngas, type, descriptions[i], thresholds[i]);
  }

  constexpr double e0 = 30.;
  constexpr std::size_t nColl = 200000;
  const double total = gas.GetElectronCollisionRate(e0, 0);

  std::vector<std::size_t> counts(nLevels, 0);
  bool directionOk = true, lossOk = true, gainOk = true;
  double maxImbalance = 0.;
  gas.ResetCollisionCounters();
  std::size_t nIonisingSampled = 0;
  for (std::size_t i = 0; i < nColl; ++i) {
    int type = 0, level = 0, band = 0;
    double e1 = 0., dx = 0., dy = 0., dz = 0.;
    std::vector<Medium::Secondary> secondaries;
    if (!gas.ElectronCollision(e0, type, level, e1, dx, dy, dz, secondaries,
                               band)) {
      lossOk = false;
      break;
    }
    if (level >= 0 && std::size_t(level) < nLevels) ++counts[level];
    if (type == ElectronCollisionTypeIonisation) ++nIonisingSampled;
    // The direction must come back normalised.
    const double norm = sqrt(dx * dx + dy * dy + dz * dz);
    if (std::abs(norm - 1.) > 1.e-6) directionOk = false;
    if (e1 < 0.) lossOk = false;
    // Energy bookkeeping. For a collision with a threshold, what the
    // electron keeps plus what it hands to its secondaries is exactly what
    // it brought minus the threshold of the level (which is negative for a
    // superelastic collision, where the molecule gives energy back).
    double eSec = 0.;
    for (const auto& s : secondaries) eSec += s.energy;
    if (type == ElectronCollisionTypeExcitation ||
        type == ElectronCollisionTypeIonisation ||
        type == ElectronCollisionTypeInelastic ||
        type == ElectronCollisionTypeSuperelastic) {
      const double imbalance = e1 + eSec - (e0 - thresholds[level]);
      // The balance does not close exactly, and should not: part of the
      // energy goes into the recoil of the molecule that was hit. Magboltz
      // writes the outgoing energy as e (1 - loss / (rgas e) - 2 d s2), so
      // what is missing is of order m / M of the incident energy -- here a
      // few parts per million. A level mistaken for another one would be
      // off by whole eV.
      const double rel = std::abs(imbalance) / e0;
      maxImbalance = std::max(maxImbalance, rel);
      if (rel > 2.e-4) {
        if (gainOk) {
          std::cout << "    type " << type << ", level " << level << " ("
                    << descriptions[level] << "): threshold "
                    << thresholds[level] << " eV, " << e0 << " -> " << e1
                    << " eV + " << eSec << " eV, imbalance " << imbalance
                    << " eV.\n";
        }
        gainOk = false;
      }
    } else if (type == ElectronCollisionTypeElastic) {
      // An elastic collision only takes the recoil energy, a fraction
      // 2 m / M of what the electron has.
      if (e1 > 1.001 * e0) gainOk = false;
    }
  }
  EXPECT_TRUE(directionOk);
  EXPECT_TRUE(lossOk);
  std::cout << "  largest energy imbalance " << maxImbalance * e0
            << " eV (" << maxImbalance << " of the incident energy).\n";
  EXPECT_TRUE(gainOk);
  EXPECT_GT(nIonisingSampled, std::size_t(0));

  // The share of each term must match its rate. Compare the terms that are
  // sampled often enough for the statistical error to be small.
  std::size_t nCompared = 0;
  bool sharesOk = true;
  for (std::size_t i = 0; i < nLevels; ++i) {
    if (counts[i] < 500) continue;
    ++nCompared;
    const double expected = gas.GetElectronCollisionRate(e0, i, 0) / total;
    const double sampled = double(counts[i]) / nColl;
    // Five standard deviations of a binomial with n = nColl.
    const double tol = 5. * sqrt(expected * (1. - expected) / nColl);
    if (std::abs(sampled - expected) > tol) {
      sharesOk = false;
      std::cout << "    term " << i << ": sampled " << sampled << ", expected "
                << expected << ".\n";
    }
  }
  std::cout << "  " << nCompared << " terms compared with their rates.\n";
  EXPECT_GT(nCompared, std::size_t(2));
  EXPECT_TRUE(sharesOk);

  // The counters must have seen every collision that was sampled.
  std::size_t nEl = 0, nIon = 0, nAtt = 0, nInel = 0, nExc = 0, nSup = 0;
  const std::size_t nTotal =
      gas.GetNumberOfElectronCollisions(nEl, nIon, nAtt, nInel, nExc, nSup);
  EXPECT_EQUAL(nTotal, nColl);
  EXPECT_EQUAL(nEl + nIon + nAtt + nInel + nExc + nSup, nColl);
  EXPECT_EQUAL(nIon, nIonisingSampled);

  // Below the lowest ionisation threshold, ionisation must not be sampled.
  gas.ResetCollisionCounters();
  for (std::size_t i = 0; i < 20000; ++i) {
    int type = 0, level = 0, band = 0;
    double e1 = 0., dx = 0., dy = 0., dz = 0.;
    std::vector<Medium::Secondary> secondaries;
    gas.ElectronCollision(5., type, level, e1, dx, dy, dz, secondaries, band);
  }
  gas.GetNumberOfElectronCollisions(nEl, nIon, nAtt, nInel, nExc, nSup);
  std::cout << "  at 5 eV: " << nIon << " ionising collisions.\n";
  EXPECT_EQUAL(nIon, std::size_t(0));
}

/// The energy range must grow geometrically, not by a few percent.
void TestEnergyRange() {
  std::cout << "Energy range:\n";
  constexpr double eMax = 40.;
  MediumMagboltz gas("ar");
  gas.SetMaxElectronEnergy(eMax);
  EXPECT_EQUAL(gas.GetMaxElectronEnergy(), eMax);

  // An electron just above the range: doubling the range covers it with a
  // lot of room to spare. Raising the range to 1.05 * e (as it used to be)
  // would leave the next electron a few percent higher rebuilding again.
  const double e1 = 1.01 * eMax;
  gas.GetElectronCollisionRate(e1, 0);
  std::cout << "  " << e1 << " eV -> range " << gas.GetMaxElectronEnergy()
            << " eV.\n";
  EXPECT_EQUAL(gas.GetMaxElectronEnergy(), 2 * eMax);

  // An electron far above the range: there the requested energy decides.
  const double e2 = 300.;
  gas.GetElectronCollisionRate(e2, 0);
  std::cout << "  " << e2 << " eV -> range " << gas.GetMaxElectronEnergy()
            << " eV.\n";
  EXPECT_EQUAL(gas.GetMaxElectronEnergy(), 1.05 * e2);

  // Whatever the range, energies within it must not change it.
  const double eMaxNow = gas.GetMaxElectronEnergy();
  for (const double e : {1., 10., 100., 0.99 * eMaxNow}) {
    gas.GetElectronCollisionRate(e, 0);
    EXPECT_EQUAL(gas.GetMaxElectronEnergy(), eMaxNow);
  }

  // The rates themselves must be finite and positive over the whole range.
  bool ok = true;
  for (const double e : {0.1, 1., 10., 100., 0.9 * eMaxNow}) {
    const double rate = gas.GetElectronCollisionRate(e, 0);
    if (!(rate > 0.) || !std::isfinite(rate)) ok = false;
  }
  EXPECT_TRUE(ok);
}

/// The photon table grows the same way. Extending it rebuilds everything the
/// electron table included, because Update runs the full Mixer.
void TestPhotonEnergyRange() {
  std::cout << "Photon energy range:\n";
  constexpr double eMax = 40.;
  MediumMagboltz gas("ar");
  gas.SetMaxPhotonEnergy(eMax);
  EXPECT_EQUAL(gas.GetMaxPhotonEnergy(), eMax);

  // Just above the range: doubled, not raised to 1.05 * e as it used to be.
  const double e1 = 1.01 * eMax;
  gas.GetPhotonCollisionRate(e1);
  std::cout << "  " << e1 << " eV -> range " << gas.GetMaxPhotonEnergy()
            << " eV.\n";
  EXPECT_EQUAL(gas.GetMaxPhotonEnergy(), 2 * eMax);

  // Far above the range: there the requested energy decides.
  const double e2 = 300.;
  gas.GetPhotonCollisionRate(e2);
  std::cout << "  " << e2 << " eV -> range " << gas.GetMaxPhotonEnergy()
            << " eV.\n";
  EXPECT_EQUAL(gas.GetMaxPhotonEnergy(), 1.05 * e2);

  // Sampling a collision extends the range the same way.
  const double e3 = 400.;
  int type = 0, level = 0;
  double e4 = 0., ctheta = 0.;
  std::vector<Medium::Secondary> secondaries;
  gas.PhotonCollision(e3, type, level, e4, ctheta, secondaries);
  std::cout << "  " << e3 << " eV (sampled) -> range "
            << gas.GetMaxPhotonEnergy() << " eV.\n";
  EXPECT_EQUAL(gas.GetMaxPhotonEnergy(), 2 * 1.05 * e2);

  // Energies within the range must not change it.
  const double eMaxNow = gas.GetMaxPhotonEnergy();
  for (const double e : {1., 10., 100., 0.99 * eMaxNow}) {
    gas.GetPhotonCollisionRate(e);
    EXPECT_EQUAL(gas.GetMaxPhotonEnergy(), eMaxNow);
  }

  // The rates themselves must be finite over the whole range, and
  // positive above the ionisation threshold of argon (15.8 eV). Below
  // it a photon in argon has nothing to interact with and the rate is
  // zero, which is the right answer, not a hole in the table.
  bool finite = true;
  for (const double e : {0.1, 1., 10., 20., 100., 0.9 * eMaxNow}) {
    const double rate = gas.GetPhotonCollisionRate(e);
    if (!std::isfinite(rate) || rate < 0.) finite = false;
  }
  EXPECT_TRUE(finite);
  bool positive = true;
  for (const double e : {20., 100., 0.9 * eMaxNow}) {
    if (!(gas.GetPhotonCollisionRate(e) > 0.)) positive = false;
  }
  EXPECT_TRUE(positive);
}

/// The photon table is linear up to 100 eV and logarithmic above, so that a
/// wide range (one keV photon is enough to ask for one) does not cost the
/// resolution at the thresholds, where the cross section jumps. With a purely
/// linear grid the bins of a 6.2 keV range are 1.24 eV wide, and the one
/// holding argon's ionisation threshold at 15.76 eV is sampled below it: the
/// rate comes out zero and photons just above the threshold, which is where
/// the de-excitation machinery puts them, never interact at all.
void TestPhotonGrid() {
  std::cout << "Photon grid:\n";
  MediumMagboltz fine("ar");
  fine.SetMaxPhotonEnergy(20.);
  MediumMagboltz wide("ar");
  wide.SetMaxPhotonEnergy(6200.);

  // Just above the ionisation threshold.
  const double rFine = fine.GetPhotonCollisionRate(15.9);
  const double rWide = wide.GetPhotonCollisionRate(15.9);
  std::cout << "  15.9 eV: " << rFine << " (20 eV range), " << rWide
            << " (6.2 keV range).\n";
  EXPECT_GT(rFine, 0.);
  EXPECT_CLOSE(rWide, rFine, 0.01);

  // Below the threshold there is nothing to interact with, whatever the grid.
  EXPECT_EQUAL(wide.GetPhotonCollisionRate(15.6), 0.);

  // The rest of the range must not have suffered: the two grids agree
  // wherever both are defined.
  bool same = true;
  for (const double e : {12., 16.5, 18., 19.9}) {
    const double r1 = fine.GetPhotonCollisionRate(e);
    const double r2 = wide.GetPhotonCollisionRate(e);
    if (fabs(r2 - r1) > 0.01 * std::max(r1, 1.)) same = false;
  }
  EXPECT_TRUE(same);

  // No step at the boundary between the two parts.
  const double rBelow = wide.GetPhotonCollisionRate(99.99);
  const double rAbove = wide.GetPhotonCollisionRate(100.01);
  std::cout << "  at the boundary: " << rBelow << " -> " << rAbove << ".\n";
  EXPECT_CLOSE(rAbove, rBelow, 0.01);

  // In the logarithmic part the binned rate must still be the cross section.
  // (Not at 3206 eV, the K edge of argon: a bin there is 13 eV wide and one
  // of them necessarily straddles the edge.)
  const double dens = wide.GetNumberDensity();
  bool accurate = true;
  double worst = 0.;
  for (const double e : {150., 500., 1000., 3000., 5900., 6100.}) {
    const double exact =
        dens * SpeedOfLight * OpticalData::PhotoabsorptionCrossSection("Ar", e);
    const double rate = wide.GetPhotonCollisionRate(e);
    const double dev = fabs(rate - exact) / exact;
    worst = std::max(worst, dev);
    if (dev > 0.02) accurate = false;
  }
  std::cout << "  logarithmic part: max. rel. deviation " << worst << ".\n";
  EXPECT_TRUE(accurate);
}

}  // namespace

int main() {
  TestComposition();
  TestLevels();
  TestCollisionRates();
  TestSampling();
  TestEnergyRange();
  TestPhotonEnergyRange();
  TestPhotonGrid();
  return TEST_SUMMARY("Magboltz.test");
}
