/// Tests of the de-excitation and photon-transport machinery of
/// MediumMagboltz and AvalancheMicroscopic.
///
/// The feature had no test at all, which is how a set of defects survived in
/// it for years. Each block below states which one it guards against.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

namespace {

constexpr unsigned int seed = 4321;

void SeedRng() {
  static RandomEngineRoot engine(seed);
  engine.SetSeed(seed);
  Random::SetEngine(engine);
}

/// Are the de-excitation data files where MediumMagboltz expects them?
/// If not, Mixer switches the model off and every subsequent call complains;
/// checking the precondition once turns a wall of messages into one.
bool DeexcitationDataAvailable(std::string& why) {
  const char* installdir = std::getenv("GARFIELD_INSTALL");
  if (!installdir) {
    why = "GARFIELD_INSTALL is not set";
    return false;
  }
  const std::string path =
      std::string(installdir) + "/share/Garfield/Data/Deexcitation/";
  for (const std::string file :
       {"OscillatorStrengths_Ar.txt", "TransitionRates_Ar.txt",
        "RateConstants_Ar_Ar.txt", "RateConstants_Ar_CO2.txt"}) {
    std::ifstream infile(path + file);
    if (!infile) {
      why = "cannot read " + path + file;
      return false;
    }
  }
  return true;
}

/// Energy of the Ar 1s2 resonance line [eV], to within a line width.
constexpr double eLine = 11.828;

/// Indices of the argon excitation terms, and the highest excitation energy.
void ExcitationLevels(MediumMagboltz& gas, std::vector<std::size_t>& levels,
                      double& eMax) {
  levels.clear();
  eMax = 0.;
  const std::size_t nLevels = gas.GetNumberOfLevels();
  for (std::size_t i = 0; i < nLevels; ++i) {
    int ngas = 0, type = 0;
    std::string descr;
    double e = 0.;
    if (!gas.GetLevel(i, ngas, type, descr, e)) continue;
    // Only argon (the first component) has de-excitation data.
    if (ngas != 0 || type != ElectronCollisionTypeExcitation) continue;
    levels.push_back(i);
    eMax = std::max(eMax, e);
  }
}

/// The table must be built, and the collision counters must start at zero.
/// Guards: m_nPhotonCollisions was never initialised, so
/// GetNumberOfPhotonCollisions returned whatever was on the stack.
void TestTable(MediumMagboltz& gas) {
  std::cout << "De-excitation table:\n";
  EXPECT_EQUAL(gas.GetNumberOfPhotonCollisions(), std::size_t(0));
  EXPECT_EQUAL(gas.GetNumberOfPenningTransfers(), std::size_t(0));
  std::size_t nElastic = 0, nIonising = 0, nInelastic = 0, nExcitation = 0;
  gas.GetNumberOfPhotonCollisions(nElastic, nIonising, nInelastic, nExcitation);
  EXPECT_EQUAL(nElastic + nIonising + nInelastic + nExcitation, std::size_t(0));

  std::vector<std::size_t> levels;
  double eMax = 0.;
  ExcitationLevels(gas, levels, eMax);
  std::cout << "    " << levels.size() << " argon excitation levels, "
            << "highest at " << eMax << " eV.\n";
  EXPECT_TRUE(levels.size() > 20);
  EXPECT_TRUE(eMax > 11. && eMax < 16.);
}

/// Walk the de-excitation cascade of every argon excitation level.
void TestCascade(MediumMagboltz& gas) {
  std::cout << "De-excitation cascade:\n";
  std::vector<std::size_t> levels;
  double eMax = 0.;
  ExcitationLevels(gas, levels, eMax);
  // A photon may be emitted anywhere within the absorption window of its
  // line, which is a small fraction of an eV; nothing may come out above
  // the top of the level scheme by more than that.
  const double eMaxPhoton = eMax + 0.5;

  constexpr unsigned int nTrials = 2000;
  std::size_t nPhotons = 0, nElectrons = 0, nOther = 0;
  std::size_t nAboveScheme = 0, nNotPositive = 0, nBadTime = 0;
  double eMaxSeen = 0.;
  std::vector<Medium::Secondary> secondaries;
  for (const auto level : levels) {
    for (unsigned int k = 0; k < nTrials; ++k) {
      int fLevel = 0;
      gas.ComputeDeexcitation(static_cast<int>(level), fLevel, secondaries);
      for (const auto& sec : secondaries) {
        if (sec.type == Particle::Photon) {
          ++nPhotons;
          eMaxSeen = std::max(eMaxSeen, sec.energy);
          if (sec.energy > eMaxPhoton) ++nAboveScheme;
          if (!(sec.energy > 0.)) ++nNotPositive;
        } else if (sec.type == Particle::Electron) {
          ++nElectrons;
          if (!(sec.energy > 0.)) ++nNotPositive;
        } else {
          ++nOther;
        }
        if (!(sec.time >= 0.) || !std::isfinite(sec.time)) ++nBadTime;
      }
    }
  }
  std::cout << "    " << nPhotons << " photons, " << nElectrons
            << " electrons from " << levels.size() * nTrials
            << " cascades; highest photon energy " << eMaxSeen << " eV.\n";
  // Both channels must be present: radiative decay, and Penning ionisation
  // of the CO2 admixture.
  EXPECT_TRUE(nPhotons > 0);
  EXPECT_TRUE(nElectrons > 0);
  // Only electrons and photons are produced.
  EXPECT_EQUAL(nOther, std::size_t(0));
  // No photon outside the level scheme, no zero/negative energies, no
  // negative or infinite times.
  EXPECT_EQUAL(nAboveScheme, std::size_t(0));
  EXPECT_EQUAL(nNotPositive, std::size_t(0));
  EXPECT_EQUAL(nBadTime, std::size_t(0));
}

/// The energy of a photon emitted in a decay to the ground state must stay
/// within the window in which the line can be re-absorbed.
/// Guards: the offset is drawn from a Voigt profile, whose Lorentzian
/// component has unbounded tails. Without a bound an 11.83 eV level emitted
/// a 20.86 eV photon, which is both unphysical and what used to trip the
/// self-deadlock in GetPhotonCollisionRate.
///
/// Testing this on the default window (1000 line widths, i.e. a few tenths
/// of an eV) would mean waiting for a rare tail excursion. Narrowing the
/// window to a single line width instead turns it into a per-photon check:
/// every photon emitted to the ground state must then sit right on top of
/// its line. Note that SetLineWidth takes effect without a rebuild.
void TestEmissionWindow(MediumMagboltz& gas) {
  std::cout << "Emission window:\n";
  std::vector<std::size_t> levels;
  double eMax = 0.;
  ExcitationLevels(gas, levels, eMax);
  // Energies of the excitation levels, to compare the photons against.
  std::vector<double> eLevels;
  for (const auto level : levels) {
    int ngas = 0, type = 0;
    std::string descr;
    double e = 0.;
    if (gas.GetLevel(level, ngas, type, descr, e)) eLevels.push_back(e);
  }

  gas.SetLineWidth(1.);
  constexpr unsigned int nTrials = 2000;
  // Generous compared with a line width (of order 1e-4 eV), tight compared
  // with the spacing of the levels.
  constexpr double tol = 0.01;
  std::size_t nChecked = 0, nOffLine = 0;
  double dMax = 0.;
  std::vector<Medium::Secondary> secondaries;
  for (const auto level : levels) {
    for (unsigned int k = 0; k < nTrials; ++k) {
      int fLevel = 0;
      gas.ComputeDeexcitation(static_cast<int>(level), fLevel, secondaries);
      for (const auto& sec : secondaries) {
        if (sec.type != Particle::Photon) continue;
        // Photons from a transition between two excited states carry the
        // difference of two level energies, which is a few eV at most;
        // only decays to the ground state are broadened.
        if (sec.energy < 11.) continue;
        ++nChecked;
        double d = 1.e3;
        for (const auto e : eLevels) d = std::min(d, std::abs(sec.energy - e));
        dMax = std::max(dMax, d);
        if (d > tol) ++nOffLine;
      }
    }
  }
  gas.SetLineWidth(1000.);
  printf("    %zu photons checked, largest offset from a line %.3g eV\n",
         nChecked, dMax);
  EXPECT_TRUE(nChecked > 100);
  EXPECT_EQUAL(nOffLine, std::size_t(0));
}

/// Shape of the absorption profile of a resonance line.
/// Guards: the line used to be evaluated with an approximation that diverges
/// at the line centre and was then clipped to a hard-sphere cross-section,
/// which made the collision rate constant across the whole core of the line
/// and ~300x too small at the centre.
void TestLineProfile(MediumMagboltz& gas) {
  std::cout << "Discrete line absorption:\n";
  // Locate the peak; the tabulated line energy is not known to better than
  // a line width here.
  double ePeak = eLine, cfPeak = 0.;
  for (int i = -400; i <= 400; ++i) {
    const double e = eLine + i * 2.5e-6;
    const double cf = gas.GetPhotonCollisionRate(e);
    if (cf > cfPeak) {
      cfPeak = cf;
      ePeak = e;
    }
  }
  // Continuum, far enough from any line.
  const double cfCont = gas.GetPhotonCollisionRate(11.4);
  printf("    peak %.4g /ns at %.5f eV, continuum %.4g /ns, ratio %.3g\n",
         cfPeak, ePeak, cfCont, cfPeak / cfCont);
  EXPECT_TRUE(cfCont > 0.);
  // Resonant absorption is orders of magnitude above the continuum.
  EXPECT_TRUE(cfPeak > 100. * cfCont);
  // The profile must fall off away from the centre. This is what the
  // clipped version did not do.
  const double cf1 = gas.GetPhotonCollisionRate(ePeak + 1.e-4);
  const double cf2 = gas.GetPhotonCollisionRate(ePeak + 1.e-3);
  const double cf3 = gas.GetPhotonCollisionRate(ePeak + 1.e-2);
  printf("    profile: %.4g > %.4g > %.4g > %.4g\n", cfPeak, cf1, cf2, cf3);
  EXPECT_TRUE(cfPeak > cf1);
  EXPECT_TRUE(cf1 > cf2);
  EXPECT_TRUE(cf2 > cf3);
  // Not merely decreasing: the core must drop by a large factor.
  EXPECT_TRUE(cfPeak > 10. * cf2);
}

/// The opt-in limit on the discrete line absorption cross-section, which
/// reproduces the behaviour of earlier versions of the class.
void TestCrossSectionLimit(MediumMagboltz& gas) {
  std::cout << "Line absorption cross-section limit:\n";
  const double e0 = eLine;
  const double e1 = eLine + 1.e-4;
  const double open0 = gas.GetPhotonCollisionRate(e0);
  const double open1 = gas.GetPhotonCollisionRate(e1);
  // Without a limit the two differ substantially (see TestLineProfile).
  EXPECT_TRUE(std::abs(open1 / open0 - 1.) > 0.1);

  // The value that used to be hard-wired: pi * (71 pm)^2.
  constexpr double csMax = 1.58368e-16;
  gas.SetMaxLineAbsorptionCrossSection(csMax);
  EXPECT_NEAR(gas.GetMaxLineAbsorptionCrossSection(), csMax, 1.e-22);
  const double cap0 = gas.GetPhotonCollisionRate(e0);
  const double cap1 = gas.GetPhotonCollisionRate(e1);
  printf("    limited: %.5g and %.5g /ns; unlimited: %.5g and %.5g /ns\n",
         cap0, cap1, open0, open1);
  // The limit flattens the core of the line, and lowers it.
  EXPECT_CLOSE(cap1, cap0, 1.e-3);
  EXPECT_TRUE(cap0 < open0);

  gas.UnsetMaxLineAbsorptionCrossSection();
  EXPECT_TRUE(gas.GetMaxLineAbsorptionCrossSection() < 0.);
  EXPECT_CLOSE(gas.GetPhotonCollisionRate(e0), open0, 1.e-6);
}

/// Asking for a photon energy outside the tabulated range must extend the
/// range and return, not hang.
/// Guards: GetPhotonCollisionRate and PhotonCollision took a shared lock and
/// then called SetMaxPhotonEnergy/Update, which take the same
/// std::shared_mutex exclusively. std::shared_mutex is not upgradable, so
/// the thread blocked forever. If this test times out, that is back.
void TestEnergyRange(MediumMagboltz& gas) {
  std::cout << "Photon energy range:\n";
  const double eHigh = 1.5 * gas.GetMaxPhotonEnergy();
  const double cf = gas.GetPhotonCollisionRate(eHigh);
  std::cout << "    rate at " << eHigh << " eV: " << cf << " /ns\n";
  EXPECT_TRUE(gas.GetMaxPhotonEnergy() >= eHigh);
  EXPECT_TRUE(cf >= 0.);
}

/// Transport an avalanche with photon transport switched on and check that
/// the photons add up.
/// Guards: photons used to be recorded without their times (t0 and t1 were
/// never assigned), photons that no gas component can absorb vanished
/// without a record, and the collision counters did not match the number of
/// absorbed photons.
void TestTransport(MediumMagboltz& gas) {
  std::cout << "Photon transport:\n";
  constexpr double gap = 0.01;
  ComponentConstant cmp;
  cmp.SetMedium(&gas);
  cmp.SetArea(-1., -1., 0., 1., 1., gap);
  cmp.SetElectricField(0., 0., -1.e5);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  sensor.SetArea(-1., -1., 0., 1., 1., gap);

  AvalancheMicroscopic aval(&sensor);
  aval.EnableSignalCalculation(false);
  aval.EnablePhotonTransport(true);
  aval.EnableAvalancheSizeLimit(300);
  aval.AvalancheElectron(0., 0., 1.e-7, 0., 0.1, 0., 0., 1.);

  int ne = 0, ni = 0;
  aval.GetAvalancheSize(ne, ni);
  const std::size_t nPhotons = aval.GetNumberOfPhotons();
  std::cout << "    ne = " << ne << ", ni = " << ni
            << ", photons = " << nPhotons << "\n";
  EXPECT_TRUE(ne > 0);
  EXPECT_TRUE(nPhotons > 0);

  std::map<int, std::size_t> byStatus;
  std::size_t nBadTime = 0;
  double t0Max = 0.;
  for (std::size_t i = 0; i < nPhotons; ++i) {
    double e = 0., x0 = 0., y0 = 0., z0 = 0., t0 = 0.;
    double x1 = 0., y1 = 0., z1 = 0., t1 = 0.;
    int status = 0;
    aval.GetPhoton(i, e, x0, y0, z0, t0, x1, y1, z1, t1, status);
    ++byStatus[status];
    if (!(t0 >= 0.) || !(t1 >= t0) || !std::isfinite(t1)) ++nBadTime;
    t0Max = std::max(t0Max, t0);
  }
  // Times are filled in and ordered.
  EXPECT_EQUAL(nBadTime, std::size_t(0));
  EXPECT_TRUE(t0Max > 0.);

  // Every photon is accounted for exactly once.
  std::size_t nAccounted = 0;
  for (const auto& s : byStatus) {
    const char* name = s.first == StatusPhotonAbsorbed  ? "absorbed"
                       : s.first == StatusLeftDriftMedium ? "left medium"
                       : s.first == StatusLeftDriftArea   ? "left area"
                       : s.first == StatusHitPlane        ? "hit plane"
                       : s.first == StatusCalculationAbandoned ? "abandoned"
                                                              : "unknown";
    printf("    status %3d (%-11s): %6zu\n", s.first, name, s.second);
    nAccounted += s.second;
    EXPECT_TRUE(std::string(name) != "unknown");
  }
  EXPECT_EQUAL(nAccounted, nPhotons);

  // The medium's collision counters must add up to the number of photons
  // that were absorbed.
  std::size_t nElastic = 0, nIonising = 0, nInelastic = 0, nExcitation = 0;
  const std::size_t nColl = gas.GetNumberOfPhotonCollisions(
      nElastic, nIonising, nInelastic, nExcitation);
  printf("    collisions: elastic %zu, ionising %zu, inelastic %zu, "
         "line absorption %zu\n",
         nElastic, nIonising, nInelastic, nExcitation);
  EXPECT_EQUAL(nColl, byStatus[StatusPhotonAbsorbed]);
  // In Ar/CO2 the resonance lines dominate the absorption.
  EXPECT_TRUE(nExcitation > 0);
}

}  // namespace

int main() {
  SeedRng();

  // MediumMagboltz reads the de-excitation data from
  // $GARFIELD_INSTALL/share/Garfield/Data/Deexcitation and quietly
  // switches the model off if it cannot; say so plainly.
  std::string why;
  if (!DeexcitationDataAvailable(why)) {
    std::cerr << "De-excitation data not available: " << why << ".\n";
    EXPECT_TRUE(false);
    return TEST_SUMMARY("Deexcitation.test");
  }

  MediumMagboltz gas;
  gas.SetComposition("ar", 90., "co2", 10.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  gas.EnableDeexcitation();
  EXPECT_TRUE(gas.Initialise());

  TestTable(gas);

  TestCascade(gas);
  TestEmissionWindow(gas);
  TestLineProfile(gas);
  TestCrossSectionLimit(gas);
  // Extends the photon energy range, which rebuilds the tables; keep it
  // after the tests that depend on the range being at its default.
  TestEnergyRange(gas);
  TestTransport(gas);

  return TEST_SUMMARY("Deexcitation.test");
}
