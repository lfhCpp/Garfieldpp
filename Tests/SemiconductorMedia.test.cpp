// Semiconductor media: MediumSilicon, MediumCdTe, MediumGaAs, MediumGaN and
// MediumDiamond.
//
// Three groups of checks:
//
//  - the contract all five obey: the drift direction, v = mu E at low field,
//    the response to a change of temperature and to a user-set mobility, and
//    a Townsend coefficient that never falls with the field;
//  - the state contract -- a setter takes effect at once, and a query does
//    not modify the medium. The transport parameters used to be recomputed
//    lazily inside the transport functions, which the avalanche classes call
//    concurrently from their worker threads, so a query was both a data race
//    and, for a parameter that had just been set, a stale answer;
//  - silicon on its own, which has by far the richest model: a choice of
//    parameterisation for the lattice mobility, the doping dependence, the
//    high-field mobility, the saturation velocity and impact ionisation.
//
// Beyond the common contract the five differ, and the tests say how. The
// drift velocity saturates in silicon and diamond, goes through a maximum in
// GaAs and GaN (negative differential mobility), and in CdTe does not
// saturate at all: that one is a constant-mobility model. Impact ionisation
// is parameterised for silicon, GaAs and GaN, and absent for CdTe and
// diamond.

#include <cmath>
#include <future>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumCdTe.hh"
#include "Garfield/MediumDiamond.hh"
#include "Garfield/MediumGaAs.hh"
#include "Garfield/MediumGaN.hh"
#include "Garfield/MediumSilicon.hh"

using namespace Garfield;

namespace {

// ----------------------------------------------------------------------
//  Helpers
// ----------------------------------------------------------------------

/// Drift speed [cm/ns] at a field of e [V/cm] along z.
template <typename M>
double Speed(M& medium, const double e, const bool electron) {
  double vx = 0., vy = 0., vz = 0.;
  if (electron) {
    medium.ElectronVelocity(0., 0., e, 0., 0., 0., vx, vy, vz);
  } else {
    medium.HoleVelocity(0., 0., e, 0., 0., 0., vx, vy, vz);
  }
  return sqrt(vx * vx + vy * vy + vz * vz);
}

/// Townsend coefficient [1/cm] at a field of e [V/cm] along z.
template <typename M>
double Alpha(M& medium, const double e, const bool electron) {
  double a = 0.;
  if (electron) {
    medium.ElectronTownsend(0., 0., e, 0., 0., 0., a);
  } else {
    medium.HoleTownsend(0., 0., e, 0., 0., 0., a);
  }
  return a;
}

// ----------------------------------------------------------------------
//  The contract that every semiconductor medium obeys
// ----------------------------------------------------------------------

/// Electrons drift against the field and holes along it, and without a
/// magnetic field neither picks up a transverse component. A sign error
/// would still make the carrier arrive somewhere, so this is worth its own
/// check.
template <typename M>
void TestDriftDirection(const std::string& name) {
  M medium;
  constexpr double e = 1.e3;
  double vx = 0., vy = 0., vz = 0.;
  medium.ElectronVelocity(0., 0., e, 0., 0., 0., vx, vy, vz);
  EXPECT_LT(vz, 0.);
  EXPECT_NEAR(vx, 0., 1.e-12);
  EXPECT_NEAR(vy, 0., 1.e-12);
  medium.HoleVelocity(0., 0., e, 0., 0., 0., vx, vy, vz);
  EXPECT_GT(vz, 0.);
  EXPECT_NEAR(vx, 0., 1.e-12);
  EXPECT_NEAR(vy, 0., 1.e-12);
  // No field, no drift. Worth stating: the high-field expressions divide by
  // the field, and GaAs and GaN used to return NaN here.
  for (const bool electron : {true, false}) {
    double wx = 0., wy = 0., wz = 0.;
    if (electron) {
      medium.ElectronVelocity(0., 0., 0., 0., 0., 0., wx, wy, wz);
    } else {
      medium.HoleVelocity(0., 0., 0., 0., 0., 0., wx, wy, wz);
    }
    EXPECT_NEAR(wx, 0., 1.e-12);
    EXPECT_NEAR(wy, 0., 1.e-12);
    EXPECT_NEAR(wz, 0., 1.e-12);
  }
  std::cout << "  " << name << ": electrons against the field, holes along.\n";
}

/// At low field the drift speed is proportional to the field, and the
/// constant of proportionality is the mobility the medium reports. Electrons
/// are the faster carriers in all of these materials.
template <typename M>
void TestLowFieldVelocity(const std::string& name) {
  M medium;
  // Low enough for the high-field correction to be small; it is already a
  // couple of per mille at 100 V/cm in some of them.
  constexpr double e = 10.;
  const double mue = medium.ElectronMobility();
  const double muh = medium.HoleMobility();
  EXPECT_GT(mue, 0.);
  EXPECT_GT(muh, 0.);
  EXPECT_GT(mue, muh);
  // Proportionality, which holds whatever the model.
  EXPECT_CLOSE(Speed(medium, 2. * e, true), 2. * Speed(medium, e, true), 5.e-3);
  EXPECT_CLOSE(Speed(medium, 2. * e, false), 2. * Speed(medium, e, false),
               5.e-3);
  // And the constant is the mobility.
  EXPECT_CLOSE(Speed(medium, e, true), mue * e, 5.e-3);
  EXPECT_CLOSE(Speed(medium, e, false), muh * e, 5.e-3);
  std::cout << "  " << name << ": mu_e = " << mue << ", mu_h = " << muh
            << " cm2/(V ns), v_h(" << e << " V/cm) / (mu_h E) = "
            << Speed(medium, e, false) / (muh * e) << ".\n";
}

/// Both carriers in GaAs follow the Barnes parameterisation
///
///     v(E) = (mu0 E + vsat (E / E0)^4) / (1 + (E / E0)^4),   E0 = 4 kV/cm
///
/// (J. J. Barnes, R. J. Lomax, G. I. Haddad, IEEE Trans. Electron Devices
/// ED-23 (1976) 1042; the same expression as the transferred electron model
/// of Sentaurus Device, whose E0 = 4 kV/cm applies to both carriers), so
/// both tend to mu0 E at low field and to their saturation velocity at high
/// field.
///
/// The hole branch used to be a first-order transcription of that,
/// (mu0 + vsat / E0) / (1 + E / E0), whose low-field limit is mu0 + vsat / E0
/// rather than mu0: with the saturation velocity of GaAs that extra term is
/// nearly five times mu0 itself, so holes drifted at an effective
/// 2325 cm2/(V s) where HoleMobility() reports the textbook 400.
void TestGaAsVelocityModel() {
  std::cout << "GaAs (Barnes):\n";
  MediumGaAs gaas;
  // Low field: mu0 E, for both carriers.
  constexpr double eLow = 10.;
  EXPECT_CLOSE(Speed(gaas, eLow, true), gaas.ElectronMobility() * eLow, 1.e-6);
  EXPECT_CLOSE(Speed(gaas, eLow, false), gaas.HoleMobility() * eLow, 1.e-6);
  // High field: the saturation velocity, which the class currently takes to
  // be the same for both carriers, 1.13e-2 - 3.6e-3 (T / 300 K) cm/ns.
  const double vSatE = Speed(gaas, 1.e6, true);
  const double vSatH = Speed(gaas, 1.e6, false);
  std::cout << "  saturation velocity " << vSatE << " (electrons), " << vSatH
            << " (holes) cm/ns.\n";
  EXPECT_CLOSE(vSatE, 1.13e-2 - 3.6e-3, 1.e-4);
  EXPECT_CLOSE(vSatH, vSatE, 1.e-4);
  // The holes rise to it monotonically, without the overshoot the electrons
  // have: mu0 E0 is far below vsat for them, so the numerator never gets
  // ahead of the denominator by more than the 1e-5 the mu0 E term is worth.
  double vPrev = 0.;
  for (const double e : {1.e2, 1.e3, 1.e4, 1.e5}) {
    const double v = Speed(gaas, e, false);
    EXPECT_GT(v, vPrev);
    EXPECT_LE(v, vSatH * 1.001);
    vPrev = v;
  }
  // Flat from there on.
  EXPECT_CLOSE(Speed(gaas, 1.e6, false), Speed(gaas, 1.e5, false), 1.e-3);
}

/// The atomic number and weight are per-atom averages over the constituents,
/// so their ratio is the A/Z of ordinary matter, close to 2. CdTe used to
/// have the two atomic numbers of Cd and Te run together into "48.52" and
/// the *sum* of the two atomic weights instead of their average, which put
/// the electron density it implies out by a factor two.
template <typename M>
void TestAtomicProperties(const std::string& name) {
  M medium;
  const double z = medium.GetAtomicNumber();
  const double a = medium.GetAtomicWeight();
  std::cout << "  " << name << ": Z = " << z << ", A = " << a
            << ", A/Z = " << a / z << ".\n";
  EXPECT_GT(z, 0.);
  EXPECT_GT(a, 0.);
  EXPECT_GT(a / z, 1.9);
  EXPECT_LT(a / z, 2.6);
  EXPECT_GT(medium.GetMassDensity(), 0.);
}

/// The mobilities must follow a change of the temperature immediately, that
/// is, without a transport function being called in between. Electron
/// mobilities decrease with temperature in all of these materials.
template <typename M>
void TestTemperature(const std::string& name) {
  M medium;
  medium.SetTemperature(250.);
  const double mu250 = medium.ElectronMobility();
  medium.SetTemperature(350.);
  const double mu350 = medium.ElectronMobility();
  std::cout << "  " << name << ": mu(250 K) = " << mu250
            << ", mu(350 K) = " << mu350 << " cm2/(V ns).\n";
  EXPECT_GT(mu250, 0.);
  EXPECT_GT(mu350, 0.);
  EXPECT_LT(mu350, mu250);
}

/// A mobility set by the user must be kept -- including across a change of
/// temperature -- and giving the medium a parameterisation again must bring
/// the computed value back. `unset` is how that is done: the four simple
/// media have UnsetLowFieldMobility, silicon drops the user value when a
/// lattice or doping model is selected.
template <typename M, typename Unset>
void TestUserMobility(const std::string& name, Unset unset) {
  M medium;
  const double mu0 = medium.ElectronMobility();
  medium.SetLowFieldMobility(1.e-6, 1.e-6);
  EXPECT_EQUAL(medium.ElectronMobility(), 1.e-6);
  medium.SetTemperature(350.);
  EXPECT_EQUAL(medium.ElectronMobility(), 1.e-6);
  unset(medium);
  EXPECT_TRUE(medium.ElectronMobility() != 1.e-6);
  medium.SetTemperature(300.);
  EXPECT_NEAR(medium.ElectronMobility(), mu0, 1.e-12 * mu0);
  std::cout << "  " << name << ": user mobility kept and dropped again.\n";
}

/// Impact ionisation is not parameterised in every one of these media. Where
/// it is, the coefficient must be negligible at a field at which no
/// multiplication occurs and must grow from there; where it is not, it must
/// be zero rather than something arbitrary.
template <typename M>
void TestTownsend(const std::string& name, const bool parameterised) {
  M medium;
  const std::vector<double> fields = {1.e3, 1.e4, 1.e5, 3.e5, 1.e6};
  double aPrev = -1.;
  bool ok = true;
  for (const double e : fields) {
    for (const bool electron : {true, false}) {
      if (Alpha(medium, e, electron) < 0.) ok = false;
    }
    // Non-decreasing in the field.
    const double a = Alpha(medium, e, true);
    if (a < aPrev) ok = false;
    aPrev = a;
  }
  EXPECT_TRUE(ok);
  EXPECT_LT(Alpha(medium, 1.e4, true), 1.e-3);
  const double aMax = Alpha(medium, 1.e6, true);
  std::cout << "  " << name << ": alpha(1e5 V/cm) = "
            << Alpha(medium, 1.e5, true) << " /cm, alpha(1e6 V/cm) = " << aMax
            << " /cm.\n";
  if (parameterised) {
    // Judged by how steeply it rises, not by an absolute value: GaN has a
    // very high breakdown field and its alpha is still only 0.1 /cm at
    // 1e6 V/cm, where silicon is already at 2e5 /cm.
    EXPECT_GT(aMax, 0.);
    EXPECT_GT(aMax, 100. * Alpha(medium, 1.e5, true));
  } else {
    EXPECT_EQUAL(aMax, 0.);
  }
}

/// The high-field transport of GaN follows the temperature too, not just the
/// low-field mobility. Schwierz (Solid-State Electronics 49 (2005) 889),
/// whose Eqs. (6) and (7) the class implements, states the trends: with
/// increasing temperature the low-field slope, the peak velocity and the
/// velocity at high field all decrease, while the field at which the peak
/// occurs increases. All four are checked here, at the temperatures of the
/// paper's Fig. 5.
void TestGaNHighFieldTemperature() {
  std::cout << "GaN (Schwierz), high field vs temperature:\n";
  double vPeakPrev = 1.e30, ePeakPrev = 0., vHighPrev = 1.e30, muPrev = 1.e30;
  for (const double temperature : {300., 450., 600.}) {
    MediumGaN gan;
    gan.SetTemperature(temperature);
    // Locate the peak of the velocity-field curve.
    double vPeak = 0., ePeak = 0.;
    for (double e = 1.e4; e < 1.e6; e *= 1.02) {
      const double v = Speed(gan, e, true);
      if (v > vPeak) {
        vPeak = v;
        ePeak = e;
      }
    }
    const double vHigh = Speed(gan, 1.e6, true);
    const double mu = gan.ElectronMobility();
    std::cout << "  " << temperature << " K: peak " << vPeak << " cm/ns at "
              << 1.e-3 * ePeak << " kV/cm, v(1 MV/cm) = " << vHigh
              << ", mu = " << mu << ".\n";
    // There is a peak at all, i.e. the negative differential mobility that
    // makes this a transferred-electron material.
    EXPECT_GT(vPeak, vHigh);
    EXPECT_GT(ePeak, 1.e5);
    if (vPeakPrev < 1.e29) {
      EXPECT_LT(vPeak, vPeakPrev);    // peak velocity falls
      EXPECT_GT(ePeak, ePeakPrev);    // and moves to higher field
      EXPECT_LT(vHigh, vHighPrev);    // the high-field velocity falls
      EXPECT_LT(mu, muPrev);          // so does the low-field mobility
    }
    vPeakPrev = vPeak;
    ePeakPrev = ePeak;
    vHighPrev = vHigh;
    muPrev = mu;
  }
}

// ----------------------------------------------------------------------
//  Where the media differ: the high-field drift velocity
// ----------------------------------------------------------------------

/// Silicon and diamond saturate; GaAs and GaN go through a maximum and then
/// fall (negative differential mobility, which is real physics for both);
/// CdTe does neither, because it has no field-dependent model at all -- its
/// drift velocity grows in proportion to the field however high that gets.
/// Pinned so that the day CdTe acquires a high-field model, this says so.
void TestHighFieldVelocity() {
  std::cout << "High-field drift velocity:\n";
  {
    MediumSilicon si;
    MediumDiamond diamond;
    const double vSi = Speed(si, 1.e6, true) / Speed(si, 3.e5, true);
    const double vC = Speed(diamond, 1.e6, true) / Speed(diamond, 3.e5, true);
    std::cout << "  saturating: v(1e6)/v(3e5) = " << vSi << " (Si), " << vC
              << " (diamond).\n";
    EXPECT_CLOSE(vSi, 1., 0.05);
    EXPECT_CLOSE(vC, 1., 0.05);
  }
  {
    // The peak of the velocity-field curve sits near 1e4 V/cm in GaAs and
    // near 1e5 V/cm in GaN.
    MediumGaAs gaas;
    MediumGaN gan;
    const double peakGaAs = Speed(gaas, 1.e4, true);
    const double peakGaN = Speed(gan, 1.e5, true);
    std::cout << "  peaked: GaAs " << peakGaAs << " -> "
              << Speed(gaas, 1.e6, true) << ", GaN " << peakGaN << " -> "
              << Speed(gan, 1.e6, true) << " cm/ns.\n";
    EXPECT_LT(Speed(gaas, 1.e6, true), peakGaAs);
    EXPECT_GT(peakGaAs, Speed(gaas, 1.e3, true));
    EXPECT_LT(Speed(gan, 1.e6, true), peakGaN);
    EXPECT_GT(peakGaN, Speed(gan, 1.e3, true));
  }
  {
    // Constant mobility: the speed is strictly proportional to the field.
    MediumCdTe cdte;
    const double ratio = Speed(cdte, 1.e6, true) / Speed(cdte, 1.e5, true);
    std::cout << "  CdTe (constant mobility): v(1e6)/v(1e5) = " << ratio
              << ".\n";
    EXPECT_CLOSE(ratio, 10., 1.e-9);
  }
  {
    // Only the electrons overshoot in GaAs and GaN; the holes saturate.
    MediumGaAs gaas;
    MediumGaN gan;
    EXPECT_CLOSE(Speed(gaas, 1.e6, false) / Speed(gaas, 3.e5, false), 1., 0.05);
    EXPECT_CLOSE(Speed(gan, 1.e6, false) / Speed(gan, 3.e5, false), 1., 0.2);
  }
}

// ----------------------------------------------------------------------
//  State: setters take effect at once, queries leave the medium alone
// ----------------------------------------------------------------------

/// The electron concentration enters the mobility of GaN. It used to be
/// ignored (it did not flag the parameters as out of date).
void TestGaNConcentration() {
  MediumGaN gan;
  const double mu0 = gan.ElectronMobility();
  gan.SetElectronConcentration(1.e19);
  const double mu1 = gan.ElectronMobility();
  std::cout << "  GaN: mu(7.78e16 cm-3) = " << mu0 << ", mu(1e19 cm-3) = "
            << mu1 << " cm2/(V ns).\n";
  EXPECT_LT(mu1, mu0);
}

/// Querying a freshly constructed medium from several threads at once must
/// give the same answer in each of them (and must not build any tables).
/// A smoke test: it is the harness a run under a thread sanitiser would use.
void TestConcurrentQueries() {
  constexpr unsigned int nThreads = 8;
  MediumSilicon si;
  const double mu = si.ElectronMobility();
  std::vector<std::future<double>> futures;
  for (unsigned int i = 0; i < nThreads; ++i) {
    futures.push_back(std::async(std::launch::async, [&si]() {
      double vz2 = 0.;
      for (unsigned int j = 0; j < 1000; ++j) {
        double vx = 0., vy = 0., vz = 0.;
        si.ElectronVelocity(0., 0., 1.e3, 0., 0., 0., vx, vy, vz);
        vz2 = vz;
      }
      return vz2;
    }));
  }
  std::vector<double> results;
  for (auto& future : futures) results.push_back(future.get());
  bool identical = true;
  for (const double r : results) {
    if (r != results.front()) identical = false;
  }
  std::cout << "  " << nThreads << " threads: vz = " << results.front()
            << " cm/ns.\n";
  EXPECT_TRUE(identical);
  // The transport functions must have left the medium alone.
  EXPECT_EQUAL(si.ElectronMobility(), mu);
}

// ----------------------------------------------------------------------
//  Silicon in detail
// ----------------------------------------------------------------------

/// D / mu = kT / e at low field.
void TestEinsteinRelation() {
  MediumSilicon si;
  constexpr double t = 293.15;
  si.SetTemperature(t);
  const double kT = BoltzmannConstant * t;
  constexpr double e = 100.;
  for (const bool electron : {true, false}) {
    double dl = 0., dt = 0.;
    if (electron) {
      si.ElectronDiffusion(0., 0., e, 0., 0., 0., dl, dt);
    } else {
      si.HoleDiffusion(0., 0., e, 0., 0., 0., dl, dt);
    }
    // Garfield tabulates sigma = d * sqrt(L), i.e. d = sqrt(2 D / v).
    const double v = Speed(si, e, electron);
    const double d = 0.5 * dl * dl * v;
    const double mu = electron ? si.ElectronMobility() : si.HoleMobility();
    EXPECT_CLOSE(d / mu, kT, 1.e-3);
  }
}

/// Whichever high-field model is chosen, the drift speed must grow
/// monotonically with the field and the mobility must fall.
void TestHighFieldMobility() {
  const std::vector<std::string> models = {"Minimos", "Canali", "Reggiani",
                                           "Constant"};
  const std::vector<double> fields = {1.e2, 1.e3, 3.e3, 1.e4, 3.e4, 1.e5,
                                      3.e5};
  for (const auto& model : models) {
    for (const bool electron : {true, false}) {
      MediumSilicon si;
      si.SetHighFieldMobilityModel(model);
      double vPrev = 0., muPrev = 0.;
      for (const double e : fields) {
        const double v = Speed(si, e, electron);
        const double mu = v / e;
        EXPECT_TRUE(v > vPrev);
        if (muPrev > 0. && model != "Constant") EXPECT_TRUE(mu < muPrev);
        vPrev = v;
        muPrev = mu;
      }
    }
  }
}

/// With a field-dependent model the drift speed saturates. The Canali
/// values at 300 K are the published parameterisation (Canali et al., IEEE
/// Trans. Electron Devices 22 (1975) 1045).
void TestSaturationVelocity() {
  MediumSilicon si;
  si.SetTemperature(300.);
  si.SetHighFieldMobilityModelCanali();
  si.SetSaturationVelocityModelCanali();
  constexpr double e = 1.e6;
  EXPECT_CLOSE(Speed(si, e, true), 1.07e-2, 0.02);
  EXPECT_CLOSE(Speed(si, e, false), 8.37e-3, 0.02);
  // Electrons stay ahead of holes at every field.
  for (const double f : {1.e3, 1.e4, 1.e5, 1.e6}) {
    EXPECT_TRUE(Speed(si, f, true) > Speed(si, f, false));
  }
}

/// Ionised impurities scatter carriers, so the mobility must fall with
/// doping, whichever model is used.
void TestDopingDependence() {
  for (const bool masetti : {true, false}) {
    for (const char type : {'n', 'p'}) {
      double muPrev = 0.;
      for (const double c : {1.e12, 1.e14, 1.e16, 1.e18}) {
        MediumSilicon si;
        if (masetti) {
          si.SetDopingMobilityModelMasetti();
        } else {
          si.SetDopingMobilityModelMinimos();
        }
        si.SetDoping(type, c);
        // Touch the medium so that the mobilities are updated.
        Speed(si, 100., true);
        const double mu = si.ElectronMobility() + si.HoleMobility();
        if (muPrev > 0.) EXPECT_TRUE(mu < muPrev);
        muPrev = mu;
      }
    }
  }
}

/// More phonons at higher temperature, so the lattice mobility must fall.
void TestTemperatureDependence() {
  const std::vector<std::string> models = {"Minimos", "Sentaurus", "Reggiani"};
  for (const auto& model : models) {
    double muPrev = 0.;
    for (const double t : {200., 250., 300., 350.}) {
      MediumSilicon si;
      si.SetLatticeMobilityModel(model);
      si.SetTemperature(t);
      Speed(si, 100., true);
      const double mu = si.ElectronMobility() + si.HoleMobility();
      if (muPrev > 0.) EXPECT_TRUE(mu < muPrev);
      muPrev = mu;
    }
  }
}

/// Impact ionisation sets in at high field and is stronger for electrons.
void TestImpactIonisation() {
  const std::vector<std::string> models = {
      "VanOverstraeten", "Grant", "Massey", "Okuto",
      "VanOverstraeten-CurrasMoll", "Massey-CurrasMoll", "Okuto-CurrasMoll"};
  for (const auto& model : models) {
    MediumSilicon si;
    EXPECT_TRUE(si.SetImpactIonisationModel(model));
    // Negligible at a field where no multiplication occurs.
    EXPECT_TRUE(Alpha(si, 1.e4, true) < 1.e-3);
    double aPrev = 0.;
    for (const double e : {1.e5, 2.e5, 3.e5, 5.e5, 1.e6}) {
      const double a = Alpha(si, e, true);
      EXPECT_TRUE(a >= 0.);
      EXPECT_TRUE(a > aPrev);
      aPrev = a;
    }
    // In silicon electrons ionise more readily than holes.
    EXPECT_TRUE(Alpha(si, 3.e5, true) > Alpha(si, 3.e5, false));
  }
}

/// Curras and Moll (IEEE Trans. Electron Devices 70 (2023) 2919) refitted
/// the van Overstraeten - de Man, Massey and Okuto - Crowell forms to the
/// same set of LGAD gain measurements. The reference values are Tables II-IV
/// of the paper evaluated by hand at 3.5e5 V/cm, at the two ends and in the
/// middle of the temperature range of the fit; the tolerance is well below
/// the change any single mistyped parameter would make. Having been fitted
/// to the same data, the three agree with each other to within the 10%
/// the authors quote, and they move the coefficients in the direction the
/// paper reports relative to the published parameter sets: alpha_e above
/// Massey and Okuto - Crowell, alpha_h below van Overstraeten - de Man.
void TestCurrasMollParameters() {
  constexpr double e = 3.5e5;
  struct Reference {
    const char* model;
    double t;
    double alphaE;
    double alphaH;
  };
  const std::vector<Reference> refs = {
      {"Massey-CurrasMoll", 258.15, 2.9808e4, 2.9501e3},
      {"Massey-CurrasMoll", 293.15, 2.6855e4, 2.4572e3},
      {"Massey-CurrasMoll", 313.15, 2.5302e4, 2.2135e3},
      {"VanOverstraeten-CurrasMoll", 258.15, 2.9091e4, 3.0917e3},
      {"VanOverstraeten-CurrasMoll", 293.15, 2.6590e4, 2.5506e3},
      {"VanOverstraeten-CurrasMoll", 313.15, 2.5067e4, 2.2493e3},
      {"Okuto-CurrasMoll", 258.15, 2.9505e4, 3.4204e3},
      {"Okuto-CurrasMoll", 293.15, 2.7595e4, 2.6311e3},
      {"Okuto-CurrasMoll", 313.15, 2.6500e4, 2.2535e3},
  };
  for (const auto& ref : refs) {
    MediumSilicon si;
    si.SetTemperature(ref.t);
    EXPECT_TRUE(si.SetImpactIonisationModel(ref.model));
    EXPECT_NEAR(Alpha(si, e, true), ref.alphaE, 1.e-2 * ref.alphaE);
    EXPECT_NEAR(Alpha(si, e, false), ref.alphaH, 1.e-2 * ref.alphaH);
  }

  MediumSilicon si;
  si.SetTemperature(293.15);
  si.SetImpactIonisationModelMasseyCurrasMoll();
  const double aeMassey = Alpha(si, e, true);
  const double ahMassey = Alpha(si, e, false);
  si.SetImpactIonisationModelVanOverstraetenDeManCurrasMoll();
  const double aeVanOverstraeten = Alpha(si, e, true);
  const double ahVanOverstraeten = Alpha(si, e, false);
  si.SetImpactIonisationModelOkutoCrowellCurrasMoll();
  const double aeOkuto = Alpha(si, e, true);
  const double ahOkuto = Alpha(si, e, false);
  EXPECT_NEAR(aeVanOverstraeten, aeMassey, 0.1 * aeMassey);
  EXPECT_NEAR(aeOkuto, aeMassey, 0.1 * aeMassey);
  EXPECT_NEAR(ahVanOverstraeten, ahMassey, 0.1 * ahMassey);
  EXPECT_NEAR(ahOkuto, ahMassey, 0.1 * ahMassey);

  si.SetImpactIonisationModelMassey();
  EXPECT_GT(aeMassey, Alpha(si, e, true));
  si.SetImpactIonisationModelOkutoCrowell();
  EXPECT_GT(aeOkuto, Alpha(si, e, true));
  si.SetImpactIonisationModelVanOverstraetenDeMan();
  EXPECT_LT(ahVanOverstraeten, Alpha(si, e, false));
}

/// Every medium can be asked to print itself through the base-class
/// interface. A smoke test: what it prints is not pinned, but it must not
/// be empty, and a medium that has not been set up must not crash.
void TestPrint() {
  MediumSilicon si;
  MediumCdTe cdte;
  MediumGaAs gaas;
  MediumGaN gan;
  MediumDiamond diamond;
  std::vector<Medium*> media = {&si, &cdte, &gaas, &gan, &diamond};
  for (auto medium : media) {
    std::stringstream buffer;
    auto old = std::cout.rdbuf(buffer.rdbuf());
    medium->Print();
    std::cout.rdbuf(old);
    const std::string text = buffer.str();
    // The name of the class and of the medium are the minimum.
    if (!EXPECT_TRUE(text.find("::Print:") != std::string::npos) ||
        !EXPECT_TRUE(text.find(medium->GetName()) != std::string::npos)) {
      std::cout << "    " << medium->GetName() << ": " << text << "\n";
    }
  }
}

/// Selecting a model by name: the setters say whether they understood the
/// name, and a name they do not understand leaves the model alone instead
/// of silently falling back to the default -- which, for impact ionisation,
/// is a different gain.
void TestModelNames() {
  MediumSilicon si;
  // The names in the documentation are accepted, in any case and with or
  // without the spaces and dashes.
  EXPECT_TRUE(si.SetImpactIonisationModel("van Overstraeten - de Man"));
  EXPECT_TRUE(si.SetImpactIonisationModel("Okuto-Crowell"));
  EXPECT_TRUE(si.SetImpactIonisationModel("massey"));
  EXPECT_TRUE(si.SetImpactIonisationModel("GRANT"));
  EXPECT_TRUE(si.SetImpactIonisationModel("Massey - Curras - Moll"));
  EXPECT_TRUE(si.SetImpactIonisationModel("van Overstraeten-CurrasMoll"));
  EXPECT_TRUE(si.SetImpactIonisationModel("OkutoCrowellCurrasMoll"));
  EXPECT_TRUE(si.SetLatticeMobilityModel("Sentaurus"));
  EXPECT_TRUE(si.SetLatticeMobilityModel("minimos"));
  EXPECT_TRUE(si.SetHighFieldMobilityModel("Reggiani"));
  EXPECT_TRUE(si.SetHighFieldMobilityModel("canali"));

  // A name that is not a model is refused, and nothing changes.
  EXPECT_TRUE(si.SetImpactIonisationModel("Massey"));
  const double alphaMassey = Alpha(si, 3.e5, true);
  EXPECT_GT(alphaMassey, 0.);
  EXPECT_FALSE(si.SetImpactIonisationModel("Masseyy"));
  EXPECT_NEAR(Alpha(si, 3.e5, true), alphaMassey, 1.e-12 * alphaMassey);

  EXPECT_TRUE(si.SetHighFieldMobilityModel("Canali"));
  const double vCanali = Speed(si, 1.e5, true);
  EXPECT_GT(vCanali, 0.);
  EXPECT_FALSE(si.SetHighFieldMobilityModel("Canali-ish"));
  EXPECT_NEAR(Speed(si, 1.e5, true), vCanali, 1.e-12 * vCanali);

  EXPECT_TRUE(si.SetLatticeMobilityModel("Minimos"));
  const double muMinimos = Speed(si, 1., true);
  EXPECT_GT(muMinimos, 0.);
  EXPECT_FALSE(si.SetLatticeMobilityModel("Minimos 2"));
  EXPECT_NEAR(Speed(si, 1., true), muMinimos, 1.e-12 * muMinimos);

  // Switching to another model does change the answer -- otherwise the
  // checks above would pass whatever the setters did.
  EXPECT_TRUE(si.SetImpactIonisationModel("Okuto"));
  EXPECT_TRUE(std::abs(Alpha(si, 3.e5, true) - alphaMassey) >
              1.e-3 * alphaMassey);

  // The summary runs and says which models are in use.
  si.Print();
}

/// v_th = sqrt(3kT/m*), so it scales as sqrt(T) and the ratio between the
/// two carriers is fixed by their effective masses.
void TestThermalVelocity() {
  MediumSilicon si;
  si.SetTemperature(300.);
  const double ve300 = si.ElectronThermalVelocity();
  const double vh300 = si.HoleThermalVelocity();
  EXPECT_TRUE(ve300 > vh300);
  // Conductivity effective masses 0.2594 (electrons) and 0.39 (holes).
  EXPECT_CLOSE(ve300 / vh300, sqrt(0.39 / 0.2594), 1.e-3);
  si.SetTemperature(1200.);
  EXPECT_CLOSE(si.ElectronThermalVelocity() / ve300, 2., 1.e-6);
}

/// The two trapping models must agree when they describe the same physics:
/// a capture rate N * sigma * v_th is a trapping time 1 / (N sigma v_th).
void TestTrappingModels() {
  constexpr double nt = 5.e15;
  constexpr double xsec = 1.e-15;
  MediumSilicon si;
  si.SetTemperature(280.);
  const double taue = 1. / (nt * xsec * si.ElectronThermalVelocity());
  const double tauh = 1. / (nt * xsec * si.HoleThermalVelocity());

  si.SetTrapCrossSection(xsec, xsec);
  si.SetTrapDensity(nt);
  double etaeXsec = 0., etahXsec = 0.;
  si.ElectronAttachment(0., 0., 1.e4, 0., 0., 0., etaeXsec);
  si.HoleAttachment(0., 0., 1.e4, 0., 0., 0., etahXsec);

  si.SetTrappingTime(taue, tauh);
  double etaeTime = 0., etahTime = 0.;
  si.ElectronAttachment(0., 0., 1.e4, 0., 0., 0., etaeTime);
  si.HoleAttachment(0., 0., 1.e4, 0., 0., 0., etahTime);

  // Both are rates, flagged by a negative sign.
  EXPECT_TRUE(etaeXsec < 0.);
  EXPECT_TRUE(etahXsec < 0.);
  EXPECT_CLOSE(etaeXsec, etaeTime, 1.e-9);
  EXPECT_CLOSE(etahXsec, etahTime, 1.e-9);
}

}  // namespace

int main() {
  std::cout << "Drift direction:\n";
  TestDriftDirection<MediumSilicon>("silicon");
  TestDriftDirection<MediumCdTe>("CdTe");
  TestDriftDirection<MediumGaAs>("GaAs");
  TestDriftDirection<MediumGaN>("GaN");
  TestDriftDirection<MediumDiamond>("diamond");

  std::cout << "Low-field velocity:\n";
  TestLowFieldVelocity<MediumSilicon>("silicon");
  TestLowFieldVelocity<MediumCdTe>("CdTe");
  TestLowFieldVelocity<MediumGaAs>("GaAs");
  TestLowFieldVelocity<MediumGaN>("GaN");
  TestLowFieldVelocity<MediumDiamond>("diamond");
  TestGaAsVelocityModel();
  TestGaNHighFieldTemperature();

  std::cout << "Atomic properties:\n";
  TestAtomicProperties<MediumSilicon>("silicon");
  TestAtomicProperties<MediumCdTe>("CdTe");
  TestAtomicProperties<MediumGaAs>("GaAs");
  TestAtomicProperties<MediumGaN>("GaN");
  TestAtomicProperties<MediumDiamond>("diamond");

  std::cout << "Temperature dependence:\n";
  TestTemperature<MediumSilicon>("silicon");
  TestTemperature<MediumCdTe>("CdTe");
  TestTemperature<MediumGaAs>("GaAs");
  TestTemperature<MediumGaN>("GaN");
  TestTemperature<MediumDiamond>("diamond");

  std::cout << "User-defined mobility:\n";
  const auto unset = [](auto& medium) { medium.UnsetLowFieldMobility(); };
  TestUserMobility<MediumCdTe>("CdTe", unset);
  TestUserMobility<MediumGaAs>("GaAs", unset);
  TestUserMobility<MediumGaN>("GaN", unset);
  TestUserMobility<MediumDiamond>("diamond", unset);
  // Silicon has no UnsetLowFieldMobility; selecting a lattice mobility
  // model is what drops the user value there.
  TestUserMobility<MediumSilicon>("silicon", [](MediumSilicon& si) {
    si.SetLatticeMobilityModelSentaurus();
  });

  std::cout << "Impact ionisation:\n";
  TestTownsend<MediumSilicon>("silicon", true);
  TestTownsend<MediumGaAs>("GaAs", true);
  TestTownsend<MediumGaN>("GaN", true);
  TestTownsend<MediumCdTe>("CdTe", false);
  TestTownsend<MediumDiamond>("diamond", false);

  TestHighFieldVelocity();

  std::cout << "Doping:\n";
  TestGaNConcentration();

  std::cout << "Concurrent queries:\n";
  TestConcurrentQueries();

  std::cout << "Silicon:\n";
  TestEinsteinRelation();
  TestHighFieldMobility();
  TestSaturationVelocity();
  TestDopingDependence();
  TestTemperatureDependence();
  TestImpactIonisation();
  TestCurrasMollParameters();
  TestModelNames();
  TestPrint();
  TestThermalVelocity();
  TestTrappingModels();
  return TEST_SUMMARY("SemiconductorMedia.test");
}
