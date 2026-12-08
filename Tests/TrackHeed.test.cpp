// Tests of the Heed interface: ionisation statistics and multiple
// Coulomb scattering.
//
// The ionisation tests are mostly self-consistency checks between the
// tabulated quantities Heed reports (cluster density, stopping power, W)
// and what the sampling actually produces. They need no external reference
// and catch scaling or unit errors. A few absolute values are checked
// against the literature to catch a global error.
//
// The scattering test compares the core of the transverse spread with the
// Highland / Lynch-Dahl formula,
//
//   theta0(x) = (13.6 MeV / beta c p) z sqrt(x/X0)
//               [1 + 0.038 ln(x z^2 / (X0 beta^2))],
//   sigma_y   = theta0 x / sqrt(3),
//
// using the 68.27% quantile of |y| (which is sigma for a Gaussian) rather
// than an RMS: single scattering produces a Rutherford tail, so an RMS is
// dominated by rare large deflections and does not converge.

#include "Garfield/TrackHeed.hh"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

namespace {

constexpr unsigned int seed = 4321;

void Seed() {
  static RandomEngineRoot engine(seed);
  engine.SetSeed(seed);
  Random::SetEngine(engine);
}

/// Radiation length [cm], with the approximation used by Heed.
double RadiationLength(const double z, const double a, const double rho) {
  return 716.4 * a / (z * (z + 1.) * log(287. / sqrt(z))) / rho;
}

/// Moments of the collision spectrum and related tabulated quantities,
/// which need no tracking.
void TestMoments() {
  std::cout << "Tabulated quantities (argon):\n";
  MediumMagboltz gas("ar");
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  TrackHeed track;
  track.SetParticle("muon");

  // Stopping power as a function of beta*gamma: a minimum around 3-4,
  // then the relativistic rise.
  std::vector<double> dedx;
  for (const double bg : {1., 3.5, 100.}) {
    track.SetBetaGamma(bg);
    EXPECT_TRUE(track.Initialise(&gas));
    dedx.push_back(track.GetStoppingPower());
    std::cout << "  betagamma = " << bg << ": dE/dx = " << 1.e-3 * dedx.back()
              << " keV/cm, " << track.GetClusterDensity()
              << " clusters/cm.\n";
  }
  EXPECT_TRUE(dedx[1] < dedx[0]);
  EXPECT_TRUE(dedx[1] < dedx[2]);

  // Absolute values at the minimum, for argon at 20 degrees and 1 atm.
  track.SetBetaGamma(3.5);
  EXPECT_TRUE(track.Initialise(&gas));
  const double n = track.GetClusterDensity();
  const double e = 1.e-3 * track.GetStoppingPower();
  EXPECT_TRUE(n > 15. && n < 40.);
  EXPECT_TRUE(e > 1.5 && e < 4.);
  EXPECT_NEAR(track.GetW(), 26., 5.);
  EXPECT_TRUE(track.GetFanoFactor() > 0. && track.GetFanoFactor() < 1.);
}

/// What the sampling produces must agree with what Heed tabulates.
void TestIonisation() {
  std::cout << "Ionisation statistics (argon, 1 GeV/c muon):\n";
  MediumMagboltz gas("ar");
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  constexpr double width = 1.;
  ComponentConstant cmp;
  cmp.SetArea(0., -10., -10., width, 10., 10.);
  cmp.SetMedium(&gas);
  cmp.SetElectricField(100., 0., 0.);
  Sensor sensor(&cmp);

  TrackHeed track(&sensor);
  track.SetParticle("muon");
  track.SetMomentum(1.e9);
  track.DisableDeltaElectronTransport();
  EXPECT_TRUE(track.Initialise(&gas));

  constexpr int nEvents = 2000;
  Seed();
  long nClusters = 0;
  double sumE = 0.;
  std::vector<double> energies;
  for (int i = 0; i < nEvents; ++i) {
    if (!track.NewTrack(0., 0., 0., 0., 1., 0., 0.)) continue;
    double e = 0.;
    for (const auto& cluster : track.GetClusters()) {
      ++nClusters;
      e += cluster.energy;
    }
    energies.push_back(e);
    sumE += e;
  }
  EXPECT_TRUE(nClusters > 0);
  if (nClusters == 0) return;

  // Cluster density: the number of clusters per unit length must match the
  // tabulated value. The count is Poisson distributed.
  const double density = double(nClusters) / (nEvents * width);
  const double tolerance = 5. / sqrt(double(nClusters));
  std::cout << "  cluster density: " << density << " /cm (tabulated "
            << track.GetClusterDensity() << ").\n";
  EXPECT_CLOSE(density, track.GetClusterDensity(), tolerance);

  // Energy loss. Note that the sampled mean is *not* GetStoppingPower():
  // the latter returns Heed's meanC1, the first moment with an extrapolated
  // tail up to the maximum kinematically allowed transfer, which the
  // sampling on the energy mesh does not reproduce. Measured here: 2.26
  // against 2.79 keV/cm, and stable against the number of events, so the
  // difference is systematic and not a question of statistics.
  std::sort(energies.begin(), energies.end());
  const double median = energies[energies.size() / 2] / width;
  const double dedx = sumE / (nEvents * width);
  std::cout << "  dE/dx: mean " << 1.e-3 * dedx << ", median "
            << 1.e-3 * median << " keV/cm (tabulated "
            << 1.e-3 * track.GetStoppingPower() << ").\n";
  // Most probable loss for 1 cm of argon at NTP, order 1 keV.
  EXPECT_TRUE(median > 800. && median < 2500.);
  // The Landau tail pulls the mean above the median, and the extrapolated
  // tail puts the tabulated value above both.
  EXPECT_TRUE(dedx > median);
  EXPECT_TRUE(dedx < track.GetStoppingPower());

  // Energy per electron produced: the W value. This needs the delta
  // electrons to be transported, otherwise the clusters hold only their
  // primary electrons and the ratio is meaningless.
  track.EnableDeltaElectronTransport();
  Seed();
  long ne = 0;
  double e = 0.;
  for (int i = 0; i < 200; ++i) {
    if (!track.NewTrack(0., 0., 0., 0., 1., 0., 0.)) continue;
    for (const auto& cluster : track.GetClusters()) {
      ne += cluster.electrons.size();
      e += cluster.energy;
    }
  }
  EXPECT_TRUE(ne > 0);
  if (ne == 0) return;
  const double w = e / ne;
  std::cout << "  energy per electron: " << w << " eV (W = " << track.GetW()
            << ").\n";
  // Slightly above W, since energetic delta electrons carry energy out of
  // the slab without producing all of their ionisation inside it.
  EXPECT_CLOSE(w, track.GetW(), 0.25);
}

/// Multiple Coulomb scattering.
void TestScattering() {
  std::cout << "Coulomb scattering (argon, 1 GeV/c muon):\n";
  MediumMagboltz gas("ar");
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  constexpr double width = 12.;
  ComponentConstant cmp;
  cmp.SetArea(0., -1., -1., width, 1., 1.);
  cmp.SetMedium(&gas);
  cmp.SetElectricField(100., 0., 0.);
  Sensor sensor(&cmp);

  TrackHeed track(&sensor);
  track.SetParticle("muon");
  constexpr double mom = 1.e9;
  track.SetMomentum(mom);
  track.DisableDeltaElectronTransport();
  EXPECT_TRUE(track.Initialise(&gas));

  // Without scattering the track must be exactly straight.
  track.EnableCoulombScattering(false);
  Seed();
  double dmax = 0.;
  for (int i = 0; i < 20; ++i) {
    if (!track.NewTrack(0., 0., 0., 0., 1., 0., 0.)) continue;
    for (const auto& cluster : track.GetClusters()) {
      dmax = std::max(dmax, std::abs(cluster.y));
      dmax = std::max(dmax, std::abs(cluster.z));
    }
  }
  std::cout << "  scattering off: max. transverse offset " << dmax << " cm.\n";
  EXPECT_NEAR(dmax, 0., 1.e-12);

  // With scattering, compare the core of the transverse distribution with
  // Lynch-Dahl at the depth actually sampled.
  track.EnableCoulombScattering(true);
  Seed();
  constexpr int nEvents = 400;
  std::vector<double> offsets;
  double sumX = 0.;
  long nX = 0;
  for (int i = 0; i < nEvents; ++i) {
    if (!track.NewTrack(0., 0., 0., 0., 1., 0., 0.)) continue;
    // Use the last cluster of the track, i.e. the largest depth.
    const auto& clusters = track.GetClusters();
    if (clusters.empty()) continue;
    const auto& last = clusters.back();
    offsets.push_back(last.y);
    offsets.push_back(last.z);
    sumX += last.x;
    ++nX;
  }
  EXPECT_TRUE(nX > 0);
  if (nX == 0) return;
  const double x = sumX / nX;

  for (auto& v : offsets) v = std::abs(v);
  std::sort(offsets.begin(), offsets.end());
  const double core = offsets[size_t(0.6827 * offsets.size())];

  constexpr double mass = 105.6583745e6;
  const double beta = mom / sqrt(mom * mom + mass * mass);
  const double betacp = 1.e-6 * beta * mom;
  const double x0 = RadiationLength(18., 39.948, gas.GetMassDensity());
  const double theta0 = (13.6 / betacp) * sqrt(x / x0) *
                        (1. + 0.038 * log(x / (x0 * beta * beta)));
  const double predicted = theta0 * x / sqrt(3.);
  std::cout << "  at x = " << x << " cm (" << x / x0
            << " X0): core = " << 1.e4 * core << " um (Lynch-Dahl "
            << 1.e4 * predicted << " um).\n";
  // Lynch-Dahl is quoted to 11%; the quantile has a few % statistical
  // error, and the slab is at the lower end of the validated range.
  EXPECT_CLOSE(core, predicted, 0.3);
}

}  // namespace

int main() {
  TestMoments();
  TestIonisation();
  TestScattering();
  return TEST_SUMMARY("TrackHeed.test");
}
