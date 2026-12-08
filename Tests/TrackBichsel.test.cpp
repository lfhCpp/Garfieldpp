// Tests of the Bichsel model for silicon.
//
// TrackBichsel computes the differential cross-section for energy transfers
// from scratch, from the optical data in heps.tab and the generalised
// oscillator strengths in macom.tab / emerc.tab. Everything here is pinned
// against numbers Hans Bichsel published or supplied, so that a change in the
// calculation shows up immediately:
//
//  - the moments M0 (inverse mean free path) and M1 (stopping power), against
//    the tables that Bichsel provided and that earlier versions of this class
//    carried hardcoded;
//  - the sampled energy-loss spectrum, against the cumulative distributions in
//    Data/SiM0invw.inv, a table Bichsel supplied for ten values of beta*gamma.
//
// Bichsel's reference calculations were done for PIONS (his COV.SPE header
// carries the pion mass, 139.578 MeV); the maximum energy transfer, and hence
// the tail of the spectrum and the stopping power, depend on the projectile
// mass, so the comparisons below use pions too.
//
// Note that the energy grid is anchored such that the silicon K edge at
// 1839 eV falls on a bin boundary, an integer number of octaves above the
// first bin. That places the first bin at 1839/2^10 = 1.7959 eV, which is the
// grid on which the three input tables are tabulated. Getting this wrong
// shifts the whole spectrum, which is what the checks here are mainly meant
// to catch.

#include "Garfield/TrackBichsel.hh"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumSilicon.hh"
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

/// The moments of the collision spectrum, which need no tracking.
/// Reference values supplied by Bichsel, in 1/cm and eV/cm.
void TestMoments() {
  std::cout << "Moments of the collision spectrum (silicon, pion):\n";
  TrackBichsel track;
  track.SetParticle("pion");

  // Bichsel tabulated in half-decade steps; use the exact values, not the
  // rounded labels. At the low end the mean free path goes as 1/beta^2, so
  // 0.316 instead of 10^-0.5 is already worth 0.15%.
  constexpr size_t nPoints = 6;
  constexpr std::array<double, nPoints> bgs = {0.3162278, 1.,   3.1622777,
                                               10.,       100., 1000.};
  constexpr std::array<double, nPoints> imfps = {30.32496, 6.72876, 4.05090,
                                                 3.84226,  3.84249, 3.84313};
  constexpr std::array<double, nPoints> dedxs = {2443.718, 578.2885, 385.29,
                                                416.9086, 503.7713, 559.8882};

  std::vector<double> dedx;
  for (size_t i = 0; i < nPoints; ++i) {
    track.SetBetaGamma(bgs[i]);
    const double n = track.GetClusterDensity();
    const double e = track.GetStoppingPower();
    dedx.push_back(e);
    std::printf("  betagamma = %8.3f: %9.1f clusters/cm, dE/dx = %8.1f keV/cm",
                bgs[i], n, 1.e-3 * e);
    std::printf("   (Bichsel: %9.1f, %8.1f)\n", 1.e4 * imfps[i],
                10. * dedxs[i]);
    // The reference values are quoted to six digits; allow a little more than
    // that for the interpolation of the physical constants.
    EXPECT_CLOSE(n, 1.e4 * imfps[i], 1.e-3);
    EXPECT_CLOSE(e, 1.e4 * dedxs[i], 2.e-3);
  }

  // Shape: a minimum near beta*gamma of 3-4, then the relativistic rise. The
  // rise comes entirely from energy transfers above the tabulated grid, so
  // this also guards the residual term that supplies them.
  EXPECT_TRUE(dedx[2] < dedx[1]);
  EXPECT_TRUE(dedx[2] < dedx[3]);
  EXPECT_TRUE(dedx[3] < dedx[4]);
  EXPECT_TRUE(dedx[4] < dedx[5]);

  // Around four collisions per micron at the minimum, the number usually
  // quoted for silicon, and a mean loss close to the PDG value of
  // 1.664 MeV cm2/g x 2.329 g/cm3 = 3.88 MeV/cm.
  track.SetBetaGamma(3.162);
  EXPECT_NEAR(1.e-4 * track.GetClusterDensity(), 4., 0.5);
  EXPECT_NEAR(1.e-6 * track.GetStoppingPower(), 3.88, 0.2);
}

/// The sampled spectrum, against the cumulative distribution that Bichsel
/// tabulated in Data/SiM0invw.inv for beta*gamma = 3.16228 (the column is
/// reproduced here so that the test does not depend on the file).
void TestSpectrum() {
  std::cout << "Sampled energy-loss spectrum (silicon, pion, bg = 3.16228):\n";
  MediumSilicon si;
  constexpr double width = 50.e-4;
  ComponentConstant cmp;
  cmp.SetArea(0., -1., -1., width, 1., 1.);
  cmp.SetMedium(&si);
  cmp.SetElectricField(100., 0., 0.);
  Sensor sensor(&cmp);

  TrackBichsel track(&sensor);
  track.SetParticle("pion");
  track.SetBetaGamma(3.16228);

  constexpr int nEvents = 1000;
  Seed();
  std::vector<double> energies;
  for (int i = 0; i < nEvents; ++i) {
    if (!track.NewTrack(0., 0., 0., 0., 1., 0., 0.)) continue;
    for (const auto& cluster : track.GetClusters()) {
      energies.push_back(cluster.energy);
    }
  }
  const size_t nClusters = energies.size();
  EXPECT_TRUE(nClusters > 0);
  if (nClusters == 0) return;

  // Number of collisions per unit length, which must match M0.
  const double density = double(nClusters) / (nEvents * width);
  std::printf("  %zu clusters, density %9.1f /cm (M0 = %9.1f).\n", nClusters,
              density, track.GetClusterDensity());
  EXPECT_CLOSE(density, track.GetClusterDensity(), 5. / sqrt(double(nClusters)));

  // Quantiles of the single-collision spectrum. Rather than comparing energies
  // at fixed probability, compare the probability at fixed energy: the CDF is
  // very steep between the plasmon peak and the tail, so an energy quantile
  // there is far more sensitive to statistics than the probability is.
  // The fraction below a given energy is binomial, hence the tolerance.
  std::sort(energies.begin(), energies.end());
  constexpr size_t nQuantiles = 7;
  constexpr std::array<double, nQuantiles> probabilities = {
      0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99};
  constexpr std::array<double, nQuantiles> reference = {
      13.285, 15.736, 17.658, 24.239, 150.48, 238.47, 705.86};
  std::printf("  %10s %14s %14s %10s\n", "cum.prob", "reference[eV]",
              "sampled[eV]", "fraction");
  for (size_t i = 0; i < nQuantiles; ++i) {
    const double p = probabilities[i];
    const auto it =
        std::lower_bound(energies.cbegin(), energies.cend(), reference[i]);
    const double fraction = double(it - energies.cbegin()) / nClusters;
    const double sampled = energies[size_t(p * nClusters)];
    std::printf("  %10.2f %14.2f %14.2f %10.4f\n", p, reference[i], sampled,
                fraction);
    EXPECT_NEAR(fraction, p, 5. * sqrt(p * (1. - p) / nClusters));
  }

  // The median energy is the sharpest single statistic available here: the
  // spectrum is dense around the plasmon peak (a quarter of all collisions
  // fall between 15.7 and 17.7 eV), so the sampling error on the median is
  // only about 0.05%. It pins the absolute energy scale in eV.
  //
  // What no check on the sampled spectrum can see is a defect confined to the
  // inside of one energy bin: the cumulative distribution is inverted linearly
  // within a bin, so an error there redistributes samples over a 1.1% interval
  // and leaves everything measured here unchanged. Checking that would mean
  // inspecting the distribution itself, not the tracks it generates.
  const double median = energies[nClusters / 2];
  std::printf("  median: %8.3f eV (Bichsel %8.3f).\n", median, reference[2]);
  EXPECT_CLOSE(median, reference[2], 3.e-3);
}

/// The secondaries of an ionising collision: the electron ejected from the
/// sampled subshell, and the Auger electrons and fluorescence photons from the
/// relaxation of the hole it leaves behind.
///
/// The sharpest check available is energy conservation. Everything the
/// projectile transfers ends up either as kinetic energy of an electron, as a
/// photon, or as the binding energy of a hole left in the valence band. So the
/// transfer minus the sum of the secondaries must be an exact multiple of the
/// band gap - one per residual hole - and nothing else. That is an identity,
/// not a statistical statement, and almost any error in the cascade breaks it.
void TestSecondaries() {
  std::cout << "Secondaries (silicon, pion, bg = 3.16228):\n";
  MediumSilicon si;
  constexpr double width = 50.e-4;
  ComponentConstant cmp;
  cmp.SetArea(0., -1., -1., width, 1., 1.);
  cmp.SetMedium(&si);
  cmp.SetElectricField(100., 0., 0.);
  Sensor sensor(&cmp);

  constexpr double bg = 3.16228;
  TrackBichsel track(&sensor);
  track.SetParticle("pion");
  track.SetBetaGamma(bg);

  // Silicon subshells, as tabulated in the implementation.
  constexpr double gap = 1.12;
  constexpr std::array<double, 5> binding = {1839., 149.7, 99.8, 99.2, gap};
  // Maximum energy transfer to a free electron, needed for the emission angle.
  constexpr double mass = 139.57018e6;
  const double gamma = sqrt(bg * bg + 1.);
  const double rm = ElectronMass / mass;
  const double emax =
      2 * ElectronMass * bg * bg / (1. + 2 * gamma * rm + rm * rm);

  constexpr int nEvents = 1000;
  Seed();
  std::array<long, 5> shellCount = {0, 0, 0, 0, 0};
  long nClusters = 0, nUnassigned = 0, nKphotons = 0;
  // Worst violations, accumulated so that a single check reports each.
  double maxHoleError = 0., maxNormError = 0., maxAngleError = 0.;
  double minHoles = 1.e3, maxHoles = 0.;
  long nBelowThreshold = 0;
  double maxKphotonError = 0.;
  // Mean cosine of the emission angle in two energy ranges.
  double sumCosSoft = 0., sumCosHard = 0.;
  long nSoft = 0, nHard = 0;

  for (int i = 0; i < nEvents; ++i) {
    if (!track.NewTrack(0., 0., 0., 0., 1., 0., 0.)) continue;
    for (const auto& cluster : track.GetClusters()) {
      ++nClusters;
      if (cluster.shell < 0) {
        ++nUnassigned;
        continue;
      }
      shellCount[cluster.shell] += 1;
      // The transfer must be above the threshold of the shell it ionised.
      if (cluster.energy <= binding[cluster.shell]) ++nBelowThreshold;
      // Energy balance.
      double sum = 0.;
      for (const auto& e : cluster.electrons) sum += e.e;
      for (const auto& p : cluster.photons) sum += p.e;
      const double holes = (cluster.energy - sum) / gap;
      maxHoleError = std::max(maxHoleError, std::abs(holes - std::round(holes)));
      minHoles = std::min(minHoles, holes);
      maxHoles = std::max(maxHoles, holes);
      // Directions must be unit vectors, and secondaries must start at the
      // point of the collision.
      for (const auto& e : cluster.electrons) {
        const double n = sqrt(e.dx * e.dx + e.dy * e.dy + e.dz * e.dz);
        maxNormError = std::max(maxNormError, std::abs(n - 1.));
        maxNormError = std::max(maxNormError, std::abs(e.x - cluster.x));
      }
      for (const auto& p : cluster.photons) {
        const double n = sqrt(p.dx * p.dx + p.dy * p.dy + p.dz * p.dz);
        maxNormError = std::max(maxNormError, std::abs(n - 1.));
        // A photon above 1 keV can only be the K-alpha line.
        if (p.e > 1000.) {
          ++nKphotons;
          maxKphotonError =
              std::max(maxKphotonError, std::abs(p.e - (binding[0] - binding[3])));
        }
      }
      // Emission angle of the ejected electron, against the kinematics of a
      // collision with a free electron at rest.
      if (cluster.electrons.empty()) continue;
      const auto& e = cluster.electrons.front();
      if (e.e <= 0.) continue;
      const double cosSq = (e.e / emax) * ((emax + 2 * ElectronMass) /
                                           (e.e + 2 * ElectronMass));
      maxAngleError = std::max(maxAngleError, std::abs(e.dx * e.dx - cosSq));
      if (e.e < 100.) {
        sumCosSoft += e.dx;
        ++nSoft;
      } else if (e.e > 1000.) {
        sumCosHard += e.dx;
        ++nHard;
      }
    }
  }
  EXPECT_TRUE(nClusters > 0);
  if (nClusters == 0) return;

  std::printf("  %ld clusters", nClusters);
  const char* names[5] = {"K", "L1", "L2", "L3", "valence"};
  for (size_t i = 0; i < 5; ++i) {
    std::printf(", %s %.3f%%", names[i], 100. * shellCount[i] / nClusters);
  }
  std::printf("\n");

  // Every transfer above the band gap must be assigned to a subshell.
  EXPECT_EQUAL(nUnassigned, 0L);

  // Energy conservation, the identity described above.
  std::printf("  residual holes per collision: %.3f to %.3f, largest"
              " deviation from an integer %.3g\n", minHoles, maxHoles,
              maxHoleError);
  EXPECT_NEAR(maxHoleError, 0., 1.e-9);
  // One hole for a valence ionisation, up to four after a K-shell cascade.
  EXPECT_TRUE(minHoles > 0.5 && maxHoles < 4.5);

  // No shell can be ionised below its binding energy.
  EXPECT_EQUAL(nBelowThreshold, 0L);
  // Directions are unit vectors and secondaries start at the collision.
  EXPECT_NEAR(maxNormError, 0., 1.e-12);

  // Branching. The subshells share the collision in proportion to their
  // occupancy, so L3 (four electrons) must take twice as many as L2 (two),
  // their thresholds being equal to within 0.6 eV.
  EXPECT_TRUE(shellCount[2] > 0 && shellCount[3] > 0);
  if (shellCount[2] > 0 && shellCount[3] > 0) {
    const double ratio = double(shellCount[2]) / double(shellCount[3]);
    const double sigma =
        ratio * sqrt(1. / shellCount[2] + 1. / shellCount[3]);
    std::printf("  L2/L3 = %.4f +- %.4f (occupancy ratio 2/4 = 0.5)\n", ratio,
                sigma);
    EXPECT_NEAR(ratio, 0.5, 5. * sigma);
  }
  // The valence band holds four of the fourteen electrons but has by far the
  // lowest threshold, so it takes the overwhelming majority of the collisions.
  EXPECT_TRUE(shellCount[4] > 0.8 * nClusters);

  // The emission angle follows the free-electron kinematics exactly.
  std::printf("  largest deviation of cos^2(theta) from the kinematics:"
              " %.3g\n", maxAngleError);
  EXPECT_NEAR(maxAngleError, 0., 1.e-9);
  // Energetic delta electrons go forward, soft ones sideways.
  EXPECT_TRUE(nSoft > 0 && nHard > 0);
  if (nSoft > 0 && nHard > 0) {
    const double cosSoft = sumCosSoft / nSoft;
    const double cosHard = sumCosHard / nHard;
    std::printf("  mean cos(theta): %.4f below 100 eV, %.4f above 1 keV\n",
                cosSoft, cosHard);
    EXPECT_TRUE(cosHard > cosSoft);
  }

  // K-shell fluorescence: the only line above 1 keV is K-alpha, at
  // 1839 - 99.2 = 1739.8 eV. Its energy is pinned by any single photon, but
  // the 5% yield is not testable here - only about six are expected out of a
  // hundred-odd K-shell ionisations. The check that at least one appears is
  // therefore weak (it would miss a yield that is wrong but non-zero) and
  // exists to catch the radiative branch being lost altogether. Note that the
  // cascade as a whole is covered far more sharply by the energy balance
  // above: reaching four residual holes requires a full K Auger cascade.
  std::printf("  %ld K-alpha photons, largest deviation from 1739.8 eV:"
              " %.3g\n", nKphotons, maxKphotonError);
  EXPECT_TRUE(shellCount[0] > 0);
  EXPECT_TRUE(nKphotons > 0);
  EXPECT_NEAR(maxKphotonError, 0., 1.e-9);

  // Switching the secondaries off must leave the energy deposit alone.
  track.EnableSecondaries(false);
  Seed();
  long nWithout = 0;
  bool empty = true;
  for (int i = 0; i < 20; ++i) {
    if (!track.NewTrack(0., 0., 0., 0., 1., 0., 0.)) continue;
    for (const auto& cluster : track.GetClusters()) {
      ++nWithout;
      if (!cluster.electrons.empty() || !cluster.photons.empty()) empty = false;
    }
  }
  EXPECT_TRUE(nWithout > 0);
  EXPECT_TRUE(empty);
}

}  // namespace

int main() {
  TestMoments();
  TestSpectrum();
  TestSecondaries();
  return TEST_SUMMARY("TrackBichsel.test");
}
