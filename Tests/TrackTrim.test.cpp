// TrackTrim: clusters generated from a TRIM EXYZ file.
//
// Unlike TrackSrim, which samples a track from a stopping-power table, this
// class replays trajectories that TRIM has already computed: the file gives
// the position and the remaining energy of each ion step by step, and the
// class turns the energy lost between two steps into a cluster of electrons.
// The reference is therefore the file itself -- Examples/Srim/EXYZ.txt, alpha
// particles of 5.4 MeV in silicon -- and the invariants are that the clusters
// follow the imported trajectory, that they account for the energy the ion
// lost along it, and that the number of electrons is that energy over W.

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumSilicon.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackTrim.hh"

using namespace Garfield;

namespace {

/// Kinetic energy of the ions in the file [eV].
constexpr double e0 = 5.4e6;

std::string DataFile() {
  const char* dir = std::getenv("GARFIELD_SRIM_DIR");
  if (!dir) {
    std::cerr << "GARFIELD_SRIM_DIR is not set.\n";
    return "";
  }
  return std::string(dir) + "/EXYZ.txt";
}

/// A slab of silicon, thick enough to contain the range of the ions.
struct Cell {
  Cell() {
    constexpr double d = 100.e-4;
    cmp.SetElectricField(0., 1000., 0.);
    cmp.SetArea(-d, 0., -d, d, d, d);
    cmp.SetMedium(&si);
    sensor.AddComponent(&cmp);
  }
  MediumSilicon si;
  ComponentConstant cmp;
  Sensor sensor;
};

void TestReadFile() {
  std::cout << "Reading the file:\n";
  Cell cell;
  TrackTrim tr(&cell.sensor);
  EXPECT_TRUE(tr.ReadFile(DataFile(), 2, 0));
  // A file that cannot be opened, and one that can but is not an EXYZ file,
  // are both reported by the return value rather than by an exception.
  EXPECT_FALSE(tr.ReadFile("no_such_file.txt", 2, 0));
  const char* dir = std::getenv("GARFIELD_SRIM_DIR");
  EXPECT_FALSE(tr.ReadFile(std::string(dir) + "/trim.C", 2, 0));
}

/// The clusters have to account for the energy the ion lost, and to make one
/// electron per W of it.
void TestTrack() {
  std::cout << "Tracks:\n";
  Cell cell;
  const double w = cell.si.GetW();
  TrackTrim tr(&cell.sensor);
  constexpr std::size_t nIons = 3;
  if (!EXPECT_TRUE(tr.ReadFile(DataFile(), nIons, 0))) return;

  for (std::size_t i = 0; i < nIons; ++i) {
    if (!EXPECT_TRUE(tr.NewTrack(0., 0., 0., 0., 0., 1., 0.))) continue;
    const auto& clusters = tr.GetClusters();
    if (!EXPECT_GT(clusters.size(), std::size_t(10))) continue;
    double ne = 0., de = 0.;
    bool orderOk = true;
    double ekinPrev = 2. * e0;
    for (const auto& c : clusters) {
      ne += c.n;
      de += c.energy;
      // The clusters come in the order they were made, so the ion energy
      // only ever falls. Its depth does not: at the end of its range the ion
      // scatters through large angles and the last few steps of the imported
      // trajectory go backwards, which is why only the energy is checked
      // step by step and the depth only overall.
      if (c.ekin > ekinPrev) orderOk = false;
      ekinPrev = c.ekin;
    }
    const auto& first = clusters.front();
    const auto& last = clusters.back();
    std::cout << "  ion " << i << ": " << clusters.size() << " clusters, "
              << ne << " electrons, " << de << " eV deposited, range "
              << 1.e4 * last.y << " um.\n";
    EXPECT_TRUE(orderOk);
    EXPECT_GT(last.y, first.y);
    // The ion starts with the energy the file says and ends up stopped.
    EXPECT_CLOSE(first.ekin, e0, 0.02);
    EXPECT_LT(last.ekin, 1.e-3 * e0);
    // What it deposits is what it lost, less the part that goes into
    // nuclear recoil rather than into ionisation.
    const double lost = first.ekin - last.ekin;
    EXPECT_LT(de, lost);
    EXPECT_GT(de, 0.9 * lost);
    // One electron per W of deposited energy.
    EXPECT_CLOSE(ne, de / w, 1.e-3);
    // 5.4 MeV alphas stop after some 25 um of silicon.
    EXPECT_GT(1.e4 * last.y, 20.);
    EXPECT_LT(1.e4 * last.y, 35.);
  }
}

/// Every ion in the file is a track of its own, and they are used in turn.
void TestIonsAreDistinct() {
  std::cout << "Ions:\n";
  Cell cell;
  TrackTrim tr(&cell.sensor);
  constexpr std::size_t nIons = 3;
  if (!EXPECT_TRUE(tr.ReadFile(DataFile(), nIons, 0))) return;
  std::vector<double> ranges;
  for (std::size_t i = 0; i < nIons; ++i) {
    if (!tr.NewTrack(0., 0., 0., 0., 0., 1., 0.)) continue;
    ranges.push_back(tr.GetClusters().back().y);
  }
  if (!EXPECT_EQUAL(ranges.size(), nIons)) return;
  // Different ions, so different trajectories.
  bool distinct = true;
  for (std::size_t i = 1; i < ranges.size(); ++i) {
    if (std::abs(ranges[i] - ranges[0]) < 1.e-9) distinct = false;
  }
  EXPECT_TRUE(distinct);

  // Skipping ions gives a different set.
  TrackTrim skipped(&cell.sensor);
  if (!EXPECT_TRUE(skipped.ReadFile(DataFile(), 1, nIons))) return;
  if (!EXPECT_TRUE(skipped.NewTrack(0., 0., 0., 0., 0., 1., 0.))) return;
  EXPECT_TRUE(std::abs(skipped.GetClusters().back().y - ranges[0]) > 1.e-9);
}

/// Limiting the step size splits the imported steps into more clusters
/// without changing what they add up to.
void TestStepSizeLimit() {
  std::cout << "Step size limit:\n";
  Cell cell;
  TrackTrim tr(&cell.sensor);
  if (!EXPECT_TRUE(tr.ReadFile(DataFile(), 1, 0))) return;
  // The steps in the file are about 0.18 um long, so the limit has to be
  // shorter than that to split any of them.
  double nePrev = 0., dePrev = 0.;
  std::size_t ncPrev = 0;
  for (const double dmax : {-1., 5.e-6}) {
    if (dmax > 0.) {
      tr.EnableStepSizeLimit(dmax);
    } else {
      tr.DisableStepSizeLimit();
    }
    if (!EXPECT_TRUE(tr.NewTrack(0., 0., 0., 0., 0., 1., 0.))) return;
    const auto& clusters = tr.GetClusters();
    double ne = 0., de = 0.;
    for (const auto& c : clusters) {
      ne += c.n;
      de += c.energy;
    }
    std::cout << "  limit " << dmax << " cm: " << clusters.size()
              << " clusters, " << ne << " electrons.\n";
    if (ncPrev > 0) {
      EXPECT_GT(clusters.size(), ncPrev);
      // The same track, so the same energy and, to within the fluctuations
      // of how it is split into electrons, the same number of them.
      EXPECT_CLOSE(de, dePrev, 1.e-6);
      EXPECT_CLOSE(ne, nePrev, 1.e-2);
    }
    ncPrev = clusters.size();
    nePrev = ne;
    dePrev = de;
  }
}

}  // namespace

int main() {
  if (DataFile().empty()) return 1;
  RandomEngineRoot engine(4711);
  Random::SetEngine(engine);
  TestReadFile();
  TestTrack();
  TestIonsAreDistinct();
  TestStepSizeLimit();
  return TEST_SUMMARY("TrackTrim.test");
}
