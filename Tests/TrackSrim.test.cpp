// TrackSrim: clusters generated from a SRIM stopping-power table.
//
// The reference is the table itself, read from Examples/Srim: an alpha of
// 1.47 MeV in argon at atmospheric pressure. What can be checked without
// re-implementing the model is that the track stops where the table says it
// should, that the energy it deposits is the energy it started with less the
// part that goes into nuclear recoil, and that the number of electrons is
// that energy divided by the W value of the gas.

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackSrim.hh"

using namespace Garfield;

namespace {

/// Kinetic energy of the alpha [eV].
constexpr double e0 = 1.47e6;

/// Projected range at 1.47 MeV, interpolated between the two rows of
/// Alpha_in_Ar.txt that bracket it (1.40 MeV: 7.43 mm, 1.50 MeV: 7.97 mm).
constexpr double range = 0.781;

std::string DataDir() {
  const char* dir = std::getenv("GARFIELD_SRIM_DIR");
  if (!dir) {
    std::cerr << "GARFIELD_SRIM_DIR is not set.\n";
    return "";
  }
  return std::string(dir) + "/";
}

/// A box of argon with a uniform field, long enough for the alpha to stop.
struct Cell {
  Cell() {
    gas.SetComposition("ar", 100.);
    gas.SetPressure(760.);
    gas.SetTemperature(293.15);
    cmp.SetArea(0., -5., -5., 1.5, 5., 5.);
    cmp.SetMedium(&gas);
    cmp.SetElectricField(1000., 0., 0.);
    sensor.AddComponent(&cmp);
  }
  MediumMagboltz gas;
  ComponentConstant cmp;
  Sensor sensor;
};

/// The table has to be read before anything can be asked of the class, and a
/// file that is not a SRIM table must be refused rather than half-read.
void TestReadFile() {
  std::cout << "Reading the table:\n";
  Cell cell;
  TrackSrim tr(&cell.sensor);
  EXPECT_TRUE(tr.ReadFile(DataDir() + "Alpha_in_Ar.txt"));
  EXPECT_FALSE(tr.ReadFile(DataDir() + "no_such_file.txt"));
  // A file that exists but is not a SRIM table.
  TrackSrim tr2(&cell.sensor);
  EXPECT_FALSE(tr2.ReadFile(DataDir() + "srim.C"));
}

/// Range, energy balance and number of electrons.
void TestTrack() {
  std::cout << "Tracks:\n";
  Cell cell;
  const double w = cell.gas.GetW();
  TrackSrim tr(&cell.sensor);
  if (!EXPECT_TRUE(tr.ReadFile(DataDir() + "Alpha_in_Ar.txt"))) return;
  tr.SetKineticEnergy(e0);
  tr.SetTargetClusterSize(500);

  constexpr std::size_t nTracks = 20;
  double sumX = 0., sumN = 0., sumE = 0.;
  std::size_t n = 0;
  bool orderOk = true, sizeOk = true;
  for (std::size_t i = 0; i < nTracks; ++i) {
    if (!EXPECT_TRUE(tr.NewTrack(0., 0., 0., 0., 1., 0., 0.))) continue;
    const auto& clusters = tr.GetClusters();
    if (!EXPECT_GT(clusters.size(), std::size_t(1))) continue;
    double ne = 0., de = 0.;
    double xPrev = -1., ekinPrev = 2. * e0;
    for (const auto& c : clusters) {
      ne += c.n;
      de += c.energy;
      // The clusters come in the order they were made: the ion advances and
      // loses energy as it goes.
      if (c.x < xPrev) orderOk = false;
      if (c.kinetic > ekinPrev) orderOk = false;
      xPrev = c.x;
      ekinPrev = c.kinetic;
      if (c.n <= 0 || c.energy <= 0.) sizeOk = false;
    }
    // The ion energy is reported in eV, like the energy of the cluster:
    // the first cluster is made when the ion has lost almost nothing yet.
    if (clusters.front().kinetic > e0 ||
        clusters.front().kinetic < 0.9 * e0) {
      orderOk = false;
    }
    sumX += clusters.back().x;
    sumN += ne;
    sumE += de;
    ++n;
  }
  if (!EXPECT_GT(n, std::size_t(0))) return;
  EXPECT_TRUE(orderOk);
  EXPECT_TRUE(sizeOk);

  const double meanX = sumX / n;
  const double meanN = sumN / n;
  const double meanE = sumE / n;
  std::cout << "  mean end point " << meanX << " cm (table: " << range
            << " cm).\n"
            << "  mean deposit " << meanE << " eV of " << e0 << " eV.\n"
            << "  mean " << meanN << " electrons, deposit / W = " << meanE / w
            << ".\n";

  // Stops where the table says it should. Straggling and the interpolation
  // of the table leave a few per cent.
  EXPECT_CLOSE(meanX, range, 0.05);
  // Deposits what it brought, less the part that goes into nuclear recoil
  // (a fraction of a per cent for an alpha at this energy).
  EXPECT_LT(meanE, e0);
  EXPECT_GT(meanE, 0.98 * e0);
  // Every eV of electronic energy loss makes one electron per W.
  EXPECT_CLOSE(meanN, meanE / w, 1.e-3);
}

/// Asking for larger clusters gives fewer of them, with the same total.
void TestClusterSize() {
  std::cout << "Cluster size:\n";
  Cell cell;
  TrackSrim tr(&cell.sensor);
  if (!EXPECT_TRUE(tr.ReadFile(DataDir() + "Alpha_in_Ar.txt"))) return;
  tr.SetKineticEnergy(e0);
  double nPrev = 0.;
  for (const int size : {100, 500, 2000}) {
    tr.SetTargetClusterSize(size);
    double ne = 0.;
    std::size_t nc = 0;
    constexpr std::size_t nTracks = 5;
    for (std::size_t i = 0; i < nTracks; ++i) {
      if (!tr.NewTrack(0., 0., 0., 0., 1., 0., 0.)) continue;
      nc += tr.GetClusters().size();
      for (const auto& c : tr.GetClusters()) ne += c.n;
    }
    const double nPerCluster = ne / nc;
    std::cout << "  target " << size << ": " << nPerCluster
              << " electrons per cluster.\n";
    // Not exact -- the last cluster is whatever is left -- but the size
    // asked for has to be what comes out.
    EXPECT_CLOSE(nPerCluster, size, 0.2);
    EXPECT_GT(ne, 0.);
    if (nPrev > 0.) EXPECT_CLOSE(ne / nTracks, nPrev, 0.05);
    nPrev = ne / nTracks;
  }
}

/// Switching off the transverse straggling must keep the ion on the axis.
void TestStraggling() {
  std::cout << "Straggling:\n";
  Cell cell;
  TrackSrim tr(&cell.sensor);
  if (!EXPECT_TRUE(tr.ReadFile(DataDir() + "Alpha_in_Ar.txt"))) return;
  tr.SetKineticEnergy(e0);
  tr.SetTargetClusterSize(500);
  for (const bool on : {false, true}) {
    tr.EnableTransverseStraggling(on);
    double sumR2 = 0.;
    std::size_t n = 0;
    for (std::size_t i = 0; i < 10; ++i) {
      if (!tr.NewTrack(0., 0., 0., 0., 1., 0., 0.)) continue;
      const auto& last = tr.GetClusters().back();
      sumR2 += last.y * last.y + last.z * last.z;
      ++n;
    }
    if (!EXPECT_GT(n, std::size_t(0))) return;
    const double rms = sqrt(sumR2 / n);
    std::cout << "  transverse straggling " << (on ? "on " : "off")
              << ": rms lateral displacement " << rms << " cm.\n";
    if (on) {
      EXPECT_GT(rms, 1.e-3);
    } else {
      EXPECT_NEAR(rms, 0., 1.e-12);
    }
  }
}

}  // namespace

int main() {
  if (DataDir().empty()) return 1;
  RandomEngineRoot engine(4711);
  Random::SetEngine(engine);
  TestReadFile();
  TestTrack();
  TestClusterSize();
  TestStraggling();
  return TEST_SUMMARY("TrackSrim.test");
}
