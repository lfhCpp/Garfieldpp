// Swarm parameters from microscopic tracking, against the tables.
//
// Garfield uses the Magboltz cross-sections in two ways: AvalancheMicroscopic
// follows a single electron through its collisions, while a gas file holds
// the swarm parameters that the Magboltz solver derives from the same
// cross-sections. The two must agree. Comparing them is the strongest check
// there is on the microscopic tracking, but it needs statistics, which is why
// this test runs nightly; AvalancheMicroscopic.test covers what can be
// checked quickly.
//
// The reference is Examples/GasFile/ar_80_co2_20_0T.gas (and its companion
// at 2 T), which CMake points GARFIELD_GASFILE_DIR at.

#include "Garfield/AvalancheMicroscopic.hh"

#include <cmath>
#include <iostream>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "MagboltzGas.hh"

using namespace Garfield;

namespace {

/// Mean displacement of an electron swarm at a given time, and its error.
struct Displacement {
  std::array<double, 3> mean = {0., 0., 0.};
  std::array<double, 3> err = {0., 0., 0.};
  int n = 0;
};

/// Track electrons in a uniform field (and magnetic field) until the end of
/// the time window and average their displacement.
Displacement Swarm(Medium* gas, const double efield,
                   const std::array<double, 3>& bfield, const double tEnd,
                   const int nEvents) {
  Displacement result;
  ComponentConstant cmp;
  cmp.SetMedium(gas);
  // Large enough that no electron reaches a boundary.
  cmp.SetArea(-5., -5., -5., 5., 5., 5.);
  cmp.SetElectricField(0., 0., -efield);
  const bool magnetic =
      bfield[0] != 0. || bfield[1] != 0. || bfield[2] != 0.;
  if (magnetic) cmp.SetMagneticField(bfield[0], bfield[1], bfield[2]);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  AvalancheMicroscopic aval(&sensor);
  if (magnetic) aval.EnableMagneticField();
  aval.SetTimeWindow(0., tEnd);

  std::array<double, 3> sum = {0., 0., 0.};
  std::array<double, 3> sum2 = {0., 0., 0.};
  for (int i = 0; i < nEvents; ++i) {
    aval.DriftElectron(0., 0., 0., 0., 0.1);
    for (const auto& electron : aval.GetElectrons()) {
      if (electron.status != StatusOutsideTimeWindow) continue;
      const auto& p0 = electron.path.front();
      const auto& p1 = electron.path.back();
      const std::array<double, 3> d = {p1.x - p0.x, p1.y - p0.y, p1.z - p0.z};
      for (std::size_t j = 0; j < 3; ++j) {
        sum[j] += d[j];
        sum2[j] += d[j] * d[j];
      }
      ++result.n;
    }
  }
  if (result.n < 2) return result;
  for (std::size_t j = 0; j < 3; ++j) {
    result.mean[j] = sum[j] / result.n;
    const double var = std::max(0., sum2[j] / result.n -
                                        result.mean[j] * result.mean[j]);
    result.err[j] = sqrt(var / result.n);
  }
  return result;
}

/// Drift velocity from the displacement at two times. The difference
/// cancels the start-up transient, which biases the ratio z / t low.
void DriftVelocity(Medium* gas, const double efield,
                   const std::array<double, 3>& bfield, const int nEvents,
                   std::array<double, 3>& v, std::array<double, 3>& verr) {
  const double t1 = 20.;
  const double t2 = 60.;
  const auto d1 = Swarm(gas, efield, bfield, t1, nEvents);
  const auto d2 = Swarm(gas, efield, bfield, t2, nEvents);
  for (std::size_t j = 0; j < 3; ++j) {
    v[j] = (d2.mean[j] - d1.mean[j]) / (t2 - t1);
    verr[j] = sqrt(d1.err[j] * d1.err[j] + d2.err[j] * d2.err[j]) / (t2 - t1);
  }
}

/// The drift velocity from the tracking must be the one in the table.
void TestDriftVelocity(MediumMagboltz& table, Medium* gas) {
  const double efield = Testing::NearestField(table, 1600.);
  double vxRef = 0., vyRef = 0., vzRef = 0.;
  if (!EXPECT_TRUE(table.ElectronVelocity(0., 0., -efield, 0., 0., 0., vxRef,
                                          vyRef, vzRef))) {
    return;
  }
  std::array<double, 3> v, verr;
  DriftVelocity(gas, efield, {0., 0., 0.}, 100, v, verr);
  std::cout << "Drift velocity at " << efield << " V/cm: " << v[2] << " +/- "
            << verr[2] << " cm/ns (table: " << std::abs(vzRef) << ").\n";
  EXPECT_NEAR(v[2], std::abs(vzRef), 5. * verr[2]);
  // The statistics have to be good enough for the comparison to bite.
  EXPECT_LT(5. * verr[2], 0.05 * std::abs(vzRef));
  // There is no transverse drift without a magnetic field.
  EXPECT_NEAR(v[0], 0., 5. * verr[0]);
  EXPECT_NEAR(v[1], 0., 5. * verr[1]);
}

/// The Townsend and attachment coefficients, from the collisions of single
/// electrons. Counting ionising and attaching collisions along a long track
/// measures the coefficients directly, which is a cleaner comparison than
/// the growth of an avalanche: at this field the ionisation mean free path
/// is of the order of a hundred micrometres, so an avalanche over a
/// realistic gap spends a good part of it building up to equilibrium, and
/// its mean size is not exp(alpha_eff d) at all. The first stretch of each
/// track is skipped here for the same reason: the electron starts at rest
/// and needs a few collisions to reach the equilibrium energy.
void TestTownsend(MediumMagboltz& table, Medium* gas) {
  const double efield = Testing::NearestField(table, 25000.);
  double alpha = 0., eta = 0.;
  if (!EXPECT_TRUE(table.ElectronTownsend(0., 0., -efield, 0., 0., 0.,
                                          alpha))) {
    return;
  }
  if (!EXPECT_TRUE(table.ElectronAttachment(0., 0., -efield, 0., 0., 0.,
                                            eta))) {
    return;
  }

  // Skip the first 300 um of each track, several ionisation mean free
  // paths, so that what is counted is the equilibrium rate.
  constexpr double zCut = 300.e-4;
  ComponentConstant cmp;
  cmp.SetMedium(gas);
  cmp.SetArea(-1., -1., -1., 1., 1., 1.);
  cmp.SetElectricField(0., 0., -efield);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  AvalancheMicroscopic aval(&sensor);
  // Secondary electrons are not transported by DriftElectron, so what is
  // counted is the ionisation rate of one electron, not an avalanche.
  aval.SetTimeWindow(0., 300.);

  int nIonisation = 0, nAttachment = 0;
  aval.SetUserHandleIonisation([&nIonisation, zCut](double, double, double z,
                                                    double, int, int,
                                                    Medium*) {
    if (z > zCut) ++nIonisation;
  });
  aval.SetUserHandleAttachment([&nAttachment, zCut](double, double, double z,
                                                    double, int, int,
                                                    Medium*) {
    if (z > zCut) ++nAttachment;
  });

  constexpr int nEvents = 40;
  double path = 0.;
  for (int i = 0; i < nEvents; ++i) {
    aval.DriftElectron(0., 0., 0., 0., 0.1);
    for (const auto& electron : aval.GetElectrons()) {
      const double z1 = electron.path.back().z;
      if (z1 > zCut) path += z1 - zCut;
    }
  }
  if (!EXPECT_GT(path, 1.)) return;
  const double measuredAlpha = nIonisation / path;
  const double measuredEta = nAttachment / path;
  // The counts fluctuate like the number of collisions of each kind.
  const double errAlpha = sqrt(double(nIonisation)) / path;
  const double errEta = sqrt(double(std::max(nAttachment, 1))) / path;
  std::cout << "Townsend coefficient at " << efield << " V/cm: "
            << measuredAlpha << " +/- " << errAlpha << " /cm (table: "
            << alpha << ").\n";
  std::cout << "Attachment coefficient: " << measuredEta << " +/- " << errEta
            << " /cm (table: " << eta << ").\n";
  std::cout << "  (" << nIonisation << " ionising and " << nAttachment
            << " attaching collisions over " << path << " cm)\n";
  EXPECT_NEAR(measuredAlpha, alpha, 5. * errAlpha);
  EXPECT_NEAR(measuredEta, eta, 5. * errEta);
  // The statistics have to be good enough for the comparison to bite.
  EXPECT_LT(5. * errAlpha, 0.2 * alpha);
}

/// With a magnetic field perpendicular to the electric one, the drift is
/// slower and no longer along the field. Both effects are in the table of
/// the companion gas file.
void TestMagneticField(MediumMagboltz& table, MediumMagboltz& table0,
                       Medium* gas) {
  std::vector<double> efields, bfields, angles;
  table.GetFieldGrid(efields, bfields, angles);
  if (!EXPECT_EQUAL(bfields.size(), std::size_t(1))) return;
  const double b = bfields[0];
  std::cout << "Magnetic field of the table: " << b << " T.\n";
  if (!EXPECT_GT(b, 0.)) return;

  const double efield = Testing::NearestField(table, 1600.);
  // The field is along -z and the magnetic field along y, so that the two
  // are perpendicular, as in the table.
  const std::array<double, 3> bfield = {0., b, 0.};
  double vxRef = 0., vyRef = 0., vzRef = 0.;
  if (!EXPECT_TRUE(table.ElectronVelocity(0., 0., -efield, bfield[0],
                                          bfield[1], bfield[2], vxRef, vyRef,
                                          vzRef))) {
    return;
  }
  std::array<double, 3> v, verr;
  DriftVelocity(gas, efield, bfield, 50, v, verr);
  std::cout << "Drift velocity at " << efield << " V/cm and " << b
            << " T: (" << v[0] << ", " << v[1] << ", " << v[2]
            << ") cm/ns (table: (" << vxRef << ", " << vyRef << ", " << vzRef
            << ")).\n";
  EXPECT_NEAR(v[2], std::abs(vzRef), 5. * verr[2]);
  // The magnetic field must make a difference: the drift along the electric
  // field is slower than without it.
  double vx0 = 0., vy0 = 0., vz0 = 0.;
  if (EXPECT_TRUE(table0.ElectronVelocity(0., 0., -efield, 0., 0., 0., vx0,
                                          vy0, vz0))) {
    EXPECT_LT(v[2], std::abs(vz0));
  }
  // ... and it deflects the swarm, by the Lorentz angle.
  const double vt = sqrt(vxRef * vxRef + vyRef * vyRef);
  if (vt > 0.) {
    const double vtMeasured = sqrt(v[0] * v[0] + v[1] * v[1]);
    const double vtErr = sqrt(verr[0] * verr[0] + verr[1] * verr[1]);
    std::cout << "  transverse component: " << vtMeasured << " +/- " << vtErr
              << " cm/ns (table: " << vt << ").\n";
    EXPECT_NEAR(vtMeasured, vt, 5. * vtErr);
  }
}

}  // namespace

int main() {
  RandomEngineRoot engine(1234567);
  Random::SetEngine(engine);

  MediumMagboltz table;
  if (!EXPECT_TRUE(Testing::LoadGasTable(table, "ar_80_co2_20_0T.gas"))) {
    return TEST_SUMMARY("MicroscopicSwarm.test");
  }
  MediumMagboltz gas;
  if (!EXPECT_TRUE(Testing::SameGas(table, gas))) {
    return TEST_SUMMARY("MicroscopicSwarm.test");
  }

  TestDriftVelocity(table, &gas);
  TestTownsend(table, &gas);

  MediumMagboltz table2T;
  if (EXPECT_TRUE(Testing::LoadGasTable(table2T, "ar_80_co2_20_2T.gas"))) {
    TestMagneticField(table2T, table, &gas);
  }
  return TEST_SUMMARY("MicroscopicSwarm.test");
}
