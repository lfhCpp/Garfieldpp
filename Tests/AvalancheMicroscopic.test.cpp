// Microscopic tracking of electrons (AvalancheMicroscopic).
//
// The checks that need statistics -- the drift velocity and the Townsend
// coefficient against the tabulated swarm parameters -- are in
// MicroscopicSwarm.test, which runs nightly. What is here is what can be
// checked quickly: the conservation laws, the limits the class is asked to
// respect, and one coarse comparison with the tabulated drift velocity, so
// that a gross regression does not have to wait for the nightly run.

#include "Garfield/AvalancheMicroscopic.hh"

#include <cmath>
#include <iostream>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "MagboltzGas.hh"

using namespace Garfield;

namespace {

const char* label = "readout";

/// Parallel-plate cell filled with a given gas. The active region is given
/// to the component directly; a geometry object would add nothing here.
struct Cell {
  ComponentConstant cmp;
  Sensor sensor;

  /// Gap along z, field pointing along -z so that electrons drift to +z.
  Cell(Medium* gas, const double gap, const double efield) {
    cmp.SetMedium(gas);
    cmp.SetArea(-1., -1., 0., 1., 1., gap);
    cmp.SetElectricField(0., 0., -efield);
    // Weighting potential of the electrode at z = gap: w = z / gap.
    cmp.SetWeightingField(0., 0., -1. / gap, label);
    cmp.SetWeightingPotential(0., 0., 0., 0.);
    sensor.AddComponent(&cmp);
    sensor.AddElectrode(&cmp, label);
  }
};

/// An electron cannot ionise if the work the field can do on it over the
/// gap is smaller than the ionisation potential of the gas: energy
/// conservation, no statistics involved.
void TestNoIonisationBelowThreshold(Medium* gas) {
  // Over 100 um at 1 kV/cm an electron can pick up 10 eV, well below the
  // ionisation potential of either component (13.8 eV for CO2, 15.8 eV for
  // argon) and below the lowest excitation as well.
  constexpr double gap = 100.e-4;
  constexpr double efield = 1000.;
  Cell cell(gas, gap, efield);
  AvalancheMicroscopic aval(&cell.sensor);
  for (int i = 0; i < 20; ++i) {
    aval.AvalancheElectron(0., 0., 1.e-6, 0., 0.1, 0., 0., 1.);
    int ne = 0, ni = 0;
    aval.GetAvalancheSize(ne, ni);
    if (!EXPECT_EQUAL(ne, 1)) break;
    if (!EXPECT_EQUAL(ni, 0)) break;
  }
  // Well above the threshold the avalanche does grow. (Ten times the field
  // would not do: there the Townsend and the attachment coefficient of this
  // mixture are still of the same size.)
  Cell hot(gas, gap, 25. * efield);
  AvalancheMicroscopic avalHot(&hot.sensor);
  int nTotal = 0;
  for (int i = 0; i < 10; ++i) {
    avalHot.AvalancheElectron(0., 0., 1.e-6, 0., 0.1, 0., 0., 1.);
    int ne = 0, ni = 0;
    avalHot.GetAvalancheSize(ne, ni);
    nTotal += ne;
  }
  EXPECT_GT(nTotal, 10);
}

/// The drift velocity, compared with the table at the same field. This is
/// the coarse version; MicroscopicSwarm.test does it properly.
void TestDriftVelocity(MediumMagboltz& table, Medium* gas) {
  const double efield = Testing::NearestField(table, 1600.);
  double vx = 0., vy = 0., vz = 0.;
  if (!EXPECT_TRUE(table.ElectronVelocity(0., 0., -efield, 0., 0., 0., vx, vy,
                                          vz))) {
    return;
  }
  const double vRef = std::abs(vz);
  // A volume much larger than the electrons travel, with the starting
  // point in the middle: the electrons are stopped by the time window, and
  // none of them reaches a boundary, whichever way it happens to be
  // emitted.
  ComponentConstant cmp;
  cmp.SetMedium(gas);
  cmp.SetArea(-1., -1., -1., 1., 1., 1.);
  cmp.SetElectricField(0., 0., -efield);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  AvalancheMicroscopic aval(&sensor);

  // Mean displacement at two times. Their difference cancels the start-up
  // transient: the electron begins at rest and needs a few collisions to
  // reach the equilibrium energy, which biases z / t low.
  constexpr int nEvents = 20;
  const double tWindow[2] = {15., 30.};
  double mean[2] = {0., 0.};
  double err[2] = {0., 0.};
  for (int j = 0; j < 2; ++j) {
    aval.SetTimeWindow(0., tWindow[j]);
    double sum = 0., sum2 = 0.;
    int n = 0;
    for (int i = 0; i < nEvents; ++i) {
      // Start just inside the gas, moving into it: with an initial
      // direction sampled at random, an electron released on the boundary
      // may leave the gas before the field turns it around.
      aval.DriftElectron(0., 0., 1.e-6, 0., 0.1, 0., 0., 1.);
      for (const auto& electron : aval.GetElectrons()) {
        if (!EXPECT_EQUAL(electron.status, StatusOutsideTimeWindow)) continue;
        const auto& p0 = electron.path.front();
        const auto& p1 = electron.path.back();
        // The electron is stopped at the first collision after the end of
        // the window, so it overshoots by less than a collision time.
        EXPECT_GE(p1.t, tWindow[j]);
        EXPECT_LT(p1.t - tWindow[j], 0.05);
        const double dz = p1.z - p0.z;
        sum += dz;
        sum2 += dz * dz;
        ++n;
      }
    }
    if (!EXPECT_GT(n, 0)) return;
    mean[j] = sum / n;
    err[j] = sqrt(std::max(0., sum2 / n - mean[j] * mean[j]) / n);
  }
  const double dt = tWindow[1] - tWindow[0];
  const double vd = (mean[1] - mean[0]) / dt;
  const double vdErr = sqrt(err[0] * err[0] + err[1] * err[1]) / dt;
  std::cout << "Drift velocity at " << efield << " V/cm: " << vd << " +/- "
            << vdErr << " cm/ns (table: " << vRef << ").\n";
  EXPECT_NEAR(vd, vRef, 5. * vdErr);
  // The statistics must be good enough for the check to mean something.
  EXPECT_LT(5. * vdErr, 0.15 * vRef);
}

/// The induced charge is fixed by the end points of the drift line: for a
/// linear weighting potential it is the charge times the fraction of the
/// gap the electron has covered, whatever route it took to get there. Note
/// that an electron released at the cathode may well diffuse back into it,
/// which is why the expectation is taken from the end points rather than
/// assumed to be one elementary charge per electron.
void TestInducedCharge(Medium* gas) {
  constexpr double gap = 100.e-4;
  Cell cell(gas, gap, 1000.);
  constexpr int nBins = 200;
  constexpr double tStep = 0.05;
  cell.sensor.SetTimeWindow(0., tStep, nBins);
  AvalancheMicroscopic aval(&cell.sensor);
  aval.EnableSignalCalculation();

  constexpr int nEvents = 5;
  double dz = 0.;
  for (int i = 0; i < nEvents; ++i) {
    aval.DriftElectron(0., 0., 1.e-6, 0., 0.1);
    for (const auto& electron : aval.GetElectrons()) {
      // The drift line must have ended at an electrode, not run out of
      // time.
      EXPECT_EQUAL(electron.status, StatusLeftDriftMedium);
      EXPECT_LT(electron.path.back().t, tStep * nBins);
      dz += electron.path.back().z - electron.path.front().z;
    }
  }
  double sum = 0.;
  for (int i = 0; i < nBins; ++i) sum += cell.sensor.GetSignal(label, i);
  const double q = sum * tStep;
  const double qExpected = -ElementaryCharge * dz / gap;
  std::cout << "Induced charge: " << q << " (expected " << qExpected
            << " for a total displacement of " << 1.e4 * dz << " um).\n";
  EXPECT_CLOSE(q, qExpected, 1.e-3);
}

/// The same seed must give the same avalanche.
/// Stepping at null collisions (EnableNullCollisionSteps) samples the
/// trajectory more finely without changing the collisions that are sampled:
/// the fictitious rate goes up by nSteps and the probability for a step to
/// end in a real collision down by the same factor. The drift must therefore
/// be the same, and -- what this is really guarding -- it must still finish:
/// the factor used to be applied to the time between collisions once per
/// step, so the step shrank geometrically and a single drift line never
/// reached the end of the time window.
void TestNullCollisionSteps(Medium* gas) {
  ComponentConstant cmp;
  cmp.SetMedium(gas);
  cmp.SetArea(-1., -1., -1., 1., 1., 1.);
  cmp.SetElectricField(0., 0., -1600.);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  AvalancheMicroscopic aval(&sensor);
  constexpr double tWindow = 5.;
  aval.SetTimeWindow(0., tWindow);

  // Mean displacement over the window, with and without sub-stepping.
  constexpr int nEvents = 20;
  double mean[2] = {0., 0.};
  double err[2] = {0., 0.};
  const int nSteps[2] = {1, 4};
  for (int j = 0; j < 2; ++j) {
    aval.EnableNullCollisionSteps(true, nSteps[j]);
    Random::SetSeed(4711);
    double sum = 0., sum2 = 0.;
    int n = 0;
    for (int i = 0; i < nEvents; ++i) {
      aval.DriftElectron(0., 0., 0., 0., 0.1, 0., 0., 1.);
      for (const auto& electron : aval.GetElectrons()) {
        // With the bug this line is never reached: the drift line does not
        // terminate, and the test is stopped by the timeout instead.
        if (!EXPECT_EQUAL(electron.status, StatusOutsideTimeWindow)) continue;
        const auto& p0 = electron.path.front();
        const auto& p1 = electron.path.back();
        EXPECT_GE(p1.t, tWindow);
        const double dz = p1.z - p0.z;
        sum += dz;
        sum2 += dz * dz;
        ++n;
      }
    }
    if (!EXPECT_GT(n, 0)) return;
    mean[j] = sum / n;
    err[j] = sqrt(std::max(0., sum2 / n - mean[j] * mean[j]) / n);
  }
  std::cout << "  Displacement over " << tWindow << " ns: "
            << mean[0] << " +/- " << err[0] << " cm (1 step), "
            << mean[1] << " +/- " << err[1] << " cm (4 steps).\n";
  // Same transport, so the two means agree within their errors. Twenty
  // electrons do not make a precise mean -- the bound is deliberately
  // loose (four combined sigmas) and catches a gross change of the
  // transport, such as sub-stepping that forgot to scale the
  // probability for a step to end in a real collision. The precise
  // statement is in codebase-audit/nullcollisionsteps.cc: 300 electrons
  // at 1, 2, 4 and 10 sub-steps agree within 1.5 sigma with no trend.
  const double sigma = sqrt(err[0] * err[0] + err[1] * err[1]);
  EXPECT_GT(sigma, 0.);
  EXPECT_LT(std::abs(mean[1] - mean[0]), 4. * sigma);
}

void TestReproducibility(Medium* gas) {
  Cell cell(gas, 100.e-4, 25000.);
  AvalancheMicroscopic aval(&cell.sensor);
  int ne1 = 0, ni1 = 0, ne2 = 0, ni2 = 0;
  Random::SetSeed(4711);
  aval.AvalancheElectron(0., 0., 1.e-6, 0., 0.1, 0., 0., 1.);
  aval.GetAvalancheSize(ne1, ni1);
  const Point end1 = aval.GetElectrons().front().path.back();
  Random::SetSeed(4711);
  aval.AvalancheElectron(0., 0., 1.e-6, 0., 0.1, 0., 0., 1.);
  aval.GetAvalancheSize(ne2, ni2);
  const Point end2 = aval.GetElectrons().front().path.back();
  EXPECT_EQUAL(ne2, ne1);
  EXPECT_EQUAL(ni2, ni1);
  EXPECT_NEAR(end2.z, end1.z, 1.e-12);
  EXPECT_NEAR(end2.t, end1.t, 1.e-12);
}

/// The avalanche stops when the requested size is reached.
void TestSizeLimit(Medium* gas) {
  Cell cell(gas, 200.e-4, 25000.);
  AvalancheMicroscopic aval(&cell.sensor);
  constexpr std::size_t limit = 20;
  aval.EnableAvalancheSizeLimit(limit);
  EXPECT_EQUAL(aval.GetAvalancheSizeLimit(), int(limit));
  int nAbove = 0;
  for (int i = 0; i < 5; ++i) {
    aval.AvalancheElectron(0., 0., 1.e-6, 0., 0.1, 0., 0., 1.);
    int ne = 0, ni = 0;
    aval.GetAvalancheSize(ne, ni);
    // The limit stops the avalanche from being continued; the electrons
    // that are already being tracked are finished.
    if (ne > 2 * int(limit)) ++nAbove;
  }
  EXPECT_EQUAL(nAbove, 0);
  aval.DisableAvalancheSizeLimit();
  EXPECT_EQUAL(aval.GetAvalancheSizeLimit(), 0);
}

/// A seed that cannot be transported is reported the same way as in the
/// other transport classes: recorded where it is, with a status saying what
/// is wrong, and the call returns false. It used to throw, which meant an
/// event loop had to wrap every call in a try block or die on a single bad
/// starting point.
void TestInvalidStartPoint(Medium* gas) {
  std::cout << "Invalid start points:\n";
  constexpr double gap = 100.e-4;
  Cell cell(gas, gap, 1000.);
  AvalancheMicroscopic aval(&cell.sensor);

  // Outside the active area.
  EXPECT_NO_THROW(aval.DriftElectron(0., 0., 10. * gap, 0., 1.));
  EXPECT_FALSE(aval.DriftElectron(0., 0., 10. * gap, 0., 1.));
  if (EXPECT_EQUAL(aval.GetElectrons().size(), std::size_t(1))) {
    const auto& electron = aval.GetElectrons().front();
    std::cout << "  outside the area: status " << electron.status << ", "
              << electron.path.size() << " point(s).\n";
    EXPECT_EQUAL(electron.status, StatusLeftDriftArea);
    EXPECT_EQUAL(electron.path.size(), std::size_t(1));
  }

  // Inside the area but without a medium.
  ComponentConstant empty;
  empty.SetArea(-1., -1., 0., 1., 1., gap);
  empty.SetElectricField(0., 0., -1000.);
  Sensor sensor(&empty);
  AvalancheMicroscopic aval2(&sensor);
  EXPECT_FALSE(aval2.DriftElectron(0., 0., 0.5 * gap, 0., 1.));
  if (EXPECT_EQUAL(aval2.GetElectrons().size(), std::size_t(1))) {
    std::cout << "  no medium:        status "
              << aval2.GetElectrons().front().status << ".\n";
    EXPECT_EQUAL(aval2.GetElectrons().front().status, StatusLeftDriftMedium);
  }

  // One bad seed among good ones: the others are transported, and the event
  // still reports that something was not.
  AvalancheMicroscopic aval3(&cell.sensor);
  aval3.AddElectron(0., 0., 1.e-6, 0., 1.);
  aval3.AddElectron(0., 0., 10. * gap, 0., 1.);
  aval3.AddElectron(0., 0., 2.e-6, 0., 1.);
  EXPECT_FALSE(aval3.ResumeDrifting());
  std::cout << "  mixed stack:      " << aval3.GetElectrons().size()
            << " electrons recorded.\n";
  EXPECT_EQUAL(aval3.GetElectrons().size(), std::size_t(3));
  std::size_t nFailed = 0, nTransported = 0;
  for (const auto& electron : aval3.GetElectrons()) {
    if (electron.path.size() > 1) {
      ++nTransported;
    } else {
      ++nFailed;
    }
  }
  EXPECT_EQUAL(nTransported, std::size_t(2));
  EXPECT_EQUAL(nFailed, std::size_t(1));
}

/// Resuming when there is nothing left to resume must not throw the results
/// away: the transport functions clear the lists at entry, so handing them
/// an empty stack used to wipe the previous event and report success.
void TestResumeNothing(Medium* gas) {
  std::cout << "Nothing to resume:\n";
  Cell cell(gas, 100.e-4, 1000.);
  AvalancheMicroscopic aval(&cell.sensor);
  EXPECT_TRUE(aval.DriftElectron(0., 0., 1.e-6, 0., 1.));
  const std::size_t n = aval.GetElectrons().size();
  std::cout << "  after the drift line: " << n << " end point(s).\n";
  if (!EXPECT_GT(n, std::size_t(0))) return;
  // Nothing is alive and nothing was held back by a time window.
  EXPECT_TRUE(aval.ResumeAvalanche());
  EXPECT_EQUAL(aval.GetElectrons().size(), n);
  EXPECT_TRUE(aval.ResumeDrifting());
  EXPECT_EQUAL(aval.GetElectrons().size(), n);
  // Adding a particle gives it something to do again.
  aval.AddElectron(0., 0., 1.e-6, 0., 1.);
  EXPECT_TRUE(aval.ResumeDrifting());
  EXPECT_EQUAL(aval.GetElectrons().size(), std::size_t(1));
}

}  // namespace

int main() {
  RandomEngineRoot engine(1234567);
  Random::SetEngine(engine);

  // Reference: the swarm parameters tabulated in the gas file.
  MediumMagboltz table;
  if (!EXPECT_TRUE(Testing::LoadGasTable(table, "ar_80_co2_20_0T.gas"))) {
    return TEST_SUMMARY("AvalancheMicroscopic.test");
  }

  // The same gas, set up once: loading the cross-sections takes longer
  // than any of the checks below.
  MediumMagboltz gas;
  if (!EXPECT_TRUE(Testing::SameGas(table, gas))) {
    return TEST_SUMMARY("AvalancheMicroscopic.test");
  }

  TestNoIonisationBelowThreshold(&gas);
  TestDriftVelocity(table, &gas);
  TestInducedCharge(&gas);
  TestReproducibility(&gas);
  TestNullCollisionSteps(&gas);
  TestSizeLimit(&gas);
  TestInvalidStartPoint(&gas);
  TestResumeNothing(&gas);
  return TEST_SUMMARY("AvalancheMicroscopic.test");
}
