// Grid-based avalanche calculation in a uniform field (AvalancheGrid).
//
// The class propagates electrons from grid point to grid point, applying
// Legler's avalanche statistics over each step. With a medium whose
// transport parameters do not depend on the field, the mean avalanche size
// is exp((alpha - eta) L) over the distance L covered on the grid, and the
// induced signal of a non-multiplying group of electrons crossing a
// parallel-plate gap is a rectangular current pulse.
//
// Note the grid convention: SetGrid(zmin, zmax, n) creates n points spaced
// by (zmax - zmin) / n starting at zmin, so that zmax itself is NOT a grid
// point and a node placed on the first point covers (n - 1) steps.
//
// The tests for the space-charge variant of the class are in
// AvalancheGridSpaceCharge.test.

#include "Garfield/AvalancheGrid.hh"

#include <cmath>
#include <iostream>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/ComponentParallelPlate.hh"
#include "Garfield/Exceptions.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "UniformGas.hh"

using namespace Garfield;
using Testing::UniformGas;

namespace {

constexpr double gap = 0.02;      ///< Gap between the electrodes [cm].
constexpr double vd = 0.01;       ///< Drift velocity [cm/ns].
constexpr int nz = 100;           ///< Number of grid points across the gap.
constexpr double h = gap / nz;    ///< Grid spacing [cm].
/// Distance covered by a node starting on the first grid point.
constexpr double length = (nz - 1) * h;
constexpr int nStart = 200;       ///< Number of seed electrons.
const char* label = "readout";

/// Parallel-plate cell with a uniform field, filled with a gas whose
/// transport parameters do not depend on the field. The active region is
/// given to the component directly, which is all a uniform field needs.
struct Cell {
  UniformGas gas;
  ComponentConstant cmp;
  Sensor sensor;

  Cell() {
    cmp.SetMedium(&gas);
    cmp.SetArea(-1., -1., 0., 1., 1., gap);
    // The field points along -z, so the electrons drift towards +z.
    cmp.SetElectricField(0., 0., -1000.);
    // Weighting potential of the electrode at z = gap: w = z / gap.
    cmp.SetWeightingField(0., 0., -1. / gap, label);
    cmp.SetWeightingPotential(0., 0., 0., 0.);
    sensor.AddComponent(&cmp);
    sensor.AddElectrode(&cmp, label);
  }
};

/// Set up an avalanche on a grid spanning the gap, with the transport
/// parameters given explicitly.
void Setup(AvalancheGrid& avalanche, const double alpha, const double eta) {
  avalanche.SetGrid(0., 0., 1, 0., 0., 1, 0., gap, nz);
  avalanche.SetElectronVelocity(0., 0., vd);
  avalanche.SetElectronTownsend(alpha);
  avalanche.SetElectronAttachment(eta);
}

/// Mean avalanche size over a number of runs, and its standard error.
void MeanSize(AvalancheGrid& avalanche, const int nRuns, double& mean,
              double& err) {
  double sum = 0.;
  double sum2 = 0.;
  for (int i = 0; i < nRuns; ++i) {
    avalanche.Reset();
    avalanche.AddElectron(0., 0., 0., 0., nStart);
    avalanche.StartGridAvalanche();
    const double n = avalanche.GetAvalancheSize();
    sum += n;
    sum2 += n * n;
  }
  mean = sum / nRuns;
  const double var = std::max(0., sum2 / nRuns - mean * mean);
  err = std::sqrt(var / nRuns);
}

/// The class must refuse the configurations it cannot work with.
void TestSetupErrors() {
  Cell cell;
  AvalancheGrid avalanche;
  EXPECT_THROW(avalanche.SetSensor(nullptr), Garfield::Exception);
  avalanche.SetSensor(&cell.sensor);
  // Adding an electron before the grid has been defined.
  EXPECT_THROW(avalanche.AddElectron(0., 0., 0.), Garfield::Exception);
  // Lower bound above upper bound, and a non-positive number of points.
  EXPECT_THROW(avalanche.SetGrid(0., 0., 1, 0., 0., 1, gap, 0., nz),
               Garfield::Exception);
  EXPECT_THROW(avalanche.SetGrid(0., 0., 1, 0., 0., 1, 0., gap, 0),
               Garfield::Exception);
  EXPECT_NO_THROW(avalanche.SetGrid(0., 0., 1, 0., 0., 1, 0., gap, nz));

  // A velocity that is not along one of the axes is refused; the drift
  // direction would otherwise be ambiguous on the grid.
  avalanche.SetElectronVelocity(0., 0., vd);
  avalanche.SetElectronVelocity(vd, vd, 0.);
  avalanche.SetElectronTownsend(0.);
  avalanche.SetElectronAttachment(0.);
  avalanche.AddElectron(0., 0., 0., 0., nStart);
  avalanche.StartGridAvalanche();
  // The velocity along z is the one that was accepted.
  EXPECT_EQUAL(avalanche.GetAvalancheSize(), nStart);

  // An electron outside the grid is not taken up.
  AvalancheGrid other(&cell.sensor);
  Setup(other, 0., 0.);
  other.AddElectron(0., 0., 10. * gap, 0., nStart);
  other.StartGridAvalanche();
  EXPECT_EQUAL(other.GetAvalancheSize(), 0);
  EXPECT_EQUAL(other.GetAmountOfStartingElectrons(), 0);
}

/// Without multiplication or attachment, the number of electrons does not
/// change and every seed electron is accounted for.
void TestNoMultiplication() {
  Cell cell;
  AvalancheGrid avalanche(&cell.sensor);
  Setup(avalanche, 0., 0.);
  avalanche.AddElectron(0., 0., 0., 0., nStart);
  avalanche.StartGridAvalanche();
  EXPECT_EQUAL(avalanche.GetAvalancheSize(), nStart);
  EXPECT_EQUAL(avalanche.GetAmountOfStartingElectrons(), nStart);
}

/// The mean avalanche size must follow exp((alpha - eta) L).
void TestMeanSize() {
  Cell cell;
  constexpr int nRuns = 40;
  // Multiplication only, attachment only, and both.
  const std::vector<std::array<double, 2> > cases = {
      {100., 0.}, {0., 100.}, {150., 50.}};
  for (const auto& c : cases) {
    AvalancheGrid avalanche(&cell.sensor);
    Setup(avalanche, c[0], c[1]);
    double mean = 0., err = 0.;
    MeanSize(avalanche, nRuns, mean, err);
    const double expected = nStart * std::exp((c[0] - c[1]) * length);
    std::cout << "alpha = " << c[0] << ", eta = " << c[1] << ": mean size "
              << mean << " +/- " << err << ", expected " << expected << ".\n";
    EXPECT_NEAR(mean, expected, 5. * err);
    // The statistical uncertainty must not be so large that the check
    // cannot fail.
    EXPECT_LT(5. * err, 0.25 * expected);
  }
}

/// The avalanche must stop growing at the requested maximum size.
void TestSaturation() {
  Cell cell;
  AvalancheGrid avalanche(&cell.sensor);
  Setup(avalanche, 500., 0.);
  constexpr int maxSize = 100000;
  avalanche.SetMaxAvalancheSize(maxSize);
  avalanche.AddElectron(0., 0., 0., 0., nStart);
  avalanche.StartGridAvalanche();
  // Without the limit the avalanche would reach exp(500 * 0.0198) = 2e4
  // times the number of seed electrons.
  const int size = avalanche.GetAvalancheSize();
  std::cout << "Saturated size: " << size << " (limit " << maxSize << ").\n";
  EXPECT_LE(size, maxSize);
  EXPECT_GT(size, 0.9 * maxSize);
}

/// A group of electrons crossing the gap at constant velocity, without
/// multiplication, induces a rectangular current pulse of amplitude
/// n e v / d, from the moment they start to the moment they arrive.
void TestSignal() {
  Cell cell;
  // Two bins per grid step, so that the signal of the first step can be
  // told apart from a signal that only starts one step later.
  const double tStep = 0.5 * h / vd;
  const int nBins = 2 * nz + 4;
  cell.sensor.SetTimeWindow(0., tStep, nBins);

  AvalancheGrid avalanche(&cell.sensor);
  Setup(avalanche, 0., 0.);
  avalanche.AddElectron(0., 0., 0., 0., nStart);
  avalanche.StartGridAvalanche();

  // Total induced charge: the electrons cross a fraction L / gap of the
  // weighting potential.
  double sum = 0.;
  for (int i = 0; i < nBins; ++i) sum += cell.sensor.GetSignal(label, i);
  const double qTotal = sum * tStep;
  const double qExpected = -nStart * ElementaryCharge * length / gap;
  std::cout << "Induced charge: " << qTotal << " (expected " << qExpected
            << ").\n";
  EXPECT_CLOSE(qTotal, qExpected, 1.e-6);

  // Amplitude of the current pulse.
  const double iExpected = -nStart * ElementaryCharge * vd / gap;
  // The signal starts as soon as the electrons do: the first bin carries
  // its share of the first step.
  EXPECT_CLOSE(cell.sensor.GetSignal(label, 0), iExpected, 1.e-6);
  // ... and it is flat until they arrive. Compare the middle half of the
  // transit, where the assignment of a segment to a bin cannot be affected
  // by the accumulated roundoff of the time steps.
  const int i0 = nz / 2;
  const int i1 = 3 * nz / 2;
  double middle = 0.;
  for (int i = i0; i < i1; ++i) middle += cell.sensor.GetSignal(label, i);
  EXPECT_CLOSE(middle / (i1 - i0), iExpected, 1.e-6);
  // After the electrons have arrived, there is no signal left.
  double tail = 0.;
  for (int i = 2 * nz; i < nBins; ++i) {
    tail += std::abs(cell.sensor.GetSignal(label, i));
  }
  EXPECT_NEAR(tail, 0., 1.e-6 * std::abs(iExpected));
}

/// Reset must return the object to the state it was in before the run.
void TestReset() {
  Cell cell;
  AvalancheGrid avalanche(&cell.sensor);
  Setup(avalanche, 100., 20.);

  Random::SetSeed(4711);
  avalanche.AddElectron(0., 0., 0., 0., nStart);
  avalanche.StartGridAvalanche();
  const int size1 = avalanche.GetAvalancheSize();

  avalanche.Reset();
  EXPECT_EQUAL(avalanche.GetAvalancheSize(), 0);
  // The same seed and the same input must give the same avalanche.
  Random::SetSeed(4711);
  avalanche.AddElectron(0., 0., 0., 0., nStart);
  avalanche.StartGridAvalanche();
  EXPECT_EQUAL(avalanche.GetAvalancheSize(), size1);
}

/// With a parallel-plate component in the sensor, the nodes are assigned to
/// the layer they are in and the size limit is applied per layer. The
/// physics must not change.
void TestParallelPlate() {
  UniformGas gas;
  gas.m_alpha = 0.;
  gas.m_eta = 0.;
  constexpr double dPlate = 0.02;
  ComponentParallelPlate cmp;
  cmp.Setup(3, {8., 1., 8.}, {dPlate, gap, dPlate}, -6000., {});
  cmp.SetMedium(&gas);
  Sensor sensor;
  sensor.AddComponent(&cmp);

  // Determine the drift direction from the field in the gap.
  double ex = 0., ey = 0., ez = 0.;
  Medium* medium = nullptr;
  int status = 0;
  sensor.ElectricField(0., dPlate + 0.5 * gap, 0., ex, ey, ez, medium, status);
  if (!EXPECT_TRUE(medium != nullptr)) return;
  const bool up = ey < 0.;
  // Start at the cathode side of the gap, on a grid point.
  const double y0 = up ? dPlate : dPlate + gap - h;

  AvalancheGrid avalanche(&sensor);
  avalanche.SetGrid(0., 0., 1, dPlate, dPlate + gap, nz, 0., 0., 1);
  avalanche.SetElectronVelocity(0., up ? vd : -vd, 0.);
  constexpr double alpha = 100.;
  avalanche.SetElectronTownsend(alpha);
  avalanche.SetElectronAttachment(0.);
  avalanche.AddElectron(0., y0, 0., 0., nStart);
  avalanche.StartGridAvalanche();
  const int size = avalanche.GetAvalancheSize();
  const double expected = nStart * std::exp(alpha * length);
  std::cout << "Parallel plate: size " << size << ", expected " << expected
            << " on average.\n";
  // A single avalanche, so only a loose check that the growth is right.
  EXPECT_GT(size, 0.3 * expected);
  EXPECT_LT(size, 3. * expected);
}

}  // namespace

int main() {
  RandomEngineRoot engine(1234567);
  Random::SetEngine(engine);

  TestSetupErrors();
  TestNoMultiplication();
  TestMeanSize();
  TestSaturation();
  TestSignal();
  TestReset();
  TestParallelPlate();
  return TEST_SUMMARY("AvalancheGrid.test");
}
