// Reproducibility of multithreaded transport.
//
// The worker threads of AvalancheMC and AvalancheMicroscopic draw from random
// number streams that are derived from the master seed (Random::NewStream and
// Random::UseStream), so a multithreaded run started from a given seed has to
// give exactly the same result when it is repeated. Before that, each worker
// thread seeded its generator from the operating system and the seed set by
// the user was silently ignored.
//
// Only quantities that do not depend on the order in which the threads finish
// are compared: the number of carriers and the end points of the individual
// trajectories (which are merged thread by thread). Signals are accumulated
// concurrently and are therefore not reproducible bit by bit.

#include <array>
#include <cmath>
#include <cstddef>
#include <future>
#include <iostream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/AvalancheMC.hh"
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

namespace {

constexpr unsigned int nThreads = 4;

/// Number of carriers and end points of the trajectories of an avalanche.
struct Result {
  std::size_t ne = 0;
  std::size_t ni = 0;
  std::vector<std::array<double, 4>> endPoints;
};

bool operator==(const Result& lhs, const Result& rhs) {
  return lhs.ne == rhs.ne && lhs.ni == rhs.ni &&
         lhs.endPoints == rhs.endPoints;
}

void Print(const std::string& what, const Result& result) {
  std::cout << "  " << what << ": " << result.ne << " electrons, " << result.ni
            << " ions, " << result.endPoints.size() << " trajectories.\n";
}

/// Set up a gas with a constant drift velocity, Townsend coefficient and
/// diffusion coefficients (macroscopic transport does not need more).
void SetupGas(MediumMagboltz& gas, const double alpha) {
  gas.SetComposition("ar", 100.);
  constexpr std::size_t nE = 10;
  gas.SetFieldGrid(100., 100.e3, nE, true);
  for (std::size_t i = 0; i < nE; ++i) {
    gas.SetElectronVelocityE(i, 0, 0, 1.e-3);
    // The tables store the logarithm of the Townsend coefficient.
    gas.SetElectronTownsend(i, 0, 0, std::log(alpha));
    gas.SetElectronLongitudinalDiffusion(i, 0, 0, 2.e-2);
    gas.SetElectronTransverseDiffusion(i, 0, 0, 2.e-2);
  }
}

Result RunAvalancheMC(Sensor& sensor, const double gap,
                      const unsigned int nT) {
  AvalancheMC drift(&sensor);
  drift.SetDistanceSteps(2.e-4);
  if (nT > 1) drift.EnableMultithreading(nT);
  // Start well inside the gap: diffusion would push an electron released
  // right at the cathode back out of it before it can multiply.
  drift.AvalancheElectron(0., 0., -0.45 * gap, 0.);
  Result result;
  drift.GetAvalancheSize(result.ne, result.ni);
  for (const auto& electron : drift.GetElectrons()) {
    const auto& end = electron.path.back();
    result.endPoints.push_back({end.x, end.y, end.z, end.t});
  }
  return result;
}

Result RunAvalancheMicroscopic(Sensor& sensor, const double gap,
                               const unsigned int nT) {
  AvalancheMicroscopic aval(&sensor);
  if (nT > 1) aval.EnableMultithreading(nT, false);
  aval.AvalancheElectron(0., 0., -0.45 * gap, 0., 0.1);
  Result result;
  int ne = 0, ni = 0;
  aval.GetAvalancheSize(ne, ni);
  result.ne = ne;
  result.ni = ni;
  for (const auto& electron : aval.GetElectrons()) {
    const auto& p1 = electron.path.back();
    result.endPoints.push_back({p1.x, p1.y, p1.z, p1.t});
  }
  return result;
}

/// A cell whose signal matrices have not been prepared yet, evaluated from
/// several threads at once: they used to prepare it one after the other,
/// each rebuilding the matrices while the thread that got there first was
/// already reading them. With 8 threads, three out of four evaluations came
/// back wrong (by tens of percent, not in the last digits).
void TestWeightingPotential() {
  std::cout << "Weighting potential:\n";
  constexpr unsigned int nWires = 60;
  constexpr unsigned int nWorkers = 8;
  constexpr unsigned int nTrials = 30;
  auto build = [](ComponentAnalyticField& cmp) {
    for (unsigned int i = 0; i < nWires; ++i) {
      const double phi = TwoPi * i / nWires;
      cmp.AddWire(0.4 * cos(phi), 0.4 * sin(phi), 50.e-4, 2730., "s");
    }
    cmp.AddTube(0.71, 0., 0);
  };
  ComponentAnalyticField reference;
  build(reference);
  const double wp = reference.WeightingPotential(0.3, 0.1, 0., "s");
  std::cout << "  reference: " << wp << ".\n";
  EXPECT_TRUE(wp > 0.);

  unsigned int nBad = 0;
  for (unsigned int trial = 0; trial < nTrials; ++trial) {
    // A fresh cell each time: it is the first evaluation that prepares it.
    ComponentAnalyticField cmp;
    build(cmp);
    std::vector<std::future<double>> futures;
    for (unsigned int i = 0; i < nWorkers; ++i) {
      futures.push_back(std::async(std::launch::async, [&cmp]() {
        return cmp.WeightingPotential(0.3, 0.1, 0., "s");
      }));
    }
    for (auto& future : futures) {
      if (future.get() != wp) ++nBad;
    }
  }
  std::cout << "  " << nWorkers << " threads, " << nTrials << " cells: "
            << nBad << " of " << nWorkers * nTrials
            << " evaluations disagree.\n";
  EXPECT_EQUAL(nBad, 0u);
}

/// Asking for the cell type used to classify the cell on the spot, outside
/// the lock and without recording that it had been done - so it ran CellCheck
/// (which moves and removes wires) again on every call, from any thread.
void TestCellType() {
  std::cout << "Cell type:\n";
  constexpr unsigned int nWorkers = 8;
  ComponentAnalyticField cmp;
  cmp.AddWire(0., 0., 50.e-4, 2730., "s");
  cmp.AddTube(0.71, 0., 0);
  std::vector<std::future<std::string>> futures;
  for (unsigned int i = 0; i < nWorkers; ++i) {
    futures.push_back(std::async(std::launch::async,
                                 [&cmp]() { return cmp.GetCellType(); }));
  }
  std::vector<std::string> types;
  for (auto& future : futures) types.push_back(future.get());
  std::cout << "  " << nWorkers << " threads: \"" << types.front() << "\".\n";
  // A wire in a round tube without axial periodicity.
  EXPECT_EQUAL(types.front(), std::string("D1 "));
  bool identical = true;
  for (const auto& type : types) {
    if (type != types.front()) identical = false;
  }
  EXPECT_TRUE(identical);
  // The wire must still be there: asking for the type is a query.
  EXPECT_EQUAL(cmp.GetNumberOfWires(), std::size_t(1));

  // A cell that cannot be set up must say so instead of throwing.
  ComponentAnalyticField empty;
  EXPECT_EQUAL(empty.GetCellType(), std::string("Unknown"));
}

/// Sensor::NewSignal used to be a plain increment of a shared counter, so
/// events were lost when several threads started one at the same time - and
/// that counter is what every signal getter divides by.
void TestEventCount() {
  std::cout << "Event count:\n";
  constexpr unsigned int nWorkers = 8;
  constexpr unsigned int nPerWorker = 20000;
  Sensor sensor;
  std::vector<std::future<void>> futures;
  for (unsigned int i = 0; i < nWorkers; ++i) {
    futures.push_back(std::async(std::launch::async, [&sensor]() {
      for (unsigned int j = 0; j < nPerWorker; ++j) sensor.NewSignal();
    }));
  }
  for (auto& future : futures) future.get();
  const std::size_t expected = std::size_t(nWorkers) * nPerWorker;
  std::cout << "  " << nWorkers << " threads x " << nPerWorker << ": "
            << sensor.GetNumberOfEvents() << " events (expected " << expected
            << ").\n";
  EXPECT_EQUAL(sensor.GetNumberOfEvents(), expected);
}

/// Drifting is not avalanching: with multithreading on, the transport used
/// to keep going over the generations regardless of the flag, so a single
/// drifting electron developed a full avalanche.
void TestDriftingIsNotAvalanching() {
  std::cout << "Drifting:\n";
  constexpr double gap = 100.e-4;
  MediumMagboltz gas("ar", 90., "co2", 10.);
  gas.SetMaxElectronEnergy(200.);
  gas.Initialise();
  ComponentConstant cmp;
  cmp.SetMedium(&gas);
  cmp.SetArea(-0.05, -0.05, -0.5 * gap, 0.05, 0.05, 0.5 * gap);
  // A field high enough that the electron would multiply if it were allowed.
  cmp.SetElectricField(0., 0., -48.e3);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  sensor.SetArea(-0.05, -0.05, -0.5 * gap, 0.05, 0.05, 0.5 * gap);
  for (const unsigned int nT : {1u, 4u}) {
    AvalancheMicroscopic aval(&sensor);
    aval.EnableSignalCalculation(false);
    if (nT > 1) aval.EnableMultithreading(nT, false);
    Random::SetSeed(4711);
    aval.DriftElectron(0., 0., -0.45 * gap, 0., 0.1);
    const std::size_t nTraj = aval.GetElectrons().size();
    std::cout << "  " << nT << " thread(s): " << nTraj << " trajectories.\n";
    EXPECT_EQUAL(nTraj, std::size_t(1));
  }
}

/// A multithreaded run must be reproducible, and must depend on the seed.
template <typename F>
void TestReproducibility(const std::string& what, F run) {
  std::cout << what << ":\n";
  Random::SetSeed(1234);
  const auto result1 = run();
  Print("first run ", result1);
  Random::SetSeed(1234);
  const auto result2 = run();
  Print("repeat    ", result2);
  EXPECT_TRUE(result1 == result2);
  // The avalanche must actually have been shared out over the threads.
  EXPECT_TRUE(result1.endPoints.size() > nThreads);
  Random::SetSeed(4321);
  const auto result3 = run();
  Print("other seed", result3);
  EXPECT_FALSE(result1 == result3);
}

void TestAvalancheMC() {
  constexpr double gap = 0.1;  // [cm]
  MediumMagboltz gas;
  // Townsend coefficient giving a gain of ~ 300 over the gap.
  SetupGas(gas, std::log(300.) / gap);
  ComponentConstant cmp;
  cmp.SetMedium(&gas);
  cmp.SetArea(-0.05, -0.05, -0.5 * gap, 0.05, 0.05, 0.5 * gap);
  // Electrons drift towards +z.
  cmp.SetElectricField(0., 0., -1000.);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  sensor.SetArea(-0.05, -0.05, -0.5 * gap, 0.05, 0.05, 0.5 * gap);
  TestReproducibility("AvalancheMC",
                      [&]() { return RunAvalancheMC(sensor, gap, nThreads); });
}

void TestAvalancheMicroscopic() {
  constexpr double gap = 100.e-4;  // [cm]
  MediumMagboltz gas("ar");
  // Fix the energy range: extending it on the fly rebuilds the collision
  // tables, which is neither thread-safe nor reproducible.
  gas.SetMaxElectronEnergy(200.);
  gas.Initialise(true);
  ComponentConstant cmp;
  cmp.SetMedium(&gas);
  cmp.SetArea(-0.05, -0.05, -0.5 * gap, 0.05, 0.05, 0.5 * gap);
  // Electrons drift towards +z.
  cmp.SetElectricField(0., 0., -40.e3);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  sensor.SetArea(-0.05, -0.05, -0.5 * gap, 0.05, 0.05, 0.5 * gap);
  TestReproducibility("AvalancheMicroscopic", [&]() {
    return RunAvalancheMicroscopic(sensor, gap, nThreads);
  });
}

}  // namespace

int main() {
  TestWeightingPotential();
  TestCellType();
  TestEventCount();
  TestDriftingIsNotAvalanching();
  TestAvalancheMC();
  TestAvalancheMicroscopic();
  return TEST_SUMMARY("Multithreading.test");
}
