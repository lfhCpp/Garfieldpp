#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "Garfield/ComponentPoisson3d.hh"
#include "Garfield/MediumMagboltz.hh"

namespace {
using Clock = std::chrono::steady_clock;

struct Sample {
  double v{0.};
  double ex{0.};
  double ey{0.};
  double ez{0.};
  double wpot{0.};
  int status{0};
};

struct Result {
  double initialiseSeconds{0.};
  double chargeSolveSeconds{0.};
  double weightingSeconds{0.};
  std::vector<Sample> samples;
};

Result Run(Garfield::Medium* gas, const bool cuda, const double hmax,
           const unsigned int elementOrder) {
  constexpr double length = 0.2;  // cm
  Garfield::ComponentPoisson3d cmp;
  if (!cmp.AddRegion(0., 0., 0., length, length, length, gas, "gas")) {
    throw std::runtime_error("AddRegion failed");
  }
  if (!cmp.AddElectrode(0., 0., 0., length, length, 0., 200., "cathode") ||
      !cmp.AddElectrode(0., 0., length, length, length, length, 0., "anode")) {
    throw std::runtime_error("AddElectrode failed");
  }
  cmp.SetMeshGranularity(0.5 * hmax, hmax);
  cmp.SetMaxNumberOfCells(500000);
  cmp.SetElementOrder(elementOrder);
  cmp.SetTolerance(1.e-8);
  cmp.SetMaxIterations(40000);
  cmp.SetUseCudaSolver(cuda);
  cmp.SetSpaceCharge([](double, double, double) { return 1.e11; });

  auto t0 = Clock::now();
  if (!cmp.Initialise()) throw std::runtime_error("Initialise failed");
  Result out;
  out.initialiseSeconds = std::chrono::duration<double>(Clock::now() - t0).count();

  if (!cmp.AddCharge(0.103, 0.097, 0.111, 1.e8)) {
    throw std::runtime_error("AddCharge failed");
  }
  t0 = Clock::now();
  if (!cmp.Solve()) throw std::runtime_error("charged Solve failed");
  out.chargeSolveSeconds =
      std::chrono::duration<double>(Clock::now() - t0).count();

  t0 = Clock::now();
  if (!cmp.RequestWeightingPotential("anode")) {
    throw std::runtime_error("RequestWeightingPotential failed");
  }
  out.weightingSeconds =
      std::chrono::duration<double>(Clock::now() - t0).count();

  for (const double x : {0.061, 0.103, 0.147}) {
    for (const double y : {0.053, 0.097, 0.151}) {
      for (const double z : {0.041, 0.083, 0.127, 0.169}) {
        Sample s;
        Garfield::Medium* medium = nullptr;
        cmp.ElectricField(x, y, z, s.ex, s.ey, s.ez, s.v, medium, s.status);
        s.wpot = cmp.WeightingPotential(x, y, z, "anode");
        out.samples.push_back(s);
      }
    }
  }
  return out;
}

}  // namespace

int main(int argc, char* argv[]) {
  try {
    const double hmax = argc > 1 ? std::stod(argv[1]) : 0.03;
    const unsigned int elementOrder = argc > 2 ? std::stoul(argv[2]) : 1;
    if (hmax <= 0. || (elementOrder != 1 && elementOrder != 2) || argc > 3) {
      std::cerr << "Usage: " << argv[0] << " [hmax_cm=0.03] [element-order=1]\n";
      return 2;
    }
    Garfield::MediumMagboltz gas("ar", 80., "co2", 20.);
    const Result cpu = Run(&gas, false, hmax, elementOrder);
    const Result gpu = Run(&gas, true, hmax, elementOrder);
    if (cpu.samples.size() != gpu.samples.size()) {
      throw std::runtime_error("sample-count mismatch");
    }
    double sumE2 = 0., sumRefE2 = 0., maxE = 0.;
    double maxV = 0., maxW = 0.;
    std::size_t statusMismatch = 0;
    for (std::size_t i = 0; i < cpu.samples.size(); ++i) {
      const auto& a = cpu.samples[i];
      const auto& b = gpu.samples[i];
      const double dx = a.ex - b.ex;
      const double dy = a.ey - b.ey;
      const double dz = a.ez - b.ez;
      sumE2 += dx * dx + dy * dy + dz * dz;
      sumRefE2 += a.ex * a.ex + a.ey * a.ey + a.ez * a.ez;
      maxE = std::max({maxE, std::abs(dx), std::abs(dy), std::abs(dz)});
      maxV = std::max(maxV, std::abs(a.v - b.v));
      maxW = std::max(maxW, std::abs(a.wpot - b.wpot));
      statusMismatch += a.status != b.status;
    }
    const double relativeFieldRms = std::sqrt(sumE2 / sumRefE2);
    std::cout << std::setprecision(10)
              << "backend,cpu,cuda\n"
              << "initialise_seconds," << cpu.initialiseSeconds << ','
              << gpu.initialiseSeconds << '\n'
              << "charged_resolve_seconds," << cpu.chargeSolveSeconds << ','
              << gpu.chargeSolveSeconds << '\n'
              << "weighting_solve_seconds," << cpu.weightingSeconds << ','
              << gpu.weightingSeconds << '\n'
              << "sample_count," << cpu.samples.size() << ','
              << gpu.samples.size() << '\n'
              << "field_vector_relative_rms,0," << relativeFieldRms << '\n'
              << "field_max_component_abs_difference_V_cm,0," << maxE << '\n'
              << "potential_max_abs_difference_V,0," << maxV << '\n'
              << "weighting_potential_max_abs_difference,0," << maxW << '\n'
              << "status_mismatches,0," << statusMismatch << '\n';
    return relativeFieldRms <= 5.e-7 && maxW <= 5.e-7 &&
                   statusMismatch == 0
               ? 0
               : 5;
  } catch (const std::exception& e) {
    std::cerr << "3D CUDA Poisson pair failed: " << e.what() << '\n';
    return 2;
  }
}
