// Compare the CPU and CUDA sparse-Poisson backends on the same 2D FEM problem.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "Garfield/ComponentPoisson2d.hh"
#include "Garfield/MediumMagboltz.hh"

namespace {
struct Sample {
  double v{0.};
  double ex{0.};
  double ey{0.};
  double wpot{0.};
  int status{0};
};

std::vector<Sample> Solve(Garfield::Medium* gas, const bool cuda) {
  constexpr double length = 0.2;  // cm
  Garfield::ComponentPoisson2d cmp;
  if (!cmp.AddRegion({-length, length, length, -length},
                     {0., 0., length, length}, gas, "gas")) {
    throw std::runtime_error("AddRegion failed");
  }
  if (!cmp.AddElectrode(-length, 0., length, 0., 200., "cathode") ||
      !cmp.AddElectrode(-length, length, length, length, 0., "anode")) {
    throw std::runtime_error("AddElectrode failed");
  }
  cmp.SetMeshGranularity(0.004, 0.01);
  cmp.SetTolerance(1.e-8);
  cmp.SetMaxIterations(40000);
  cmp.SetUseCudaSolver(cuda);
  cmp.SetSpaceCharge([](double, double) { return 1.e11; });
  if (!cmp.Initialise()) throw std::runtime_error("Initialise failed");
  if (!cmp.AddCharge(0.013, 0.101, 1.e8)) {
    throw std::runtime_error("AddCharge failed");
  }
  if (!cmp.Solve()) throw std::runtime_error("charged Solve failed");
  if (!cmp.RequestWeightingPotential("anode")) {
    throw std::runtime_error("RequestWeightingPotential failed");
  }

  std::vector<Sample> samples;
  for (const double x : {-0.13, -0.047, 0.013, 0.081, 0.143}) {
    for (const double y : {0.019, 0.053, 0.101, 0.149, 0.181}) {
      Sample s;
      Garfield::Medium* medium = nullptr;
      double ez = 0.;
      cmp.ElectricField(x, y, 0., s.ex, s.ey, ez, s.v, medium, s.status);
      s.wpot = cmp.WeightingPotential(x, y, 0., "anode");
      samples.push_back(s);
    }
  }
  return samples;
}
}  // namespace

int main() {
  try {
    Garfield::MediumMagboltz gas("ar", 80., "co2", 20.);
    const auto cpu = Solve(&gas, false);
    const auto cuda = Solve(&gas, true);
    if (cpu.size() != cuda.size()) return 2;
    double sumE2 = 0., sumRefE2 = 0., maxE = 0., maxV = 0., maxW = 0.;
    std::size_t statusMismatches = 0;
    for (std::size_t i = 0; i < cpu.size(); ++i) {
      const double dx = cpu[i].ex - cuda[i].ex;
      const double dy = cpu[i].ey - cuda[i].ey;
      sumE2 += dx * dx + dy * dy;
      sumRefE2 += cpu[i].ex * cpu[i].ex + cpu[i].ey * cpu[i].ey;
      maxE = std::max({maxE, std::abs(dx), std::abs(dy)});
      maxV = std::max(maxV, std::abs(cpu[i].v - cuda[i].v));
      maxW = std::max(maxW, std::abs(cpu[i].wpot - cuda[i].wpot));
      statusMismatches += cpu[i].status != cuda[i].status;
    }
    const double fieldRms = std::sqrt(sumE2 / sumRefE2);
    std::cout << std::setprecision(10)
              << "field_vector_relative_rms " << fieldRms << '\n'
              << "field_max_component_difference_V_cm " << maxE << '\n'
              << "potential_max_difference_V " << maxV << '\n'
              << "weighting_potential_max_difference " << maxW << '\n'
              << "status_mismatches " << statusMismatches << '\n';
    return fieldRms <= 5.e-7 && maxW <= 5.e-7 && statusMismatches == 0 ? 0 : 5;
  } catch (const std::exception& e) {
    std::cerr << "2D CUDA Poisson pair failed: " << e.what() << '\n';
    return 2;
  }
}
