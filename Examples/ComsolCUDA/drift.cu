#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "Garfield/ComponentPoissonComsol3d.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/MicroscopicBatch.cuh"

using namespace Garfield;
using Batch = MicroscopicBatch;

// A uniform ion sheet makes Ez constant on each side. Coordinates are in cm.
struct Gap {
  double below, above;
  __host__ __device__ int operator()(Batch::Vec p, int&, Batch::Vec& e) const {
    e = {0., 0., p.z < .05 ? below : above};
    return p.z > 0. && p.z < .1;
  }
};

int main() {
  // 1. Import one periodic 1 mm cell. The bottom plate is grounded.
  MediumMagboltz gas("ar", 90., "ch4", 10.);
  ComponentPoissonComsol3d field;
  ComponentPoissonComsol3d::Options opt;
  opt.periodicX = opt.periodicY = true;
  opt.useCuda = true;
  opt.biasElectrodes = {{"anode", "anode.txt", 30., 30.}};
  if (!field.Initialise(opt, &gas)) return 1;

  // 2. Change only the anode. Sample the field in V/cm.
  auto ez = [&](double z, double x = .03) {
    double ex, ey, e;
    Medium* medium = nullptr;
    int status;
    field.ElectricField(x, .02, z, ex, ey, e, medium, status);
    if (status || medium != &gas) throw std::runtime_error("Outside gas");
    return e;
  };
  const double initial = ez(.025);
  std::cout << "30 V: " << initial << " V/cm\n";
  if (!field.SetBiasVoltage("anode", 40.)) return 1;
  const double bias = ez(.025);
  std::cout << "40 V: " << bias << " V/cm\n";

  // 3. Integrate the sheet over two quadratic triangles using edge midpoints.
  // Periodic edges coincide, leaving three equal loads of 100000 ions each.
  if (!field.UpdateSpaceCharge(
          {{.05, 0., .05, 1.e5}, {0., .05, .05, 1.e5}, {.05, .05, .05, 1.e5}}))
    return 1;
  const Gap gap{ez(.025), ez(.075)};
  std::cout << "With ions: " << gap.below << ", " << gap.above << " V/cm\n";

  // Verify the sheet jump sigma/epsilon and a neighbouring periodic cell.
  const double halfJump =
      3.e5 * ElementaryCharge / (2. * .01 * VacuumPermittivity);
  auto close = [](double a, double b) { return std::abs(a - b) < 1.e-4; };
  if (!close(initial, -300.) || !close(bias, -400.) ||
      !close(gap.below, bias - halfJump) ||
      !close(gap.above, bias + halfJump) || !close(ez(.025, .13), gap.below))
    return 1;

  // 4. Drift independent electrons in the corrected field without avalanche.
  MicroscopicBatch tables(gas);
  CudaMicroscopicBatch gpu(tables);
  std::vector<Batch::Electron> electrons;
  for (int i = 0; i < 1024; ++i)
    electrons.push_back(Batch::Seed({.03, .02, .01}, .1, i));
  gpu.DriftElectronsBatch(electrons, gap, 100.);
  int collected = 0;
  double time = 0.;
  for (const auto& e : electrons) {
    if (e.status == StatusCalculationAbandoned) return 1;
    if (e.status == StatusLeftDriftMedium && e.pos.z >= .1) {
      ++collected;
      time += e.t;
    }
  }
  std::cout << "At anode: " << collected << "/" << electrons.size() << '\n';
  if (!collected) return 1;
  std::cout << "Mean arrival: " << time / collected << " ns\n";
}
