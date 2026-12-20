#include <iostream>

#include "Garfield/ComponentPoissonComsol3d.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/MicroscopicDrift.hh"

using namespace Garfield;

int main() {
  constexpr bool useGpu = true;
  MediumMagboltz gas("ar", 90., "ch4", 10.);

  // Load a periodic COMSOL cell and change the anode from 30 to 40 V.
  ComponentPoissonComsol3d field;
  ComponentPoissonComsol3d::Options opt;
  opt.periodicX = opt.periodicY = true;
  opt.useCuda = useGpu;
  opt.biasElectrodes = {{"anode", "anode.txt", 30., 30.}};
  if (!field.Initialise(opt, &gas)) return 1;
  auto ez = [&](double z) { return field.ElectricField(.03, .02, z)[2]; };
  std::cout << "30 V: " << ez(.025) << " V/cm\n";
  if (!field.SetBiasVoltage("anode", 40.)) return 1;
  std::cout << "40 V: " << ez(.025) << " V/cm\n";

  // Deposit the positive sheet (cm, elementary charges) and solve Poisson.
  if (!field.UpdateSpaceCharge(
          {{.05, 0., .05, 1.e5}, {0., .05, .05, 1.e5}, {.05, .05, .05, 1.e5}}))
    return 1;

  std::cout << "With ions: " << ez(.025) << ", " << ez(.075) << " V/cm\n";

  // Start 1024 independent electrons at 0.1 eV and drift for up to 100 ns.
  MicroscopicDrift drift(gas, field);
  drift.SetUseCuda(useGpu);
  auto electrons = drift.DriftElectrons(1024, {.03, .02, .01}, .1, 100.);

  int collected = 0;
  double time = 0.;
  for (const auto& e : electrons) {
    if (e.status == StatusCalculationAbandoned) return 1;
    if (e.status == StatusLeftDriftMedium && e.pos.z >= .1) {
      ++collected;
      time += e.t;
    }
  }
  if (!collected) return 1;
  std::cout << "At anode: " << collected << "/" << electrons.size()
            << ", mean arrival: " << time / collected << " ns\n";
}
