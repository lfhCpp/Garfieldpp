// Check the analytic solution and reuse one drift object across field updates.
#include <cmath>
#include <iostream>
#include <stdexcept>

#include "Garfield/ComponentPoissonComsol3d.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/MicroscopicDrift.hh"

using namespace Garfield;
int main() {
  MediumMagboltz gas("ar", 90., "ch4", 10.);
  ComponentPoissonComsol3d field;
  ComponentPoissonComsol3d::Options opt;
  opt.periodicX = opt.periodicY = true;
  opt.useCuda = true;
  opt.biasElectrodes = {{"anode", "anode.txt", 30., 30.}};
  if (!field.Initialise(opt, &gas)) return 1;
  auto check = [&](double below, double above) {
    for (double x : {.03, .13, -.07}) {
      for (double z : {.025, .075}) {
        auto e = field.ElectricField(x, .02, z);
        if (!(std::abs(e[0]) + std::abs(e[1]) +
                  std::abs(e[2] - (z < .05 ? below : above)) <
              1.e-4))
          throw std::runtime_error("Field mismatch");
      }
    }
  };
  MicroscopicDrift drift(gas, field);
  auto arrival = [&]() {
    double time = 0.;
    int hits = 0;
    // Start in the adjacent periodic cell and cross the ion sheet.
    for (auto& e : drift.DriftElectrons(128, {.13, .02, .01}, .1, 100.)) {
      if (e.status == StatusCalculationAbandoned)
        throw std::runtime_error("Lost track");
      if (e.status == StatusLeftDriftMedium && e.pos.z >= .1) {
        time += e.t;
        ++hits;
      }
    }
    if (!hits) throw std::runtime_error("No electrons reached the anode");
    return time / hits;
  };
  check(-300., -300.);
  drift.SetUseCuda();
  const double original = arrival();
  if (!field.SetBiasVoltage("anode", 40.)) return 1;
  check(-400., -400.);
  const double bias = arrival();
  if (!field.UpdateSpaceCharge(
          {{.05, 0., .05, 1.e5}, {0., .05, .05, 1.e5}, {.05, .05, .05, 1.e5}}))
    return 1;
  const double jump = 3.e5 * ElementaryCharge / (2. * .01 * VacuumPermittivity);
  check(-400. - jump, -400. + jump);
  const double charged = arrival();
  if (!field.UpdateSpaceCharge({})) return 1;
  check(-400., -400.);
  const double restored = arrival();
  drift.SetUseCuda(false);
  const double cpu = arrival();
  std::cout << "Mean arrival (ns) " << original << " " << bias << " " << charged
            << " " << restored << " CPU " << cpu << "\n";
  return original != bias && bias != charged &&
                 std::abs(bias - restored) < 1.e-6 &&
                 std::abs(cpu - bias) < .1 * bias
             ? 0
             : 1;
}
