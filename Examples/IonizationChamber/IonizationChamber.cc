
#include <iostream>

#include "Garfield/AvalancheMC.hh"
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/ComponentGrid.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"

using namespace std;
using namespace Garfield;

int main(int argc, char* argv[]) {
  // Gas
  MediumMagboltz gas;
  gas.SetComposition("N2", 77.14, "O2", 20.70, "Ar", 0.92, "CO2", 0.04, "H2O",
                     1.20);
  gas.SetTemperature(293.15);  // [K]
  gas.SetPressure(760.);       // [Torr]
  gas.SetIonMobility({0., 1.e10}, {1.18e-9, 1.18e-9},
                     false);  // ion+ [cm2 V-1 ns-1]
  gas.SetIonMobility({0., 1.e10}, {1.44e-9, 1.44e-9},
                     true);  // ion- [cm2 V-1 ns-1]
  gas.Initialise(true);

  // Background field from plates
  double gap = 0.1;      // [cm]
  double voltage = 400;  // [V]
  ComponentAnalyticField cmp;
  cmp.SetMedium(&gas);
  cmp.AddPlaneX(0., 0.);
  cmp.AddPlaneX(gap, voltage);

  // Grid for recombination and space charge
  int nx = 10;
  int ny = 10;
  int nz = 10;
  ComponentGrid grid;
  grid.SetMesh(nx, ny, nz, 0., gap, -0.15, 0.15, -0.15, 0.15);
  grid.SetMedium(&gas);
  grid.SetUniformElectricField(0., 0., 0.);

  // Sensor using both components
  Sensor sensor;
  sensor.AddComponent(&cmp);
  sensor.AddComponent(&grid);
  // sensor.SetArea(0., -0.15, -0.15, gap, 0.15, 0.15);

  int nThreads = 4;
  // Drift classes
  AvalancheMC drift;
  drift.SetSensor(&sensor);
  drift.EnableMultithreading(nThreads);
  drift.SetTimeSteps(10);
  drift.EnableRecombination(true, 1.15e-15);  // [cm3 ns-1]
  drift.EnableDensityMap(true);

  AvalancheMicroscopic aval;
  aval.SetSensor(&sensor);
  drift.EnableMultithreading(nThreads);

  // Generating pulse
  double pulseLength = 2.e3;  // [ns]
  double beamRadius = 0.1;    // [cm]
  int nPairs = 1e4;
  size_t weight = 1e5;

  double delta = pulseLength / (nPairs - 1);
  for (int i = 0; i < nPairs; ++i) {
    float t = i * delta;
    double r0 = std::sqrt(RndmUniform()) * beamRadius;
    double phi0 = RndmUniform() * TwoPi;
    double x0 = RndmUniform() * gap;
    double y0 = r0 * sin(phi0);
    double z0 = r0 * cos(phi0);
    aval.AddElectron(x0, y0, z0, t, 0., 0., 0., 0., weight);
    drift.AddIon(x0, y0, z0, t, weight);
  }

  // Drift particles
  double dt = 10.;  // [ns]
  bool spaceCharge = true;
  int maxIter = 10000;
  double tolerance = 1e-8;
  double omega = 1.77;
  array<double, 3> BC_X0 = {1., 0., 0.}, BC_X1 = {1., 0., 0.},
                   BC_Y0 = {0., 1., 0.}, BC_Y1 = {0., 1., 0.},
                   BC_Z0 = {0., 1., 0.}, BC_Z1 = {0., 1., 0.};
  int nElectronAttached = 0;
  int nIonRecombined = 0;

  for (double t = 0.; t >= 0.; t += dt) {
    std::cout << "Drift from " << t << " to " << t + dt << " ns ..."
              << std::endl;
    std::cout << "    " << aval.GetElectrons().size() << " electrons to drift"
              << std::endl;
    std::cout << "    " << drift.GetIons().size() << " ions to drift"
              << std::endl;
    std::cout << "    " << drift.GetNegativeIons().size()
              << " negative ions to drift" << std::endl;

    // Update grid
    grid.ClearFields();
    for (const auto& p : aval.GetElectrons()) {
      const auto& p1 = p.path.back();
      if (p1.t >= t && p1.t < t + dt) {
        grid.AddElectron(p1.x, p1.y, p1.z, weight);
      }
    }
    for (const auto& p : drift.GetIons()) {
      const auto& p1 = p.path.back();
      if (p1.t >= t && p1.t < t + dt) {
        grid.AddIon(p1.x, p1.y, p1.z, weight);
      }
    }
    for (const auto& p : drift.GetNegativeIons()) {
      const auto& p1 = p.path.back();
      if (p1.t >= t && p1.t < t + dt) {
        grid.AddNegativeIon(p1.x, p1.y, p1.z, weight);
      }
    }
    if (spaceCharge) {
      grid.ComputeField(maxIter, omega, tolerance, {BC_X0, BC_X1},
                        {BC_Y0, BC_Y1}, {BC_Z0, BC_Z1});
    } else
      grid.SetUniformElectricField(0., 0., 0.);

    // Drift electrons
    aval.SetTimeWindow(t, t + dt);
    aval.ResumeAvalanche();
    for (const auto& p : aval.GetElectrons()) {
      if (p.status == StatusAttached) {
        nElectronAttached++;
        const auto& p1 = p.path.back();
        drift.AddNegativeIon(p1.x, p1.y, p1.z, p1.t, weight);
      }
    }

    // Drift ions
    drift.SetTimeWindow(t, t + dt);
    drift.ResumeAvalanche();
    for (const auto& p : drift.GetIons()) {
      if (p.status == StatusRecombined) {
        nIonRecombined++;
      }
    }

    // Check if continue
    if (aval.GetElectrons().empty() && drift.GetIons().empty() &&
        drift.GetNegativeIons().empty()) {
      break;
    }
  }

  double fef = 1 - double(nElectronAttached / nPairs);
  double cce = 1 - double(nIonRecombined / nPairs);
  double energyDeposit = nPairs * weight * gas.GetW();       // [eV]
  double volumeAir = gap * beamRadius;                       // [cm3]
  double massAir = volumeAir * gas.GetMassDensity() * 1e-3;  // [kg]
  double doseInAir =
      energyDeposit * ElementaryCharge * 1e-15 / massAir;  // [Gy]

  std::cout << "Dose in air " << doseInAir << " Gy" << std::endl;
  std::cout << "Free electron fraction (FEF) " << fef << std::endl;
  std::cout << "Charge collection efficiency (CCE) " << cce << std::endl;
}
