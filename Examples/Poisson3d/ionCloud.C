// Space-charge feedback loop: drift an ion cloud in a plane-parallel
// gap, depositing the ions' charge into the Poisson solver and updating
// the field after each time step.
#include <cmath>
#include <cstdio>
#include <vector>

#include "Garfield/AvalancheMC.hh"
#include "Garfield/ComponentPoisson3d.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

int main() {
  MediumMagboltz gas("ar", 80., "co2", 20.);
  gas.LoadIonMobility("IonMobility_Ar+_Ar.txt");

  // Plane-parallel gap.
  constexpr double gap = 0.2;   // [cm]
  constexpr double width = 0.2; // [cm]
  constexpr double vb = 2000.;  // [V]
  ComponentPoisson3d cmp;
  cmp.AddRegion(0., 0., 0., width, width, gap, &gas);
  cmp.AddElectrode(0., 0., 0., width, width, 0., vb, "cathode");
  cmp.AddElectrode(0., 0., gap, width, width, gap, 0., "anode");
  cmp.SetMeshGranularity(0.01, 0.02);
  // For distortion studies, linear elements are usually sufficient
  // and considerably faster.
  cmp.SetElementOrder(1);
  cmp.Initialise();

  Sensor sensor;
  sensor.AddComponent(&cmp);

  AvalancheMC drift;
  drift.SetSensor(&sensor);
  drift.SetDistanceSteps(2.e-3);

  // Gaussian ion cloud, represented by weighted super-particles.
  constexpr size_t nIons = 500;
  constexpr double qIon = 2.e5;  // Charge per super-particle [e].
  struct Ion {
    double x, y, z;
    bool active;
  };
  std::vector<Ion> ions;
  for (size_t i = 0; i < nIons; ++i) {
    const double x = 0.5 * width + RndmGaussian(0., 0.01);
    const double y = 0.5 * width + RndmGaussian(0., 0.01);
    const double z = 0.75 * gap + RndmGaussian(0., 0.01);
    ions.push_back({x, y, z, true});
  }

  // Time-stepped loop: drift each ion in the present field for one
  // step, deposit the charge, and update the field (one linear solve
  // per step; the factorised matrix is reused).
  constexpr double tStep = 20.;  // [ns]
  for (size_t step = 0; step < 50; ++step) {
    size_t nActive = 0;
    cmp.ClearCharge();
    for (auto& ion : ions) {
      if (!ion.active) continue;
      drift.SetTimeWindow(0., tStep);
      drift.DriftIon(ion.x, ion.y, ion.z, 0.);
      // Take the endpoint of the drift line as the new position.
      if (drift.GetIons().empty()) {
        ion.active = false;
        continue;
      }
      const auto& end = drift.GetIons().front().path.back();
      ion.x = end.x;
      ion.y = end.y;
      ion.z = end.z;
      // Ions arriving at an electrode are collected.
      if (end.z <= 1.e-4 || end.z >= gap - 1.e-4) {
        ion.active = false;
        continue;
      }
      cmp.AddCharge(ion.x, ion.y, ion.z, qIon);
      ++nActive;
    }
    cmp.Solve();
    // Monitor the field distortion at the cloud centre.
    double ex, ey, ez, v;
    Medium* medium = nullptr;
    int fstatus;
    cmp.ElectricField(0.5 * width, 0.5 * width, 0.5 * gap, ex, ey, ez, v,
                      medium, fstatus);
    std::printf("Step %3zu: %4zu active ions, Ez(centre) = %10.2f V/cm\n",
                step, nActive, ez);
    if (nActive == 0) break;
  }
  return 0;
}
