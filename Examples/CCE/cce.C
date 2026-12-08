#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "Garfield/AvalancheMC.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/ComponentGrid.hh"
#include "Garfield/ComponentTcad2d.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumSilicon.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

// Trap parameters. The introduction rate eta [cm-1] is multiplied by the
// fluence to give the concentration of the defect. The defects have to be
// listed in the same order as in the TCAD map, which is
// TrapOccupation_0(Ac), TrapOccupation_1(Ac), TrapOccupation_2(Do).
struct Defect {
  double eta;    ///< Introduction rate [cm-1].
  double xsece;  ///< Cross-section for electrons [cm2].
  double xsech;  ///< Cross-section for holes [cm2].
};
constexpr Defect defects[] = {{0.75, 5.e-15, 1.e-14},
                              {36., 1.e-16, 1.e-16},
                              {4., 2.e-14, 1.e-14}};

int main(int argc, char* argv[]) {
  // Geometric quantities.
  constexpr double pitch = 55.e-4;
  constexpr double stripWidth = pitch;
  // Centre of the read-out strip (the map covers one pitch, x = 0 - 55 um).
  constexpr double x0 = 5 * pitch / 2.;
  // Thickness of the sensor.
  constexpr double d = 200.e-4;
  // Temperature at which the TCAD field maps were computed.
  constexpr double temperature = 241.5;

  if (argc < 4) {
    std::cerr << "Usage: " << argv[0] << " mesh fluence wfield [nPairs]\n";
    return 1;
  }
  // Number of electron/hole pairs to deposit. The default corresponds to a
  // minimum-ionising particle (~80 pairs per micron along a 200 um track).
  // Reduce it for a quick test.
  const int nElectrons = argc > 4 ? std::stoi(argv[4]) : 16000;

  int k = 0;

  // Create the drift medium and a sensor.
  MediumSilicon si;
  si.SetDoping('p', 4.7e12);
  Sensor sensor;
  sensor.SetArea(0., 0., -100.e-4, 2 * x0, d, 100.e-4);

  constexpr int nSignalBins = 1000;
  constexpr double tStep = 0.02;
  sensor.SetTimeWindow(0., tStep, nSignalBins);

  // Parse the input from TCAD.
  const std::string meshTitle = argv[++k];
  const std::string grd = meshTitle + ".grd";
  const std::string dat = meshTitle + ".dat";
  const double fluence = std::stod(argv[++k]);

  // Set the temperature, load the electric field and activate the use of
  // the velocity map and of the trap occupancies.
  si.SetTemperature(temperature);
  ComponentTcad2d fm;
  if (!fm.Initialise(grd, dat)) return 1;
  // Associate the silicon bulk with the medium. 
  fm.SetMedium("Silicon", &si);
  fm.PrintRegions();
  fm.EnableTrapOccupationMap(true);
  fm.EnableVelocityMap(true);
  // Take the impact ionisation coefficients from the map as well, so that
  // multiplication is described by the same model as in the TCAD run.
  fm.EnableAlphaMap(true);
  // The map covers one pitch; repeat it along x.
  fm.EnablePeriodicityX();

  // Set the trap parameters.
  for (size_t i = 0; i < std::size(defects); ++i) {
    const auto& defect = defects[i];
    fm.SetDefect(i, defect.xsece, defect.xsech, defect.eta * fluence);
  }
  fm.PrintDefects();
  sensor.AddComponent(&fm);

  // Specify the analytical strip weighting fields.
  ComponentAnalyticField wfield1;
  wfield1.AddPlaneY(0., 0., "n");
  wfield1.AddPlaneY(d, -100., "p");
  wfield1.AddStripOnPlaneY('z', 0., x0 - 0.5 * stripWidth,
                           x0 + 0.5 * stripWidth, "centre");
  sensor.AddElectrode(&wfield1, "centre");

  ComponentAnalyticField wfield2;
  wfield2.AddPlaneY(0., 0., "n");
  wfield2.AddPlaneY(d, -100., "p");
  wfield2.AddStripOnPlaneY('z', 0., x0 - 0.5 * stripWidth - pitch,
                           x0 + 0.5 * stripWidth - pitch, "left");
  sensor.AddElectrode(&wfield2, "left");

  ComponentAnalyticField wfield3;
  wfield3.AddPlaneY(0., 0., "n");
  wfield3.AddPlaneY(d, -100., "p");
  wfield3.AddStripOnPlaneY('z', 0., x0 - 0.5 * stripWidth + pitch,
                           x0 + 0.5 * stripWidth + pitch, "right");
  sensor.AddElectrode(&wfield3, "right");

  // File with the numerical weighting field map.
  const std::string wFieldFile = argv[++k];
  std::cout << "Weighting field: " << wFieldFile << "\n";

  // Import the numerical weighting fields. The maps contain the weighting
  // field and potential of the centre strip. The neighbouring strips are
  // obtained by shifting the same map by +/- one pitch.
  const std::vector<std::pair<std::string, double> > numericElectrodes = {
      {"numericWfieldLeft", -pitch},
      {"numericWfield", 0.},
      {"numericWfieldRight", +pitch}};
  std::vector<ComponentGrid> wFields(numericElectrodes.size());
  for (size_t i = 0; i < numericElectrodes.size(); ++i) {
    const auto& [label, shift] = numericElectrodes[i];
    // Coordinates in the file are in microns. The mesh is not set up
    // explicitly; it is determined from the coordinates in the file.
    constexpr bool withPotential = true;
    if (!wFields[i].LoadWeightingField(wFieldFile, "xy", withPotential,
                                       1.e-4)) {
      return 1;
    }
    wFields[i].SetMedium(&si);
    wFields[i].SetWeightingFieldOffset(shift, 0., 0.);
    sensor.AddElectrode(&wFields[i], label);
  }

  AvalancheMC drift(&sensor);
  drift.SetDistanceSteps(1.e-4);
  drift.Print();

  // Gaussian charge deposition for better comparison with TCAD:
  // a line of charge along y, smeared in x with a sigma of 1 um.
  // Number of slices along y, and number of pairs deposited in each of them.
  int ySteps = d / 0.5e-4;
  int depDensity = nElectrons / ySteps;
  if (depDensity < 1) {
    // Fewer pairs than slices; sample y more coarsely instead.
    depDensity = 1;
    ySteps = nElectrons;
  }
  const double dy = d / ySteps;
  const double xt = x0;
  const double zt = 0.;
  std::cout << "Depositing " << ySteps * depDensity << " electron/hole pairs ("
            << depDensity << " per " << dy * 1.e4 << " um slice).\n";

  // Tally of the drift line end points.
  std::map<int, size_t> statusElectrons, statusHoles;
  int nElSum = 0;
  double yEl = 0.5 * dy;
  for (int j = 0; j < ySteps; ++j) {
    for (int l = 0; l < depDensity; ++l) {
      const double xEl = xt + RndmGaussian(0, 1e-4);
      ++nElSum;
      if (nElSum % 500 == 0) std::cout << nElSum << "\n";
      drift.AvalancheElectronHole(xEl, yEl, zt, 0.);
      for (const auto& ep : drift.GetElectrons()) {
        statusElectrons[ep.status] += ep.weight;
      }
      for (const auto& ep : drift.GetHoles()) {
        statusHoles[ep.status] += ep.weight;
      }
    }
    yEl += dy;
  }
  std::cout << nElSum << " electron/hole pairs.\n";
  std::cout << "Finished track...\n";

  // Report where the carriers ended up.
  auto report = [](const std::string& name,
                   const std::map<int, size_t>& tally) {
    size_t total = 0;
    for (const auto& [status, n] : tally) total += n;
    std::cout << "  " << name << " (" << total << "):\n";
    for (const auto& [status, n] : tally) {
      std::string what = "status " + std::to_string(status);
      if (status == StatusAttached) what = "trapped";
      if (status == StatusLeftDriftMedium) what = "left the drift medium";
      if (status == StatusLeftDriftArea) what = "left the drift area";
      if (status == StatusCalculationAbandoned) what = "abandoned";
      std::printf("    %-25s %10zu  (%6.2f %%)\n", what.c_str(), n,
                  total > 0 ? 100. * n / total : 0.);
    }
  };
  std::cout << "End points:\n";
  report("electrons", statusElectrons);
  report("holes", statusHoles);

  // Save the induced signals on the three strips. The charge-collection
  // efficiency is the charge collected within tSum, divided by the charge
  // deposited (the same definition as in the TCAD inspect script that
  // produced the reference values).
  constexpr double tSum = 19.;
  auto save = [&](const std::string& label, const std::string& tag) {
    std::ofstream outfile(meshTitle + "_" + tag + ".csv");
    // Induced current [fC / ns], integrated to give the collected charge [fC].
    double q = 0.;
    for (int i = 0; i < nSignalBins; ++i) {
      const double t = (i + 0.5) * tStep;
      const double f = sensor.GetSignal(label, i);
      if (t < tSum) q += f * tStep;
      // Convert to seconds and to amperes.
      outfile << t * 1.e-9 << "  " << 1.e-6 * f << "\n";
    }
    const double ne = std::fabs(q) / ElementaryCharge;
    std::printf("%-26s collected %10.1f electrons, CCE %6.3f\n", tag.c_str(),
                ne, ne / nElectrons);
  };
  save("left", "leftSignal_analytic");
  save("centre", "centreSignal_analytic");
  save("right", "rightSignal_analytic");
  save("numericWfieldLeft", "leftSignal_numeric");
  save("numericWfield", "centreSignal_numeric");
  save("numericWfieldRight", "rightSignal_numeric");
}
