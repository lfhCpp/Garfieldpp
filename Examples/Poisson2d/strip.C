#include <TApplication.h>
#include <TCanvas.h>
#include <TSystem.h>

#include <cstdio>
#include <fstream>
#include <iostream>

#include "Garfield/AvalancheMC.hh"
#include "Garfield/ComponentPoisson2d.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumSilicon.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
#include "Garfield/ViewDrift.hh"
#include "Garfield/ViewField.hh"

using namespace Garfield;

// Planar silicon strip sensor, as in Examples/Silicon/planar.C,
// but with drift field and weighting field computed using the
// built-in two-dimensional Poisson solver instead of the
// parameterised (linear) electric field and the analytic
// weighting field.

int main(int argc, char* argv[]) {
  TApplication app("app", &argc, argv);

  // Define the medium.
  MediumSilicon si;
  si.SetTemperature(293.);

  // Sensor thickness [cm]
  constexpr double d = 100.e-4;
  // Strip pitch [cm] and width [cm].
  constexpr double pitch = 55.e-4;
  constexpr double sw = 50.e-4;

  // Bias voltage [V]
  constexpr double vbias = -50.;
  // Depletion voltage [V]
  constexpr double vdep = -20.;
  // Acceptor concentration [cm-3] corresponding to the depletion voltage.
  constexpr double eps = 11.9 * VacuumPermittivity;
  constexpr double na = 2. * eps * (-vdep) / (ElementaryCharge * d * d);
  std::cout << "Acceptor concentration: " << na << " cm-3\n";

  // Set up the field solver. The domain covers the readout strip and its
  // two neighbours (kept at the same potential, but not read out);
  // mirror periodicity continues the strip pattern beyond.
  ComponentPoisson2d fm;
  const double xmax = 1.5 * pitch;
  fm.AddRegion({-xmax, xmax, xmax, -xmax}, {0., 0., d, d}, &si, "bulk");
  fm.SetDoping("bulk", 0., na);
  fm.AddElectrode(-xmax, 0., xmax, 0., vbias, "back");
  fm.AddElectrode(-0.5 * sw, d, 0.5 * sw, d, 0., "strip");
  fm.AddElectrode(-pitch - 0.5 * sw, d, -pitch + 0.5 * sw, d, 0., "front");
  fm.AddElectrode(pitch - 0.5 * sw, d, pitch + 0.5 * sw, d, 0., "front");
  // Positive oxide charge at the Si-SiO2 interface in the gaps between
  // the strips (typical value for an irradiated oxide).
  constexpr double qox = 1.e11;  // [e / cm2]
  fm.AddInterfaceCharge(-pitch + 0.5 * sw, d, -0.5 * sw, d, qox);
  fm.AddInterfaceCharge(0.5 * sw, d, pitch - 0.5 * sw, d, qox);
  fm.AddInterfaceCharge(-xmax, d, -pitch - 0.5 * sw, d, qox);
  fm.AddInterfaceCharge(pitch + 0.5 * sw, d, xmax, d, qox);
  fm.EnableMirrorPeriodicityX();
  fm.SetMeshGranularity(0.5e-4, 2.5e-4);
  if (!fm.Initialise()) return 1;

  // Compare the drift field along the strip centre with the linear
  // parameterisation used in Examples/Silicon/planar.C.
  std::cout << "      y [um]   Ey (solver)   Ey (linear param.) [V/cm]\n";
  for (int i = 0; i <= 10; ++i) {
    const double y = (i + 0.5) * d / 12.;
    double ex = 0., ey = 0., ez = 0.;
    Medium* medium = nullptr;
    int status = 0;
    fm.ElectricField(0., y, 0., ex, ey, ez, medium, status);
    const double eyLinear = (vbias - vdep) / d + 2 * y * vdep / (d * d);
    std::printf("%12.1f %13.1f %13.1f\n", y * 1.e4, ey, eyLinear);
  }

  // Create a sensor.
  Sensor sensor(&fm);
  // Restrict the drift region to the solved cell
  // (the component itself is unbounded along x due to the periodicity).
  sensor.SetArea(-xmax, 0., -1., xmax, d, 1.);
  const std::string label = "strip";
  sensor.AddElectrode(&fm, label);

  // Plot the drift field if requested.
  constexpr bool plotField = true;
  if (plotField) {
    ViewField* fieldView = new ViewField(&sensor);
    fieldView->SetArea(-0.5 * d, 0, 0.5 * d, d);
    fieldView->PlotContour("ey");
  }
  // Plot the weighting potential if requested.
  constexpr bool plotWeightingField = true;
  if (plotWeightingField) {
    ViewField* wfieldView = new ViewField(&fm);
    wfieldView->SetArea(-0.5 * d, 0, 0.5 * d, d);
    wfieldView->PlotContourWeightingField(label, "v");
  }

  // Set the time bins.
  const std::size_t nTimeBins = 1000;
  const double tmin = 0.;
  const double tmax = 10.;
  const double tstep = (tmax - tmin) / nTimeBins;
  sensor.SetTimeWindow(tmin, tstep, nTimeBins);

  // Set up Heed.
  TrackHeed track(&sensor);
  // Set the particle type and momentum [eV/c].
  track.SetParticle("pion");
  track.SetMomentum(180.e9);

  // Simulate electron/hole drift lines using MC integration.
  AvalancheMC drift(&sensor);
  // Use steps of 1 micron.
  drift.SetDistanceSteps(1.e-4);

  // Plot the signal if requested.
  constexpr bool plotSignal = true;
  TCanvas* cSignal = nullptr;
  if (plotSignal) {
    cSignal = new TCanvas("cSignal", "", 600, 600);
  }

  constexpr bool plotDrift = true;
  ViewDrift* driftView = nullptr;
  TCanvas* cDrift = nullptr;
  if (plotDrift) {
    cDrift = new TCanvas("cDrift", "", 600, 600);
    driftView = new ViewDrift();
    driftView->SetArea(-0.5 * d, 0, -0.5 * d, 0.5 * d, d, 0.5 * d);
    driftView->SetCanvas(cDrift);
    track.EnablePlotting(driftView);
  }
  // Flag to randomise the position of the track.
  constexpr bool smearx = true;
  constexpr std::size_t nEvents = 10;
  // Flag to save the signal to a file.
  constexpr bool writeSignal = true;
  for (std::size_t i = 0; i < nEvents; ++i) {
    if (plotDrift) driftView->Clear();
    // Reset the signal.
    sensor.ClearSignal();
    if (i % 10 == 0) std::cout << i << "/" << nEvents << "\n";
    // Simulate a charged-particle track.
    double xt = 0.;
    if (smearx) xt = -0.5 * pitch + RndmUniform() * pitch;
    track.NewTrack(xt, 0, 0, 0, 0, 1, 0);
    // Retrieve the clusters along the track.
    for (const auto& cluster : track.GetClusters()) {
      // Loop over the electrons in the cluster.
      for (const auto& electron : cluster.electrons) {
        // Simulate the electron and hole drift lines.
        if (plotDrift) {
          drift.DisablePlotting();
          if (RndmUniform() < 0.01) drift.EnablePlotting(driftView);
        }
        drift.DriftElectron(electron.x, electron.y, electron.z, electron.t);
        drift.DriftHole(electron.x, electron.y, electron.z, electron.t);
      }
    }
    if (plotSignal) {
      sensor.PlotSignal(label, cSignal);
      cSignal->Update();
      gSystem->ProcessEvents();
    }
    if (plotDrift) {
      constexpr bool twod = true;
      driftView->Plot(twod);
      cDrift->Update();
      gSystem->ProcessEvents();
    }
    // Save the induced current signal to a file.
    if (writeSignal) {
      char filename[50];
      snprintf(filename, 50, "signal_%05zu.txt", i);
      std::ofstream outfile;
      outfile.open(filename, std::ios::out);
      for (std::size_t j = 0; j < nTimeBins; ++j) {
        const double t = (j + 0.5) * tstep;
        const double f = sensor.GetSignal(label, j);
        const double fe = sensor.GetElectronSignal(label, j);
        const double fh = sensor.GetIonSignal(label, j);
        outfile << t << "  " << f << "  " << fe << "  " << fh << "\n";
      }
      outfile.close();
    }
  }

  if (plotSignal || plotDrift || plotField || plotWeightingField) {
    app.Run();
  }
}
