#include <TApplication.h>
#include <TCanvas.h>
#include <TGLAnnotation.h>
#include <TGLViewer.h>
#include <TSystem.h>

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

#include "Garfield/AvalancheMC.hh"
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnsys123.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/ViewDrift.hh"
#include "Garfield/ViewFEMesh.hh"

using namespace Garfield;

// Three-dimensional (OpenGL) version of the gem_movie example: the mesh is
// drawn once, the electron/ion positions are redrawn for every time step,
// and each frame is exported from the GL viewer.

int main(int argc, char* argv[]) {
  // Number of frames can be overridden on the command line (handy for tests).
  const std::size_t nFrames = argc > 1 ? std::atoi(argv[1]) : 207;
  TApplication app("app", &argc, argv);

  // Setup the gas.
  MediumMagboltz gas("ar", 80., "co2", 20.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  gas.Initialise(true);
  // Set the Penning transfer efficiency.
  gas.EnablePenningTransfer();
  // Load the ion mobilities.
  gas.LoadIonMobility("IonMobility_Ar+_Ar.txt");

  // Load the field map.
  ComponentAnsys123 fm;
  fm.EnableDeleteBackgroundElements(false);
  fm.Initialise("ELIST.lis", "NLIST.lis", "MPLIST.lis", "PRNSOL.lis", "mm");
  fm.EnableMirrorPeriodicityX();
  fm.EnableMirrorPeriodicityY();
  fm.PrintRange();

  // Associate the gas with the corresponding field map material.
  fm.SetGas(&gas);
  fm.PrintMaterials();

  // Dimensions of the GEM [cm]
  constexpr double pitch = 0.014;

  // Create the sensor.
  Sensor sensor(&fm);
  // sensor.SetArea(-5 * pitch, -5 * pitch, -0.02, 5 * pitch, 5 * pitch, 0.025);

  AvalancheMicroscopic aval(&sensor);

  AvalancheMC drift(&sensor);
  drift.SetTimeSteps(0.05);

  TCanvas canvas("cCanvas", "", 600, 600);

  // The mesh view establishes the 3D scene (and opens the GL viewer);
  // the drift view is redrawn on top of it for every frame.
  ViewFEMesh meshView(&fm);
  meshView.SetCanvas(&canvas);
  meshView.SetArea(-pitch, -pitch, -0.02, pitch, pitch, 0.025);
  meshView.SetFillMesh(true);
  // Auto-select the display unit (um for a GEM). NB the GL viewer renders
  // 3D markers as spheres with a minimum absolute size in world units, so
  // um-scale (rather than cm-scale) scene coordinates are needed for the
  // electron/ion markers to be visible.
  meshView.EnableAutoLengthUnit();
  meshView.SetColor(0, kGray);
  meshView.SetColor(2, kGray);

  ViewDrift driftView;
  aval.EnablePlotting(&driftView);
  aval.EnableExcitationMarkers(false);
  aval.EnableIonisationMarkers(false);
  aval.EnableAttachmentMarkers(false);
  drift.EnablePlotting(&driftView);
  driftView.SetCollisionMarkerSize(6.);
  driftView.SetCanvas(&canvas);

  // Draw the mesh. This schedules the interactive GL viewer, which is
  // attached on the first event-loop iteration (hence the ProcessEvents
  // calls below).
  meshView.Plot3d();
  for (int i = 0; i < 20; ++i) {
    gSystem->ProcessEvents();
    gSystem->Sleep(10);
  }
  // Retrieve the GL viewer and set up the camera: kCameraPerspXOY looks
  // down at the x-y plane (i.e. at the GEM foil, along -z); RotateRad then
  // tilts the view by a horizontal and vertical angle (in rad) to make the
  // 3D structure visible. The camera stays put during the animation.
  // The camera stays put when the scene is updated afterwards.
  auto glv =
      canvas.HasViewer3D() ? dynamic_cast<TGLViewer*>(canvas.GetViewer3D())
                           : nullptr;
  TGLAnnotation* clock = nullptr;
  if (glv) {
    glv->SetCurrentCamera(TGLViewer::kCameraPerspXOY);
    // glv->CurrentCamera().RotateRad(0.3, -0.4);
    glv->CurrentCamera().RotateRad(-0.8, 1.2);
    // Time stamp shown in (and exported with) the GL window.
    clock = new TGLAnnotation(glv, "t = 00.0 ns", 0.05, 0.95);
    clock->SetTextSize(0.04);
    glv->RequestDraw();
  } else {
    std::cerr << "GL viewer not available; saving the canvas instead.\n";
  }
  gSystem->mkdir("frames", true);

  // Add the initial electron.
  const double x0 = 0.;
  const double y0 = 0.;
  const double z0 = 0.02;
  const double t0 = 0.;
  const double e0 = 0.1;
  aval.AddElectron(x0, y0, z0, t0, e0);

  std::vector<std::array<double, 5> > prev = {{x0, y0, z0, t0, e0}};
  double tmin = 0.;
  double dt = 0.1;
  for (std::size_t i = 0; i < nFrames; ++i) {
    if (i % 10 == 0) std::cout << "Frame " << i << "\n";
    driftView.Clear();
    if (!aval.GetElectrons().empty()) {
      aval.SetTimeWindow(tmin, tmin + dt);
      aval.ResumeAvalanche();
      std::vector<std::array<double, 5> > next;
      for (const auto& electron : aval.GetElectrons()) {
        const double x1 = electron.path.front().x;
        const double y1 = electron.path.front().y;
        const double z1 = electron.path.front().z;
        const double t1 = electron.path.front().t;
        bool existing = false;
        for (const auto& p : prev) {
          constexpr double tol = 1.e-5;
          if (fabs(x1 - p[0]) < tol && fabs(y1 - p[1]) < tol &&
              fabs(z1 - p[2]) < tol && fabs(t1 - p[3]) < tol) {
            existing = true;
            break;
          }
        }
        if (!existing) drift.AddIon(x1, y1, z1, t1);
        const double x2 = electron.path.back().x;
        const double y2 = electron.path.back().y;
        const double z2 = electron.path.back().z;
        const double t2 = electron.path.back().t;
        const double e2 = electron.path.back().energy;
        next.push_back({x2, y2, z2, t2, e2});
      }
      prev.swap(next);
    }
    if (!drift.GetIons().empty()) {
      drift.SetTimeWindow(tmin, tmin + dt);
      drift.ResumeAvalanche();
    }
    // Draw the electron/ion positions (snapshot mode); the markers drawn in
    // the previous frame are replaced, the mesh stays.
    driftView.Plot3d(false, false, true);
    canvas.Update();
    gSystem->ProcessEvents();
    char text[100];
    if (i < 100) {
      snprintf(text, 100, "t = %04.1f ns", tmin + dt);
    } else {
      snprintf(text, 100, "t = %04.2f us", 1.e-3 * (tmin + dt));
    }
    char filename[50];
    if (glv) {
      if (clock) clock->SetText(text);
      glv->RequestDraw();
      gSystem->ProcessEvents();
      // Export the frame from the GL viewer (framebuffer capture; use png
      // or jpg - the vector formats go through gl2ps, which does not render
      // transparency).
      snprintf(filename, 50, "frames/frame3d_%03zu.png", i);
      glv->SavePicture(filename);
    } else {
      snprintf(filename, 50, "frames/frame3d_%03zu.png", i);
      canvas.SaveAs(filename);
    }
    tmin += dt;
    if (i == 99) {
      dt = 10.;
      drift.SetTimeSteps(1.);
    } else if (i == 108) {
      dt = 100.;
      drift.SetTimeSteps(10.);
    }
  }

  app.Run();
}
