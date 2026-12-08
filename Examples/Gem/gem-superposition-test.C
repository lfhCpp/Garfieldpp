#include <TApplication.h>
#include <TCanvas.h>

#include <iostream>

#include "Garfield/AvalancheMC.hh"
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnsys123.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/ViewDrift.hh"
#include "Garfield/ViewFEMesh.hh"
#include "Garfield/ViewField.hh"

using namespace Garfield;

int main(int argc, char* argv[]) {
  TApplication app("app", &argc, argv);

  // Setup the gas.
  MediumMagboltz gas("ar", 80., "co2", 20.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  gas.Initialise(true);
  // Set the Penning transfer efficiency.
  constexpr double rPenning = 0.51;
  constexpr double lambdaPenning = 0.;
  gas.EnablePenningTransfer(rPenning, lambdaPenning, "ar");
  // Load the ion mobilities.
  gas.LoadIonMobility("IonMobility_Ar+_Ar.txt");

  // Load the various field maps.
  // - - - - - - - - - - - - - - -
  std::string elistStr  = "../fm-superposition/ELIST.lis";
  std::string nlistStr  = "../fm-superposition/NLIST.lis";
  std::string mplistStr = "../fm-superposition/MPLIST.lis";
  std::string prnsolCATStr = "../fm-superposition/WSOL_CAT.lis";
  std::string prnsolTOPStr = "../fm-superposition/WSOL_TOP.lis";
  std::string prnsolBOTStr = "../fm-superposition/WSOL_BOT.lis";
  std::string prnsolROBStr = "../fm-superposition/WSOL_ROB.lis";


  // 1) Field due to 1V on cathode
  ComponentAnsys123 fm_cathode;     
  fm_cathode.Initialise(elistStr, nlistStr, mplistStr, prnsolCATStr, "mm");
  fm_cathode.EnableMirrorPeriodicityX();
  fm_cathode.EnableMirrorPeriodicityY();
  fm_cathode.SetGas(&gas);
  fm_cathode.PrintRange();
  // 2) Field due to 1V on gem top
  ComponentAnsys123 fm_gemtop;     
  fm_gemtop.Initialise(elistStr, nlistStr, mplistStr, prnsolTOPStr, "mm");
  fm_gemtop.EnableMirrorPeriodicityX();
  fm_gemtop.EnableMirrorPeriodicityY();
  fm_gemtop.SetGas(&gas);
  fm_gemtop.PrintRange();
  // 3) Field due to 1V on gem bottom
  ComponentAnsys123 fm_gembot;     
  fm_gembot.Initialise(elistStr, nlistStr, mplistStr, prnsolBOTStr, "mm");
  fm_gembot.EnableMirrorPeriodicityX();
  fm_gembot.EnableMirrorPeriodicityY();
  fm_gembot.SetGas(&gas);
  fm_gembot.PrintRange();
  // 3) Field due to 1V on anode
  ComponentAnsys123 fm_anode;     
  fm_anode.Initialise(elistStr, nlistStr, mplistStr, prnsolROBStr, "mm");
  fm_anode.EnableMirrorPeriodicityX();
  fm_anode.EnableMirrorPeriodicityY();
  fm_anode.SetGas(&gas);
  fm_anode.PrintRange();
  // Scale to the right potentials
  fm_cathode.ScalePotential(-200.);
  fm_gemtop.ScalePotential(-150.);
  fm_gembot.ScalePotential(150.);
  fm_anode.ScalePotential(350.);
  // Create the sensor.
  Sensor sensor;
  sensor.AddComponent(&fm_cathode);
  sensor.AddComponent(&fm_gemtop);
  sensor.AddComponent(&fm_gembot);
  sensor.AddComponent(&fm_anode);
  // Dimensions of the GEM [cm]
  constexpr double pitch = 0.014;
  // Set Dimensions of the Sensor
  sensor.SetArea(-5 * pitch, -5 * pitch, -0.01, 5 * pitch, 5 * pitch, 0.025);
  


  ViewField fieldView;
  ViewFEMesh meshView;
  constexpr bool plotField = true;
  if (plotField) {
    fieldView.SetSensor(&sensor);
    // Set the normal vector of the viewing plane (xz plane).
    fieldView.SetPlane(0, -1, 0, 0, 0, 0);
    // Set the plot limits in the current viewing plane.
    fieldView.SetArea(-0.5 * pitch, -0.02, 0.5 * pitch, 0.02);
    fieldView.EnableAutoLengthUnit();
    fieldView.SetVoltageRange(-160., 160.);
    TCanvas* cf = new TCanvas("cf", "", 600, 600);
    cf->SetLeftMargin(0.16);
    fieldView.SetCanvas(cf);
    fieldView.Plot("v","colz");

    meshView.SetComponent(&fm_cathode);
    meshView.SetCanvas(cf);
    meshView.MatchView(fieldView);
    meshView.SetFillMesh(true);
    meshView.SetColor(2, kGray);
    meshView.Plot(true);
  }



  AvalancheMicroscopic aval(&sensor);
  AvalancheMC drift(&sensor);
  drift.SetDistanceSteps(2.e-4);

  ViewDrift driftView;
  constexpr bool plotDrift = true;
  if (plotDrift) {
    // Plot every tenth collision.
    aval.EnablePlotting(&driftView, 10);
    drift.EnablePlotting(&driftView);
  }

  // Count the total number of ions produced the back-flowing ions.
  std::size_t nTotal = 0;
  std::size_t nBF = 0;
  constexpr std::size_t nEvents = 10;
  for (std::size_t i = 0; i < nEvents; ++i) {
    std::cout << i << "/" << nEvents << "\n";
    // Randomize the initial position.
    const double x0 = -0.5 * pitch + RndmUniform() * pitch;
    const double y0 = -0.5 * pitch + RndmUniform() * pitch;
    const double z0 = 0.02;
    const double t0 = 0.;
    const double e0 = 0.1;
    aval.AvalancheElectron(x0, y0, z0, t0, e0, 0., 0., 0.);
    int ne = 0, ni = 0;
    aval.GetAvalancheSize(ne, ni);
    for (const auto& electron : aval.GetElectrons()) {
      const auto& p0 = electron.path[0];
      drift.DriftIon(p0.x, p0.y, p0.z, p0.t);
      ++nTotal;
      const auto& endpoint = drift.GetIons().front().path.back();
      if (endpoint.z > 0.005) ++nBF;
    }
  }
  std::cout << "Fraction of back-flowing ions: " << double(nBF) / double(nTotal)
            << "\n";
  if (plotDrift) {
    TCanvas* cd = new TCanvas();
    constexpr bool plotMesh = true;
    if (plotMesh) {
      meshView.SetCanvas(cd);
      meshView.SetComponent(&fm_cathode);
      constexpr bool twod = true;
      // x-z projection.
      meshView.SetPlane(0, -1, 0, 0, 0, 0);
      if (twod) {
        meshView.SetArea(-2 * pitch, -0.02, 2 * pitch, 0.02);
      } else {
        meshView.SetArea(-0.5 * pitch, -0.5 * pitch, -0.02, 0.5 * pitch,
                         0.5 * pitch, 0.02);
      }
      meshView.EnableAutoLengthUnit();
      meshView.SetFillMesh(true);
      meshView.SetColor(0, kGray);
      // Set the color of the kapton.
      meshView.SetColor(2, kYellow + 3);
      meshView.EnableAxes();
      const bool outline = twod ? false : true;
      meshView.Plot(twod, outline);
      // Overlay the drift lines on the mesh, reusing its viewing plane/area.
      driftView.SetCanvas(meshView.GetCanvas());
      driftView.MatchView(meshView);
      driftView.Plot(twod, false);
    } else {
      driftView.SetPlane(0, -1, 0, 0, 0, 0);
      driftView.SetArea(-2 * pitch, -0.02, 2 * pitch, 0.02);
      driftView.SetCanvas(cd);
      constexpr bool twod = true;
      driftView.Plot(twod);
    }
  }


  // Load Reference Component
  ComponentAnsys123 fm_reference;     
  fm_reference.Initialise("ELIST.lis", "NLIST.lis", "MPLIST.lis", "PRNSOL.lis", "mm");

  ViewField fieldViewRef;
  ViewField fieldViewSum;
  if (plotField) {
    fieldViewRef.SetComponent(&fm_reference);
    // Set the normal vector of the viewing plane (xz plane).
    fieldViewRef.SetPlane(0, -1, 0, 0, 0, 0);
    // Set the plot limits in the current viewing plane.
    fieldViewRef.SetArea(-0.5 * pitch, -0.02, 0.5 * pitch, 0.02);
    fieldViewRef.EnableAutoLengthUnit();
    fieldViewRef.SetVoltageRange(-200., 350.);
    TCanvas* cfref = new TCanvas("cfref", "", 600, 600);
    cfref->SetLeftMargin(0.16);
    fieldViewRef.SetCanvas(cfref);
    fieldViewRef.PlotProfile(0.0, 0.0, -0.1, 0.0, 0.0, 0.1, "v");
    // - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    fieldViewSum.SetSensor(&sensor);
    // Set the normal vector of the viewing plane (xz plane).
    fieldViewSum.SetPlane(0, -1, 0, 0, 0, 0);
    // Set the plot limits in the current viewing plane.
    fieldViewSum.SetArea(-0.5 * pitch, -0.02, 0.5 * pitch, 0.02);
    fieldViewSum.EnableAutoLengthUnit();
    fieldViewSum.SetVoltageRange(-200., 350.);
    TCanvas* cfsum = new TCanvas("cfsum", "", 600, 600);
    cfsum->SetLeftMargin(0.16);
    fieldViewSum.SetCanvas(cfsum);
    fieldViewSum.PlotProfile(0.0, 0.0, -0.1, 0.0, 0.0, 0.1, "v");
  }


  
  app.Run();
}
