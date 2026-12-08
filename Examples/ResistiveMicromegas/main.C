// This exercise is based on a Garfield++ tutorial given at GDSimS (2026):
// Indico page:https://indico.cern.ch/event/1606443/overview
// Gitlab: https://gitlab.cern.ch/piet/drd1-gdsims-2026

#include <iostream>
#include <TCanvas.h>
#include <TSystem.h>
#include <TApplication.h>

#include "Garfield/ComponentComsol.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/ViewField.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/AvalancheMC.hh"
#include "Garfield/Random.hh"
#include "Garfield/ViewSignal.hh"
#include "Garfield/Shaper.hh"
#include "Garfield/TrackHeed.hh"

#define LOG(x) std::cout<<x<<std::endl

using namespace Garfield;

// Main code
int main(int argc, char * argv[]) {
  // =================================================================================
  //                                     Preamble
  // =================================================================================
  
  TApplication app("app", &argc, argv);

  constexpr bool randomPosition = true; // Randomise initial position of primary charge
  
  const std::string label[3] ={"Srip1","Strip2","Strip3"};
    
  constexpr bool enableDelayedSignal = true; // Enable the delayed signal calculation
  
  // =================================================================================
  //                                 Setup of the gas
  // =================================================================================
  
  // Setup of the gas
  MediumMagboltz gas;
  
  gas.SetComposition("ar", 93, "co2", 7);
  gas.SetTemperature(293.15);
  gas.SetPressure(760);
  gas.Initialise(true);
  // Set the Penning transfer efficiency.
  gas.EnablePenningTransfer();
  
  // Load the ion mobilities.
  // It points to the path where the table is saved. You can make a copy and scale the mobilities
  const std::string path = std::getenv("GARFIELD_INSTALL");

  gas.LoadIonMobility(path + "/share/Garfield/Data/IonMobility_Ar+_Ar.txt");
  
  // =================================================================================
  //                                 Loading field maps
  // =================================================================================
  
  // Path to get the FEM map
  const std::string mapMeshPath = "../Maps/Mesh/";
  
  // Load the field map for woven mesh
  
  ComponentComsol fmMesh;
  fmMesh.Initialise(mapMeshPath + "mesh.mphtxt", mapMeshPath + "dielectrics.dat",
                    mapMeshPath + "Potential_375.txt", "mm");
  
  fmMesh.EnableMirrorPeriodicityX();
  fmMesh.EnableMirrorPeriodicityY();
  fmMesh.PrintRange();
  
  int nMaterials = fmMesh.GetNumberOfMaterials();
  LOG("GetNumberOfMaterials = "<< nMaterials);
  for (unsigned int i = 0; i < nMaterials; ++i) {
    const double eps = fmMesh.GetPermittivity(i);
    LOG("eps = "<< eps);
    if(eps==1) fmMesh.SetMedium(i, &gas);
  }
  fmMesh.PrintMaterials();
  
  // Path to get the FEM map
  const std::string mapWPPath = "../Maps/WP/";
  // Load the field map for weighting potential
  ComponentComsol fm;
  fm.SetImportMaterial(1.); // Only importe domain that has the gas medium
  fm.Initialise(mapWPPath + "mesh.mphtxt", mapWPPath + "dielectrics.dat",
                mapWPPath + "Potential.txt", "m");
  
  fm.EnableMirrorPeriodicityX();
  fm.EnableMirrorPeriodicityY();
  fm.PrintRange();
  
  // Load the weighting potential maps
  fm.SetDynamicWeightingPotential(mapWPPath + "WPotential.txt",label[0]);
  fm.CopyWeightingPotential(label[1], label[0], 0.5, 0, 0, 0, 0, 0.);
  fm.CopyWeightingPotential(label[2], label[0], -0.5, 0, 0, 0, 0, 0.);

  // Assigning the gas to the correct domain in the FEM maps
  nMaterials = fm.GetNumberOfMaterials();
  LOG("GetNumberOfMaterials = "<< nMaterials);
  for (unsigned int i = 0; i < nMaterials; ++i) {
    const double eps = fm.GetPermittivity(i);
    LOG("eps = "<< eps);
    if(eps==1) fm.SetMedium(i, &gas);
  }
  fm.PrintMaterials();
  
  // =================================================================================
  //                                 Creating sensor object
  // =================================================================================
  
  // Creating the sensor
  Sensor sensor;
  sensor.AddComponent(&fmMesh);
  sensor.AddElectrode(&fm,label[0]);
  sensor.AddElectrode(&fm,label[1]);
  sensor.AddElectrode(&fm,label[2]);
  
  if(enableDelayedSignal) sensor.EnableDelayedSignal();
  // sensor.SetTransferFunction(transferERAM);
  
  // =================================================================================
  //                                 Plotting field map
  // =================================================================================
  
  constexpr double pitch = 128.e-4; // [cm]
  
  ViewField fieldView;
  constexpr bool plotField = true;
  if (plotField) {
    fieldView.SetSensor(&sensor);
    
    fieldView.SetPlane(0, -1, 0, 0, 0, 0);
    fieldView.SetArea(- pitch, -0., pitch, 0.023);
    
    TCanvas* cf = new TCanvas("cf", "", 600, 600);
    cf->SetLeftMargin(0.16);
    
    fieldView.SetCanvas(cf);
    fieldView.Plot("e","zcol");
  }
  
  // =================================================================================
  //                                  Signal histogram
  // =================================================================================
  
  // Make induced signal histogram
  constexpr double tmin =  0.;
  constexpr double tmax = 500; // [ns]
  constexpr unsigned int nTimeBins  = 250; // Amount of time bins for the final signal
  constexpr double tstep = (tmax - tmin) / nTimeBins;
  sensor.SetTimeWindow(tmin, tstep, nTimeBins);
  
  // Plot the signal
  constexpr bool plotSignal = true;
  TCanvas* cSignal1 = new TCanvas("cSignal1", "", 600, 600);
  TCanvas* cSignal2 = new TCanvas("cSignal2", "", 600, 600);
  TCanvas* cSignal3 = new TCanvas("cSignal3", "", 600, 600);
  ViewSignal* signalView1 = new ViewSignal(&sensor);
  ViewSignal* signalView2 = new ViewSignal(&sensor);
  ViewSignal* signalView3 = new ViewSignal(&sensor);
  if (plotSignal) {
    signalView1->SetCanvas(cSignal1);
    signalView2->SetCanvas(cSignal2);
    signalView3->SetCanvas(cSignal3);
  }
  
  // =================================================================================
  //                              Preparing transport of electrons
  // =================================================================================
  
  // Microscopic electron transport
  AvalancheMicroscopic aval;
  aval.SetSensor(&sensor);
  aval.UseWeightingPotential();
  aval.EnableSignalCalculation();
  aval.EnableMultithreading();
  
  // =================================================================================
  //                              Preparing transport of ions
  // =================================================================================
  
  // Macroscopic ion transport
  AvalancheMC drift;
  drift.SetSensor(&sensor);
  drift.SetDistanceSteps(2e-5); // cm
  drift.UseWeightingPotential();
  drift.EnableSignalCalculation();
  drift.EnableMultithreading();

  // =================================================================================
  //                                   Incident muon
  // =================================================================================
  
  TrackHeed track;
  track.SetParticle("muon");
  track.SetMomentum(70.e9);
  track.SetSensor(&sensor);
  
  // =================================================================================
  //                                 Running for N events
  // =================================================================================
  
  double x0 = 0.; // [cm]
  double y0 = 0.; // [cm]
  constexpr double z0 =  0.31;
  constexpr double t0 = 0.;

  // Creating event
  const int N = 1; // Number of events
  
  for(int i = 1; i <= N; i++){
    x0 += randomPosition ? pitch*(RndmUniform() - 0.5) : 0.; // [cm]
    y0 += randomPosition ? pitch*(RndmUniform() - 0.5) : 0.; // [cm]
    
    track.NewTrack(x0, y0, z0, 0., 0., 0., -1);
    
    LOG("-----------------------------");
    double effGain = 0.;
    LOG("  i = "<<i<<"/"<<N<<":\n");
    
    
    LOG("   x0 = "<<x0<<" [cm].");
    LOG("   y0 = "<<y0<<" [cm].");
    LOG("   z0 = "<<z0<<" [cm].");
    LOG("   t0 = "<<t0<<" [ns].\n");
    
    for (const auto& cluster : track.GetClusters()) {
      // Loop over the electrons in the cluster.
      for (const auto& electronc : cluster.electrons) {
        aval.AddElectron(electronc.x, electronc.y, electronc.z, electronc.t, electronc.e, 0, 0, 0);
        drift.AddIon(electronc.x, electronc.y, electronc.z, electronc.t);
      }
    }

    aval.ResumeAvalanche();

    auto& ions = aval.GetIons();
    drift.AddIon(ions);
    drift.ResumeAvalanche();

    const std::size_t np = aval.GetElectrons().size();
    LOG("   np = "<<np<<".");
    for (const auto& electron : aval.GetElectrons()) {
      if (electron.path.back().z <= 1e-4) effGain++;
    }
    LOG("   Effective gain = "<<effGain<<".\n");
    LOG("-----------------------------\n");

  }

  // =================================================================================
  //                          Shaping and plotting signals
  // =================================================================================
  
  Shaper shaper(1, 50., 1., "unipolar");
  sensor.SetTransferFunction(shaper);
  //sensor.ConvoluteSignals();
  //sensor.AddWhiteNoise(const double enc);

  if (plotSignal) {
    signalView1->PlotSignal(label[0], "t", "", "t");
    signalView2->PlotSignal(label[1], "t", "", "t");
    signalView3->PlotSignal(label[2], "t", "", "t");
    cSignal1->Update();
    cSignal2->Update();
    cSignal3->Update();
    gSystem->ProcessEvents();
  }
  
  // =================================================================================
  //                                       Done!
  // =================================================================================
  
  LOG("Done!");
  
  app.Run(kTRUE);
}
