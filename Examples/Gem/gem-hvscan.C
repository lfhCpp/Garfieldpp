#include <TApplication.h>
#include <TPaveStats.h>
#include <TStyle.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TString.h>
#include <TH1.h>
#include <TF1.h>
#include <TPad.h>

#include <iostream>
#include <vector>
#include <algorithm>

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

  // ROOT Style settings
  // - - - - - - - - - - -
  gStyle->SetOptStat(1111);
  gStyle->SetOptFit(1111);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);


  // Setup the gas.
  // - - - - - - - - - - - - - - - - - - - -
  MediumMagboltz gas("ar", 70., "co2", 30.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  gas.Initialise(true);
  // Set the Penning transfer efficiency.
  gas.EnablePenningTransfer();
  // Load the ion mobilities.
  gas.LoadIonMobility("IonMobility_Ar+_Ar.txt");

  // Load the various field maps.
  // - - - - - - - - - - - - - - - - - - - - - - - - - - -
  std::string elistStr     = "../fm-superposition/ELIST.lis";
  std::string nlistStr     = "../fm-superposition/NLIST.lis";
  std::string mplistStr    = "../fm-superposition/MPLIST.lis";
  std::string prnsolCATStr = "../fm-superposition/WSOL_CAT.lis";
  std::string prnsolTOPStr = "../fm-superposition/WSOL_TOP.lis";
  std::string prnsolBOTStr = "../fm-superposition/WSOL_BOT.lis";
  std::string prnsolROBStr = "../fm-superposition/WSOL_ROB.lis";

  // Declare ComponentAnsys123 objects for each field map 
  ComponentAnsys123 fm_cathode, fm_gemtop, fm_gembot, fm_anode;
  // 1) Field due to 1V on cathode
  fm_cathode.Initialise(elistStr, nlistStr, mplistStr, prnsolCATStr, "mm");
  fm_cathode.EnableMirrorPeriodicityX();
  fm_cathode.EnableMirrorPeriodicityY();
  fm_cathode.SetGas(&gas);
  // 2) Field due to 1V on gem top     
  fm_gemtop.Initialise(elistStr, nlistStr, mplistStr, prnsolTOPStr, "mm");
  fm_gemtop.EnableMirrorPeriodicityX();
  fm_gemtop.EnableMirrorPeriodicityY();
  fm_gemtop.SetGas(&gas);
  // 3) Field due to 1V on gem bottom     
  fm_gembot.Initialise(elistStr, nlistStr, mplistStr, prnsolBOTStr, "mm");
  fm_gembot.EnableMirrorPeriodicityX();
  fm_gembot.EnableMirrorPeriodicityY();
  fm_gembot.SetGas(&gas);
  // 3) Field due to 1V on anode     
  fm_anode.Initialise(elistStr, nlistStr, mplistStr, prnsolROBStr, "mm");
  fm_anode.EnableMirrorPeriodicityX();
  fm_anode.EnableMirrorPeriodicityY();
  fm_anode.SetGas(&gas);

 
  // Sample E-field along center of the hole
  // - - - - - - - - - - - - - - - - - - - -
  TCanvas* cf = new TCanvas("cf", "", 600, 600);
  cf->SetLeftMargin(0.16);
  // Sample the field in the center of the hole, along the z-axis
  const int npoints = 301;
  std::vector<double> points(npoints);
  double start = -0.015, step = 0.030 / npoints;
  std::generate(points.begin(), points.end(), [=, i = 0]() mutable { return start + i++ * step; });

  
  // Plot Gain as function of voltage configuration
  // - - - - - - - - - - - - - - - - - - - - - - - -
  const int nvoltage = 9;
  std::vector<double> x_volt        = {50, 100, 150, 200, 250, 300, 350, 400, 450};
  std::vector<double> y_totgain     = {1., 1., 1., 1., 1., 1., 1., 1., 1.};
  std::vector<double> y_totgainerr  = {0., 0., 0., 0., 0., 0., 0., 0., 0.};
  std::vector<double> y_effgain     = {1., 1., 1., 1., 1., 1., 1., 1., 1.};
  std::vector<double> y_effgainerr  = {0., 0., 0., 0., 0., 0., 0., 0., 0.};

  // vector of histograms to store the avalanche size distributions for each voltage configuration
  std::vector<TH1F*> h1_vec(nvoltage);
  std::vector<TH1F*> h2_vec(nvoltage);
  for (int i = 0; i < nvoltage; ++i) {
    // Generate a unique name for each histogram (e.g., "h_0", "h_1", ...)
    TString h1Name = Form("TotGain_%.0f_V", x_volt[i]);
    TString h1Title = Form("Total Gain for #Delta V = %.0f V", x_volt[i]);
    h1_vec[i] = new TH1F(h1Name, h1Title, 125, 0, 125);
    TString h2Name = Form("EffGain_%.0f_V", x_volt[i]);
    TString h2Title = Form("Effective Gain for #Delta V = %.0f V", x_volt[i]);
    h2_vec[i] = new TH1F(h2Name, h2Title, 125, 0, 125);
  }


  // Create Sensor for each voltage configuration in a loop
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  // 50V, 100V, 150V, 200V, 250V, 300V, 350V, 400V
  // Drift Field:     0.5kV/cm = 50V across 1mm    | 3kV/cm = 300V across 1mm
  // Induction Field: 2.0kV/cm = 200V across 1mm   | 5kV/cm = 500V across 1mm
  
  // For reference: voltages applied in gem example:
  double cathodeVoltage = -200.;
  double gemTopVoltage = -150.;
  double gemBottomVoltage = 150.;
  double anodeVoltage = 350.;

  for (int i = 0; i < nvoltage; i++) {
    gemTopVoltage = -1 * 50*(i+1)/2;
    gemBottomVoltage = 50*(i+1)/2;
    cathodeVoltage = gemTopVoltage - 300;
    anodeVoltage = gemBottomVoltage + 500;

    // Scale to the right potentials
    fm_cathode.ScalePotential(cathodeVoltage);
    fm_gemtop.ScalePotential(gemTopVoltage);
    fm_gembot.ScalePotential(gemBottomVoltage);
    fm_anode.ScalePotential(anodeVoltage);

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
  
    // Query electric field along the z-axis in the center of the hole
    std::vector<double> ez_values(npoints);
    for (int j = 0; j < npoints; j++) {
      double ex = 0.0, ey = 0.0, ez = 0.0, v = 0.0;
      Medium* m = nullptr;
      int status = 0;
      sensor.ElectricField(0.0, 0.0, points[j], ex, ey, ez, v, m, status);
      ez_values[j] = ez;
    }
    TGraph* graph = new TGraph(npoints, points.data(), ez_values.data());
    graph->SetMarkerColor(kBlue-4+i);
    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(0.5);
    cf->cd();
    if(i==0) { graph->Draw("AP"); } 
    else { graph->Draw("P SAME"); }
    cf->Update();
    graph->GetXaxis()->SetRangeUser(-0.015, 0.015);
    graph->GetXaxis()->SetTitle("z [cm]");
    graph->GetYaxis()->SetRangeUser(0,60000);
    graph->GetYaxis()->SetTitle("E [V/cm]");
    cf->Modified();
    cf->Update();
    cf->SaveAs("efield_vs_z.png");

    // Create the avalanche and drift objects
    AvalancheMicroscopic aval(&sensor);
    constexpr std::size_t nEvents = 1000;
    for (std::size_t j = 0; j < nEvents; ++j) {
      if(j%100==0) std::cout << "GEM Voltage "<< x_volt[i] << "V | Event " << j << "/" << nEvents << "\n";
      // Randomize the initial position.
      const double x0 = -0.5 * pitch + RndmUniform() * pitch;
      const double y0 = -0.5 * pitch + RndmUniform() * pitch;
      const double z0 = 0.02;
      const double t0 = 0.;
      const double e0 = 0.1;
      aval.AvalancheElectron(x0, y0, z0, t0, e0, 0., 0., 0.);
      int ne = 0, ni = 0;
      aval.GetAvalancheSize(ne, ni);
      h1_vec[i]->Fill(ne);

      int nEleOnReadout = 0;
      for (const auto& electron : aval.GetElectrons()) {
	const auto& endpoint = electron.path.back();
	if (endpoint.z < -0.0095) ++nEleOnReadout;
      }
      h2_vec[i]->Fill(nEleOnReadout);

    }
    y_totgain[i] = h1_vec[i]->GetMean();
    y_totgainerr[i] = h1_vec[i]->GetStdDev();
    std::cout << "GEM Voltage " << x_volt[i] << " V | ";
    std::cout << "Total Gain = " << y_totgain[i] << "+/-" << y_totgainerr[i];
    y_effgain[i] = h2_vec[i]->GetMean();
    y_effgainerr[i] = h2_vec[i]->GetStdDev();
    std::cout << " Effective Gain = " << y_effgain[i] << "+/-" << y_effgainerr[i] << std::endl;
  } 
  
  // Plot the gain as a function of voltage
  // - - - - - - - - - - - - - - - - - - - -
  TCanvas* cg = new TCanvas("cg", "", 600, 600);
  cg->SetLeftMargin(0.16);
  // total gain
  TGraph* totgain = new TGraph(nvoltage, x_volt.data(), y_totgain.data());
  totgain->SetTitle("GEM Gain vs Voltage");
  totgain->SetMarkerColor(kBlue);  totgain->SetMarkerStyle(20);
  TF1* fitTotGain = new TF1("fitTotGain", "[0]*exp([1]*x)", 250, 550);
  fitTotGain->SetLineColor(kBlue); fitTotGain->SetLineStyle(7); fitTotGain->SetLineWidth(2); 
  totgain->Fit(fitTotGain, "R");
  cg->cd(); 
  totgain->Draw("AP");
  // fitTotGain->Draw("Same");
  totgain->GetXaxis()->SetTitle("Voltage [V]");
  totgain->GetXaxis()->SetLimits(0, 550);
  totgain->GetYaxis()->SetTitle("Gain");
  cg->Modified();
  cg->Update();
  TPaveStats *statsA = (TPaveStats*)totgain->GetListOfFunctions()->FindObject("stats");
  if (statsA) {
    statsA->SetX1NDC(0.175); // new x start position
    statsA->SetX2NDC(0.375); // new x end position
    statsA->SetY1NDC(0.725); // new y start position
    statsA->SetY2NDC(0.875); // new y end position
    statsA->SetLineColor(kBlue);
    statsA->SetTextColor(kBlue);
  }
  // effective gain
  TGraph* effgain = new TGraph(nvoltage, x_volt.data(), y_effgain.data());
  effgain->SetTitle("GEM Gain vs Voltage");
  effgain->SetMarkerColor(kRed);  effgain->SetMarkerStyle(20);
  TF1* fitEffGain = new TF1("fitEffGain", "[0]*exp([1]*x)", 250, 550);
  fitEffGain->SetParameter(0, 0.02); fitEffGain->SetParameter(1, 0.02);
  fitEffGain->SetLineColor(kRed); fitEffGain->SetLineStyle(7); fitEffGain->SetLineWidth(2);
  effgain->Fit(fitEffGain, "R");
  cg->cd(); 
  effgain->Draw("P Same");
  // fitEffGain->Draw("Same");
  cg->Modified();
  cg->Update();
  TPaveStats *statsB = (TPaveStats*)effgain->GetListOfFunctions()->FindObject("stats");
  if (statsB) {
    statsB->SetX1NDC(0.175); // new x start position
    statsB->SetX2NDC(0.375); // new x end position
    statsB->SetY1NDC(0.565); // new y start position
    statsB->SetY2NDC(0.715); // new y end position
    statsB->SetLineColor(kRed);
    statsB->SetTextColor(kRed);
  }
  cg->Modified();
  cg->Update();
  cg->SaveAs("gain_vs_voltage.png");

  // Make a canvas for all the avalanche statistics histograms
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  TCanvas* ch = new TCanvas("ch", "", 1200, 1200);
  ch->Divide(3, 3);
  gStyle->SetOptStat(1111);
  for (int i = 0; i < nvoltage; ++i) {
    ch->cd(i + 1);
    h1_vec[i]->SetLineColor(kBlue);
    h1_vec[i]->SetLineWidth(2);
    h1_vec[i]->Draw();
    gPad->Modified();
    gPad->Update();
    TPaveStats *stats1 = (TPaveStats*)h1_vec[i]->GetListOfFunctions()->FindObject("stats");
    // std::cout << "Stats1: " << stats1 << std::endl;
    if (stats1) {
      stats1->SetX1NDC(0.625); // new x start position
      stats1->SetX2NDC(0.875); // new x end position
      stats1->SetY1NDC(0.625); // new y start position
      stats1->SetY2NDC(0.875); // new y end position
      stats1->SetLineColor(kBlue);
      stats1->SetTextColor(kBlue);
    }
    gPad->Modified();
    gPad->Update();
    h2_vec[i]->SetLineColor(kRed);
    h2_vec[i]->SetLineWidth(2);
    h2_vec[i]->Draw("SAMES");
    gPad->Modified();
    gPad->Update();
    TPaveStats *stats2 = (TPaveStats*)h2_vec[i]->GetListOfFunctions()->FindObject("stats");
    // std::cout << "Stats2: " << stats2 << std::endl;
    if (stats2) {
      stats2->SetX1NDC(0.625); // new x start position
      stats2->SetX2NDC(0.875); // new x end position
      stats2->SetY1NDC(0.365); // new y start position
      stats2->SetY2NDC(0.615); // new y end position
      stats2->SetLineColor(kRed);
      stats2->SetTextColor(kRed);
    }
    gPad->Modified();
    gPad->Update();
  }  
  ch->SaveAs("avalanche_stats.png");

  app.Run();
}
