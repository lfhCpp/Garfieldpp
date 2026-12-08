// Energy loss and ionisation statistics of a fast particle in silicon, using
// the cross-sections computed by Hans Bichsel. 

#include <TApplication.h>
#include <TCanvas.h>
#include <TH1F.h>

#include <iostream>

#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumSilicon.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackBichsel.hh"
#include "Garfield/TrackHeed.hh"

using namespace Garfield;

int main(int argc, char* argv[]) {
  Random::SetSeed(123456);

  TApplication app("app", &argc, argv);

  // Histograms
  TH1::StatOverflows(true);
  TH1F hElectrons("hElectrons", "Number of electrons", 200, 0, 2000);
  TH1F hEdep("hEdep", "Energy Loss", 100, 0., 10.);
  TH1F hClusterSize("hClusterSize", "Cluster size", 100, 0.5, 100.5);

  MediumSilicon si;

  // Thickness of the silicon layer [cm]
  constexpr double width = 10.e-4;

  // Make the active area a box with uniform electric field.
  ComponentConstant cmp;
  cmp.SetArea(0., -10., -10., width, 10., 10.);
  cmp.SetMedium(&si);
  cmp.SetElectricField(100., 0., 0.);

  Sensor sensor(&cmp);

  TrackBichsel track(&sensor);
  track.SetParticle("pi");
  track.SetBetaGamma(10.);
  track.Initialise();
  track.ComputeCrossSection();
  std::cout << "Cluster density: " << track.GetClusterDensity() << " /cm, "
            << "dE/dx = " << 1.e-3 * track.GetStoppingPower() << " keV/cm.\n";

  // Set up Heed on the same medium, to transport the electrons ejected by
  // TrackBichsel down to the conduction band.
  TrackHeed heed(&sensor);
  heed.SetParticle("pi");
  heed.SetBetaGamma(10.);
  heed.Initialise(&si);

  const int nEvents = 1000;
  double sumE = 0.;
  long sumN = 0;
  for (int i = 0; i < nEvents; ++i) {
    if (i % 100 == 0) std::cout << i << "/" << nEvents << "\n";
    // Initial position and direction
    double x0 = 0., y0 = 0., z0 = 0., t0 = 0.;
    double dx0 = 1., dy0 = 0., dz0 = 0.;
    track.NewTrack(x0, y0, z0, t0, dx0, dy0, dz0);
    // Total energy loss along the track
    double esum = 0.;
    // Total number of conduction electrons produced along the track
    int nsum = 0;
    // Loop over the clusters.
    for (const auto& cluster : track.GetClusters()) {
      esum += cluster.energy;
      // Transport the ejected and Auger electrons of this collision.
      int ncls = 0;
      for (const auto& electron : cluster.electrons) {
        auto cld = heed.TransportDeltaElectron(electron.x, electron.y, 
                                               electron.z, electron.t, 
                                               electron.e, electron.dx,
                                               electron.dy, electron.dz);
        ncls += cld.electrons.size();
      }
      nsum += ncls;
      hClusterSize.Fill(ncls);
    }
    hElectrons.Fill(nsum);
    hEdep.Fill(esum * 1.e-3);
    sumE += esum;
    sumN += nsum;
  }
  std::cout << "Mean energy loss: " << 1.e-3 * sumE / nEvents << " keV, "
            << double(sumN) / nEvents << " conduction electrons per track.\n";

  TCanvas c1;
  hElectrons.GetXaxis()->SetTitle("number of electrons");
  hElectrons.Draw();
  c1.SaveAs("ne.pdf");

  TCanvas c2;
  hEdep.GetXaxis()->SetTitle("energy loss [keV]");
  hEdep.Draw();
  c2.SaveAs("edep.pdf");

  TCanvas c3;
  hClusterSize.GetXaxis()->SetTitle("electrons / cluster");
  hClusterSize.Draw();
  c3.SetLogy();
  c3.SaveAs("clusterSizeDistribution.pdf");

  app.Run(true);
}
