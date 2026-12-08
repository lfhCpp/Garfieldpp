#include "Garfield/ViewDrift.hh"

#include <TAxis3D.h>
#include <TColor.h>
#include <TGraph.h>
#include <TROOT.h>
#include <TH1F.h>
#include <TPolyLine3D.h>
#include <TPolyMarker3D.h>
#include <TStyle.h>
#include <TView.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <vector>

#include "Garfield/AvalancheMicroscopicTypes.hh"
#include "Garfield/Exceptions.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/ParticleTypes.hh"

namespace {

// Copy of the spatial coordinates of a drift line (dropping the times).
std::vector<std::array<float, 3> > StripTime(
    const std::vector<std::array<float, 4> >& points) {
  std::vector<std::array<float, 3> > xyz;
  xyz.reserve(points.size());
  for (const auto& p : points) xyz.push_back({p[0], p[1], p[2]});
  return xyz;
}

}  // namespace

namespace Garfield {

ViewDrift::ViewDrift() : ViewBase("ViewDrift") {
  m_driftLines.reserve(1000);
  m_tracks.reserve(100);
  m_exc.reserve(1000);
  m_ion.reserve(1000);
  m_att.reserve(1000);
  // Track the drawn primitives so that each Plot replaces this view's previous
  // drift lines (rather than accumulating them across successive plots).
  m_trackDrawnObjects = true;
}

void ViewDrift::Clear() {
  m_driftLines.clear();
  m_tracks.clear();
  m_photons.clear();

  m_exc.clear();
  m_ion.clear();
  m_att.clear();
}

void ViewDrift::SetClusterMarkerSize(const double size) {
  if (size <= 0.) throw Exception("Size must be > 0");
  m_markerSizeCluster = size;
}

void ViewDrift::SetCollisionMarkerSize(const double size) {
  if (size <= 0.) throw Exception("Size must be > 0");
  m_markerSizeCollision = size;
}

void ViewDrift::GetDriftLine(const size_t i,
                             std::vector<std::array<float, 3>>& driftLine,
                             bool& electron) const {
  driftLine.clear();
  if (i >= m_driftLines.size()) return;
  for (const auto& p : m_driftLines[i].points) {
    driftLine.push_back({p[0], p[1], p[2]});
  }
  if (m_driftLines[i].particle == Particle::Electron) {
    electron = true;
  } else {
    electron = false;
  }
}

size_t ViewDrift::NewDriftLine(const Particle particle, const size_t np,
                               const float x0, const float y0, const float z0,
                               const float t0, const float w) {
  std::lock_guard<std::mutex> guard(m_mutex);
  // Create a new drift line and add it to the list.
  std::array<float, 4> p = {x0, y0, z0, t0};
  constexpr size_t minSize = 1;
  DriftLine dl;
  dl.points.assign(std::max(minSize, np), p);
  dl.particle = particle;
  dl.w = w;
  m_driftLines.push_back(std::move(dl));
  // Return the index of this drift line.
  return m_driftLines.size() - 1;
}

void ViewDrift::AddPhoton(const float x0, const float y0, const float z0,
                          const float x1, const float y1, const float z1) {
  std::lock_guard<std::mutex> guard(m_mutex);
  std::array<float, 3> p0 = {x0, y0, z0};
  std::array<float, 3> p1 = {x1, y1, z1};
  m_photons.push_back({p0, p1});
}

void ViewDrift::NewChargedParticleTrack(const size_t np, size_t& id,
                                        const float x0, const float y0,
                                        const float z0) {
  std::lock_guard<std::mutex> guard(m_mutex);
  // Create a new track and add it to the list.
  constexpr size_t minSize = 1;
  std::vector<std::array<float, 3>> track(std::max(minSize, np));
  track[0] = {x0, y0, z0};
  m_tracks.push_back(std::move(track));
  // Return the index of this track.
  id = m_tracks.size() - 1;
}

void ViewDrift::SetDriftLinePoint(const size_t iL, const size_t iP,
                                  const float x, const float y, const float z,
                                  const float t) {
  std::lock_guard<std::mutex> guard(m_mutex);
  if (iL >= m_driftLines.size() || iP >= m_driftLines[iL].points.size()) {
    std::cerr << m_className << "::SetDriftLinePoint: Index out of range.\n";
    return;
  }
  m_driftLines[iL].points[iP] = {x, y, z, t};
}

void ViewDrift::AddDriftLinePoint(const size_t iL, const float x, const float y,
                                  const float z, const float t) {
  std::lock_guard<std::mutex> guard(m_mutex);
  if (iL >= m_driftLines.size()) {
    std::cerr << m_className << "::AddDriftLinePoint: Index out of range.\n";
    return;
  }
  std::array<float, 4> p = {x, y, z, t};
  m_driftLines[iL].points.push_back(std::move(p));
}

void ViewDrift::SetTrackPoint(const size_t iL, const size_t iP, const float x,
                              const float y, const float z) {
  std::lock_guard<std::mutex> guard(m_mutex);
  if (iL >= m_tracks.size() || iP >= m_tracks[iL].size()) {
    std::cerr << m_className << "::SetTrackPoint: Index out of range.\n";
    return;
  }
  m_tracks[iL][iP] = {x, y, z};
}

void ViewDrift::AddTrackPoint(const size_t iL, const float x, const float y,
                              const float z) {
  std::lock_guard<std::mutex> guard(m_mutex);
  if (iL >= m_tracks.size()) {
    std::cerr << m_className << "::AddTrackPoint: Index out of range.\n";
    return;
  }
  std::array<float, 3> p = {x, y, z};
  m_tracks[iL].push_back(std::move(p));
}

void ViewDrift::AddExcitation(const float x, const float y, const float z) {
  std::lock_guard<std::mutex> guard(m_mutex);
  std::array<float, 3> p = {x, y, z};
  m_exc.push_back(std::move(p));
}

void ViewDrift::AddIonisation(const float x, const float y, const float z) {
  std::lock_guard<std::mutex> guard(m_mutex);
  std::array<float, 3> p = {x, y, z};
  m_ion.push_back(std::move(p));
}

void ViewDrift::AddAttachment(const float x, const float y, const float z) {
  std::lock_guard<std::mutex> guard(m_mutex);
  std::array<float, 3> p = {x, y, z};
  m_att.push_back(std::move(p));
}

void ViewDrift::Plot(const bool twod, const bool axis, const bool snapshot) {
  if (twod) {
    Plot2d(axis, snapshot);
  } else {
    Plot3d(axis, true, snapshot);
  }
}

void ViewDrift::Plot2d(const bool axis, const bool snapshot) {
  auto pad = GetCanvas();
  if (m_debug) {
    std::cerr << m_className << "::Plot2d: Plotting drift lines...\n";
    std::cerr << m_className
              << "::Plot2d: Number of drift lines: " << m_driftLines.size()
              << "\n";
    std::cerr << m_className
              << "::Plot2d: Number of tracks: " << m_tracks.size() << "\n";
    std::cerr << m_className
              << "::Plot2d: Number of excitations: " << m_exc.size() << "\n";
    std::cerr << m_className
              << "::Plot2d: Number of ionisations: " << m_ion.size() << "\n";
    std::cerr << m_className
              << "::Plot2d: Number of attachments: " << m_att.size() << "\n";
  }
  pad->cd();
  // When overlaying onto an existing frame, adopt its configuration
  // (viewing plane, plot limits, display unit), unless set explicitly.
  AdoptViewConfig(pad);
  pad->SetTitle("Drift lines");
  // Remove the drift lines/markers this view drew previously, so that the pad
  // shows only the content of the current plot. The frame and anything drawn
  // by other views on the same pad are left untouched.
  RemoveDrawnObjects(pad);
  // Determine the plot limits when we create a new frame (as the first plot on
  // the pad, or when axes are requested). When overlaying an existing plot,
  // SetupFrame reuses the frame already on the pad instead of clobbering it.
  if (axis || !RangeSet(pad)) {
    if (!SetPlotLimits2d()) {
      std::cerr << m_className << "::Plot2d:\n"
                << "     Could not determine the plot limits.\n";
      return;
    }
    ChooseLengthUnit(std::max(fabs(m_xMaxPlot - m_xMinPlot),
                              fabs(m_yMaxPlot - m_yMinPlot)));
  }
  SetupFrame(m_xMinPlot, m_yMinPlot, m_xMaxPlot, m_yMaxPlot, axis);
  // If the drift lines are to be shaded by a quantity, get the range of
  // the shading scale for each species.
  const bool byQuantity = m_colouring != Colouring::Species;
  const auto ranges = byQuantity
                          ? ColourRanges()
                          : std::map<Particle, std::pair<double, double>>();
  if (snapshot) {
    if (byQuantity && m_colouring == Colouring::Weight) {
      // Shade the markers by the weight of the line they belong to,
      // grouping them by colour.
      std::map<short, std::vector<std::array<float, 3>>> buckets;
      for (const auto& driftLine : m_driftLines) {
        if (driftLine.points.empty()) continue;
        const auto& p = driftLine.points.back();
        const auto& range = ranges.at(driftLine.particle);
        const short col =
            ShadeColour(SpeciesColour(driftLine.particle),
                        NormalisedValue(driftLine.w, range.first,
                                        range.second));
        buckets[col].push_back({p[0], p[1], p[2]});
      }
      for (const auto& bucket : buckets) {
        DrawMarkers2d(bucket.second, bucket.first, m_markerSizeCollision);
      }
    } else {
      std::vector<std::array<float, 3>> electrons;
      std::vector<std::array<float, 3>> holes;
      std::vector<std::array<float, 3>> negativeIons;
      std::vector<std::array<float, 3>> ions;
      for (const auto& driftLine : m_driftLines) {
        if (driftLine.points.empty()) continue;
        const auto& p = driftLine.points.back();
        const std::array<float, 3> xyz = {p[0], p[1], p[2]};
        if (driftLine.particle == Particle::Electron) {
          electrons.push_back(xyz);
        } else if (driftLine.particle == Particle::Hole) {
          holes.push_back(xyz);
        } else if (driftLine.particle == Particle::NegativeIon) {
          negativeIons.push_back(xyz);
        } else {
          ions.push_back(xyz);
        }
      }
      if (!m_eTop) {
        DrawMarkers2d(electrons, m_colElectron, m_markerSizeCollision);
      }
      DrawMarkers2d(holes, m_colHole, m_markerSizeCollision);
      DrawMarkers2d(negativeIons, m_colNegativeIon, m_markerSizeCollision);
      DrawMarkers2d(ions, m_colIon, m_markerSizeCollision);
      if (m_eTop) {
        DrawMarkers2d(electrons, m_colElectron, m_markerSizeCollision);
      }
    }
  } else {
    const short lw = m_driftLineWidth;
    const double alpha = m_driftLineAlpha;
    if (byQuantity) {
      for (const auto& driftLine : m_driftLines) {
        const auto& range = ranges.at(driftLine.particle);
        for (const auto& chunk :
             ColourChunks(driftLine, range.first, range.second)) {
          DrawLine(chunk.second, chunk.first, lw, alpha);
        }
      }
    } else {
      // When m_eTop (SetElectronsToFront) is set, defer the electron drift
      // lines to a second pass so they are drawn on top of holes and ions.
      for (const auto& driftLine : m_driftLines) {
        if (m_eTop && driftLine.particle == Particle::Electron) continue;
        DrawLine(StripTime(driftLine.points), SpeciesColour(driftLine.particle),
                 lw, alpha);
      }
      if (m_eTop) {
        for (const auto& driftLine : m_driftLines) {
          if (driftLine.particle == Particle::Electron) {
            DrawLine(StripTime(driftLine.points), m_colElectron, lw, alpha);
          }
        }
      }
    }
  }
  gPad->Update();

  for (const auto& track : m_tracks) {
    DrawLine(track, m_colTrack, m_trackLineWidth, m_trackAlpha);
    if (!m_drawClusters) continue;
    DrawMarkers2d(track, m_colTrack, m_markerSizeCluster);
  }

  for (const auto& photon : m_photons) {
    float xp0 = 0., yp0 = 0.;
    float xp1 = 0., yp1 = 0.;
    ToPlane(photon[0][0], photon[0][1], photon[0][2], xp0, yp0);
    ToPlane(photon[1][0], photon[1][1], photon[1][2], xp1, yp1);
    std::vector<float> xgr = {(float)ToDisplay(xp0), (float)ToDisplay(xp1)};
    std::vector<float> ygr = {(float)ToDisplay(yp0), (float)ToDisplay(yp1)};
    auto gr = new TGraph(2, xgr.data(), ygr.data());
    gr->SetLineColor(m_colPhoton);
    gr->SetLineStyle(2);
    gr->SetBit(kCanDelete);
    gr->Draw("Lsame");
    RegisterDrawnObject(gr);
  }

  if (!m_exc.empty()) {
    DrawMarkers2d(m_exc, m_colExcitation, m_markerSizeCollision);
  }
  if (!m_ion.empty()) {
    DrawMarkers2d(m_ion, m_colIonisation, m_markerSizeCollision);
  }
  if (!m_att.empty()) {
    DrawMarkers2d(m_att, m_colAttachment, m_markerSizeCollision);
  }

  gPad->Update();
}

void ViewDrift::DrawMarkers2d(const std::vector<std::array<float, 3>>& points,
                              const short col, const double size) {
  if (points.empty()) return;
  std::vector<float> xgr;
  std::vector<float> ygr;
  for (const auto& p : points) {
    if (!InBox(p)) continue;
    float xp = 0., yp = 0.;
    ToPlane(p[0], p[1], p[2], xp, yp);
    xgr.push_back(ToDisplay(xp));
    ygr.push_back(ToDisplay(yp));
  }
  if (!xgr.empty()) {
    auto gr = new TGraph(xgr.size(), xgr.data(), ygr.data());
    gr->SetMarkerColor(col);
    gr->SetMarkerSize(size);
    gr->SetMarkerStyle(20);
    gr->SetBit(kCanDelete);
    gr->Draw("Psame");
    RegisterDrawnObject(gr);
  }
}

void ViewDrift::Plot3d(const bool axis, const bool ogl, const bool snapshot) {
  auto pad = GetCanvas();
  pad->cd();
  pad->SetTitle("Drift lines");
  // Remove the content this view drew previously (see Plot2d).
  RemoveDrawnObjects(pad);
  if (!pad->GetView()) {
    if (!SetPlotLimits3d()) {
      std::cerr << m_className << "::Plot3d:\n"
                << "     Could not determine the plot limits.\n";
    }
    ChooseLengthUnit(std::max({fabs(m_xMaxBox - m_xMinBox),
                               fabs(m_yMaxBox - m_yMinBox),
                               fabs(m_zMaxBox - m_zMinBox)}));
    SetupView3d(m_xMinBox, m_yMinBox, m_zMinBox, m_xMaxBox, m_yMaxBox,
                m_zMaxBox, axis);
  } else {
    // Overlaying onto an existing 3D view: convert our coordinates using the
    // display unit that view was established with.
    AdoptDisplayUnit(pad);
  }
  // Open an interactive GL viewer (in addition to the canvas), once the
  // current plotting sequence (including any subsequent overlays) is done.
  if (ogl) AttachGLViewer(pad);

  DrawContent3d(snapshot);
  pad->Modified();
  pad->Update();

  if (axis) StyleAxes3d(pad);
}

void ViewDrift::DrawContent3d(const bool snapshot) {
  // If the drift lines are to be shaded by a quantity, get the range of
  // the shading scale for each species.
  const bool byQuantity = m_colouring != Colouring::Species;
  const auto ranges = byQuantity
                          ? ColourRanges()
                          : std::map<Particle, std::pair<double, double>>();
  auto drawLine3d = [this](const std::vector<std::array<float, 3> >& line,
                           const short col, const short lw,
                           const double alpha) {
    std::vector<float> points;
    for (const auto& p : line) {
      points.push_back(ToDisplay(p[0]));
      points.push_back(ToDisplay(p[1]));
      points.push_back(ToDisplay(p[2]));
    }
    const int nP = line.size();
    TPolyLine3D pl(nP, points.data());
    if (alpha < 1.) {
      pl.SetLineColorAlpha(col, alpha);
    } else {
      pl.SetLineColor(col);
    }
    pl.SetLineWidth(lw);
    auto obj = pl.DrawClone("same");
    if (obj) obj->SetBit(kCanDelete);
    RegisterDrawnObject(obj);
  };
  if (snapshot) {
    if (byQuantity && m_colouring == Colouring::Weight) {
      // Shade the markers by the weight of the line they belong to,
      // grouping them by colour.
      std::map<short, std::vector<std::array<float, 3>>> buckets;
      for (const auto& driftLine : m_driftLines) {
        if (driftLine.points.empty()) continue;
        const auto& p = driftLine.points.back();
        const auto& range = ranges.at(driftLine.particle);
        const short col =
            ShadeColour(SpeciesColour(driftLine.particle),
                        NormalisedValue(driftLine.w, range.first,
                                        range.second));
        buckets[col].push_back({p[0], p[1], p[2]});
      }
      for (const auto& bucket : buckets) {
        DrawMarkers3d(bucket.second, bucket.first, m_markerSizeCollision);
      }
    } else {
      std::vector<std::array<float, 3>> electrons;
      std::vector<std::array<float, 3>> holes;
      std::vector<std::array<float, 3>> negativeIons;
      std::vector<std::array<float, 3>> ions;
      for (const auto& driftLine : m_driftLines) {
        if (driftLine.points.empty()) continue;
        const auto& p = driftLine.points.back();
        const std::array<float, 3> xyz = {p[0], p[1], p[2]};
        if (driftLine.particle == Particle::Electron) {
          electrons.push_back(xyz);
        } else if (driftLine.particle == Particle::Hole) {
          holes.push_back(xyz);
        } else if (driftLine.particle == Particle::NegativeIon) {
          negativeIons.push_back(xyz);
        } else {
          ions.push_back(xyz);
        }
      }
      // m_eTop (SetElectronsToFront) only controls the draw order of the
      // end-point markers, not their categorisation: draw electrons either
      // first (default) or last, so they end up on top.
      if (!m_eTop) {
        DrawMarkers3d(electrons, m_colElectron, m_markerSizeCollision);
      }
      DrawMarkers3d(holes, m_colHole, m_markerSizeCollision);
      DrawMarkers3d(negativeIons, m_colNegativeIon, m_markerSizeCollision);
      DrawMarkers3d(ions, m_colIon, m_markerSizeCollision);
      if (m_eTop) {
        DrawMarkers3d(electrons, m_colElectron, m_markerSizeCollision);
      }
    }
  } else if (byQuantity) {
    for (const auto& driftLine : m_driftLines) {
      const auto& range = ranges.at(driftLine.particle);
      for (const auto& chunk :
           ColourChunks(driftLine, range.first, range.second)) {
        drawLine3d(chunk.second, chunk.first, m_driftLineWidth,
                   m_driftLineAlpha);
      }
    }
  } else {
    // When m_eTop (SetElectronsToFront) is set, defer the electron drift lines
    // to a second pass so that they are drawn on top of the holes and ions.
    for (const auto& driftLine : m_driftLines) {
      if (m_eTop && driftLine.particle == Particle::Electron) continue;
      drawLine3d(StripTime(driftLine.points), SpeciesColour(driftLine.particle),
                 m_driftLineWidth, m_driftLineAlpha);
    }
    if (m_eTop) {
      for (const auto& driftLine : m_driftLines) {
        if (driftLine.particle == Particle::Electron) {
          drawLine3d(StripTime(driftLine.points), m_colElectron,
                     m_driftLineWidth, m_driftLineAlpha);
        }
      }
    }
  }
  for (const auto& track : m_tracks) {
    drawLine3d(track, m_colTrack, m_trackLineWidth, m_trackAlpha);
    if (m_drawClusters) {
      DrawMarkers3d(track, m_colTrack, m_markerSizeCluster);
    }
  }

  if (!m_exc.empty()) {
    DrawMarkers3d(m_exc, m_colExcitation, m_markerSizeCollision);
  }
  if (!m_ion.empty()) {
    DrawMarkers3d(m_ion, m_colIonisation, m_markerSizeCollision);
  }
  if (!m_att.empty()) {
    DrawMarkers3d(m_att, m_colAttachment, m_markerSizeCollision);
  }
}

void ViewDrift::DrawMarkers3d(const std::vector<std::array<float, 3>>& points,
                              const short col, const double size) {
  const size_t nP = points.size();
  std::vector<float> xyz;
  for (size_t i = 0; i < nP; ++i) {
    xyz.push_back(ToDisplay(points[i][0]));
    xyz.push_back(ToDisplay(points[i][1]));
    xyz.push_back(ToDisplay(points[i][2]));
  }
  TPolyMarker3D pm(nP, xyz.data());
  pm.SetMarkerColor(col);
  pm.SetMarkerSize(size);
  pm.SetMarkerStyle(20);
  auto obj = pm.DrawClone("same");
  if (obj) obj->SetBit(kCanDelete);
  RegisterDrawnObject(obj);
}

bool ViewDrift::SetPlotLimits2d() {
  if (m_userPlotLimits) return true;
  double xmin = 0., ymin = 0., xmax = 0., ymax = 0.;
  if (m_userBox) {
    if (PlotLimitsFromUserBox(xmin, ymin, xmax, ymax)) {
      m_xMinPlot = xmin;
      m_yMinPlot = ymin;
      m_xMaxPlot = xmax;
      m_yMaxPlot = ymax;
      return true;
    }
  }

  // Try to determine the limits from the drift lines themselves.
  std::array<double, 3> bbmin;
  std::array<double, 3> bbmax;
  bbmin.fill(std::numeric_limits<double>::max());
  bbmax.fill(-std::numeric_limits<double>::max());
  for (const auto& driftLine : m_driftLines) {
    for (const auto& p : driftLine.points) {
      for (std::size_t i = 0; i < 3; ++i) {
        bbmin[i] = std::min(bbmin[i], double(p[i]));
        bbmax[i] = std::max(bbmax[i], double(p[i]));
      }
    }
  }
  for (const auto& track : m_tracks) {
    for (const auto& p : track) {
      for (std::size_t i = 0; i < 3; ++i) {
        bbmin[i] = std::min(bbmin[i], double(p[i]));
        bbmax[i] = std::max(bbmax[i], double(p[i]));
      }
    }
  }
  return PlotLimits(bbmin, bbmax, m_xMinPlot, m_yMinPlot, m_xMaxPlot,
                    m_yMaxPlot);
}

bool ViewDrift::SetPlotLimits3d() {
  if (m_userBox) return true;
  if (m_driftLines.empty() && m_tracks.empty()) return false;
  // Try to determine the limits from the drift lines themselves.
  std::array<double, 3> bbmin;
  std::array<double, 3> bbmax;
  bbmin.fill(std::numeric_limits<double>::max());
  bbmax.fill(-std::numeric_limits<double>::max());
  for (const auto& driftLine : m_driftLines) {
    for (const auto& p : driftLine.points) {
      for (std::size_t i = 0; i < 3; ++i) {
        bbmin[i] = std::min(bbmin[i], double(p[i]));
        bbmax[i] = std::max(bbmax[i], double(p[i]));
      }
    }
  }
  for (const auto& track : m_tracks) {
    for (const auto& p : track) {
      for (std::size_t i = 0; i < 3; ++i) {
        bbmin[i] = std::min(bbmin[i], double(p[i]));
        bbmax[i] = std::max(bbmax[i], double(p[i]));
      }
    }
  }
  double r = 0.;
  for (size_t i = 0; i < 3; ++i) r += fabs(bbmax[i] - bbmin[i]);
  m_xMinBox = bbmin[0];
  m_yMinBox = bbmin[1];
  m_zMinBox = bbmin[2];
  m_xMaxBox = bbmax[0];
  m_yMaxBox = bbmax[1];
  m_zMaxBox = bbmax[2];
  if (fabs(m_xMaxBox - m_xMinBox) < 0.1 * r) {
    m_xMinBox -= 0.1 * r;
    m_xMaxBox += 0.1 * r;
  }
  if (fabs(m_yMaxBox - m_yMinBox) < 0.1 * r) {
    m_yMinBox -= 0.1 * r;
    m_yMaxBox += 0.1 * r;
  }
  if (fabs(m_zMaxBox - m_zMinBox) < 0.1 * r) {
    m_zMinBox -= 0.1 * r;
    m_zMaxBox += 0.1 * r;
  }
  return true;
}

// Thread-safe: Add a full drift line path for a given particle.
void ViewDrift::AddDriftLinePath(const Particle particle,
                                 const std::vector<Point>& path,
                                 const size_t nCollPlot) {
  if (path.size() < 2) return;

  std::vector<std::array<float, 4>> pathxyz;
  pathxyz.reserve(path.size());

  const bool plotIon = m_plotIonisations;
  const bool plotExc = m_plotExcitations;
  const bool plotAtt = m_plotAttachments;
  const bool anyCollisionPlot = plotIon || plotExc || plotAtt;

  size_t counter = 0;

  for (const auto& pt : path) {
    bool plotCollisionPoint = false;

    if (anyCollisionPlot) {
      switch (pt.cstype) {
        case ElectronCollisionTypeIonisation:
          if (plotIon) {
            AddIonisation(pt.x, pt.y, pt.z);
            plotCollisionPoint = true;
          }
          break;

        case ElectronCollisionTypeExcitation:
          if (plotExc) {
            AddExcitation(pt.x, pt.y, pt.z);
            plotCollisionPoint = true;
          }
          break;

        case ElectronCollisionTypeAttachment:
          if (plotAtt) {
            AddAttachment(pt.x, pt.y, pt.z);
            plotCollisionPoint = true;
          }
          break;
      }
    }

    if (counter == 0 || plotCollisionPoint) {
      pathxyz.push_back({static_cast<float>(pt.x), static_cast<float>(pt.y),
                         static_cast<float>(pt.z), static_cast<float>(pt.t)});
    }

    counter++;
    if (counter == nCollPlot) counter = 0;
  }

  {
    std::lock_guard<std::mutex> guard(m_mutex);
    DriftLine dl;
    dl.points = std::move(pathxyz);
    dl.particle = particle;
    m_driftLines.push_back(std::move(dl));
  }
}

void ViewDrift::SetColourScaleRange(const double vmin, const double vmax) {
  if (vmin >= vmax) throw Exception("Invalid range");
  m_colourMin = vmin;
  m_colourMax = vmax;
  m_userColourScale = true;
}

short ViewDrift::SpeciesColour(const Particle particle) const {
  if (particle == Particle::Electron) return m_colElectron;
  if (particle == Particle::Hole) return m_colHole;
  if (particle == Particle::NegativeIon) return m_colNegativeIon;
  return m_colIon;
}

std::vector<double> ViewDrift::SegmentValues(const DriftLine& dl) const {
  std::vector<double> vals;
  const size_t nP = dl.points.size();
  if (nP < 2) return vals;
  vals.reserve(nP - 1);
  if (m_colouring == Colouring::Time) {
    for (size_t i = 0; i < nP - 1; ++i) {
      vals.push_back(0.5 * (dl.points[i][3] + dl.points[i + 1][3]));
    }
  } else if (m_colouring == Colouring::Speed) {
    double v = 0.;
    for (size_t i = 0; i < nP - 1; ++i) {
      const double dx = dl.points[i + 1][0] - dl.points[i][0];
      const double dy = dl.points[i + 1][1] - dl.points[i][1];
      const double dz = dl.points[i + 1][2] - dl.points[i][2];
      const double dt = dl.points[i + 1][3] - dl.points[i][3];
      // Keep the previous value if the time step is degenerate.
      if (dt > 0.) v = sqrt(dx * dx + dy * dy + dz * dz) / dt;
      vals.push_back(v);
    }
  } else if (m_colouring == Colouring::Weight) {
    vals.assign(nP - 1, dl.w);
  }
  return vals;
}

std::map<Particle, std::pair<double, double> > ViewDrift::ColourRanges()
    const {
  std::map<Particle, std::pair<double, double> > ranges;
  if (m_userColourScale) {
    // Use the user-specified range for all species present.
    for (const auto& driftLine : m_driftLines) {
      ranges[driftLine.particle] = std::make_pair(m_colourMin, m_colourMax);
    }
    return ranges;
  }
  // Determine the range of the quantity per species. Track the smallest
  // strictly positive value separately, for log scales.
  std::map<Particle, double> vminPos;
  for (const auto& driftLine : m_driftLines) {
    constexpr double vLarge = std::numeric_limits<double>::max();
    auto& range = ranges.try_emplace(driftLine.particle, vLarge, -vLarge)
                      .first->second;
    auto& vp = vminPos.try_emplace(driftLine.particle, vLarge).first->second;
    for (const double v : SegmentValues(driftLine)) {
      range.first = std::min(range.first, v);
      range.second = std::max(range.second, v);
      if (v > 0.) vp = std::min(vp, v);
    }
  }
  for (auto& [particle, range] : ranges) {
    if (m_logColourScale && range.second > 0.) {
      // Use the smallest positive value as the lower bound (limited to
      // three decades below the maximum, so that e.g. a line starting at
      // t = 0 does not stretch the scale indefinitely).
      const double vp = vminPos[particle];
      range.first =
          std::max(vp < range.second ? vp : 1.e-3 * range.second,
                   1.e-3 * range.second);
    }
  }
  return ranges;
}

double ViewDrift::NormalisedValue(const double val, const double vmin,
                                  const double vmax) const {
  // Degenerate range (e.g. all lines having the same weight).
  if (!(vmax > vmin)) return 0.5;
  double u = 0.;
  if (m_logColourScale && vmin > 0.) {
    const double v = std::max(val, vmin);
    u = log(v / vmin) / log(vmax / vmin);
  } else {
    u = (val - vmin) / (vmax - vmin);
  }
  return std::min(std::max(u, 0.), 1.);
}

short ViewDrift::ShadeColour(const short base, const double u) {
  const TColor* col = gROOT->GetColor(base);
  if (!col) return base;
  float r = 0.f, g = 0.f, b = 0.f;
  col->GetRGB(r, g, b);
  float h = 0.f, l = 0.f, s = 0.f;
  TColor::RGB2HLS(r, g, b, h, l, s);
  // Quantize the scale (so that consecutive drift-line segments with
  // similar values can be merged into a single polyline).
  constexpr int nShades = 32;
  const int i =
      std::min(static_cast<int>(u * nShades), nShades - 1);
  const float f = (i + 0.5f) / nShades;
  // Vary the lightness of the base colour, from light to dark.
  constexpr float lmax = 0.8f;
  constexpr float lmin = 0.22f;
  TColor::HLS2RGB(h, lmax + (lmin - lmax) * f, s, r, g, b);
  return TColor::GetColor(r, g, b);
}

std::vector<std::pair<short, std::vector<std::array<float, 3> > > >
ViewDrift::ColourChunks(const DriftLine& dl, const double vmin,
                        const double vmax) const {
  std::vector<std::pair<short, std::vector<std::array<float, 3> > > > chunks;
  const auto vals = SegmentValues(dl);
  if (vals.empty()) return chunks;
  const short base = SpeciesColour(dl.particle);
  auto shade = [&](const double v) {
    return ShadeColour(base, NormalisedValue(v, vmin, vmax));
  };
  auto xyz = [&dl](const size_t i) -> std::array<float, 3> {
    return {dl.points[i][0], dl.points[i][1], dl.points[i][2]};
  };
  short col = shade(vals[0]);
  std::vector<std::array<float, 3> > chunk = {xyz(0), xyz(1)};
  const size_t nSegments = vals.size();
  for (size_t i = 1; i < nSegments; ++i) {
    const short c = shade(vals[i]);
    if (c == col) {
      chunk.push_back(xyz(i + 1));
    } else {
      chunks.emplace_back(col, std::move(chunk));
      col = c;
      chunk = {xyz(i), xyz(i + 1)};
    }
  }
  chunks.emplace_back(col, std::move(chunk));
  return chunks;
}

}  // namespace Garfield
