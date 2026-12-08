#include "Garfield/ViewField.hh"

#include <TCanvas.h>
#include <TColor.h>
#include <TF2.h>
#include <TGraph.h>
#include <TH1F.h>
#include <TH2D.h>
#include <TList.h>
#include <TObjArray.h>
#include <TPolyLine3D.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TView.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "Garfield/Component.hh"
#include "Garfield/DriftLineRKF.hh"
#include "Garfield/Exceptions.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"

namespace {

void SampleRange(const double xmin, const double ymin, const double xmax,
                 const double ymax, TF2* f, double& zmin, double& zmax) {
  constexpr std::size_t n = 1000;
  const double dx = xmax - xmin;
  const double dy = ymax - ymin;
  zmin = std::numeric_limits<double>::max();
  zmax = -zmin;
  for (std::size_t i = 0; i < n; ++i) {
    const double z = f->Eval(xmin + Garfield::RndmUniform() * dx,
                             ymin + Garfield::RndmUniform() * dy);
    if (z < zmin) zmin = z;
    if (z > zmax) zmax = z;
  }
}

void SampleRange(TF1* f, double& ymin, double& ymax) {
  constexpr std::size_t n = 1000;
  ymin = std::numeric_limits<double>::max();
  ymax = -ymin;
  double xmin = 0.;
  double xmax = 1.;
  f->GetRange(xmin, xmax);
  const double dx = xmax - xmin;
  for (std::size_t i = 0; i < n; ++i) {
    const double y = f->Eval(xmin + dx * Garfield::RndmUniform());
    if (y < ymin) ymin = y;
    if (y > ymax) ymax = y;
  }
}

double Interpolate(const std::array<double, 1000>& y,
                   const std::array<double, 1000>& x, const double xx) {
  const double tol = 1.e-6 * fabs(x.back() - x.front());
  if (xx < x[0]) return y[0];
  const auto it1 = std::upper_bound(x.cbegin(), x.cend(), xx);
  if (it1 == x.cend()) return y.back();
  const auto it0 = std::prev(it1);
  const double dx = (*it1 - *it0);
  if (dx < tol) return y[it0 - x.cbegin()];
  const double f = (xx - *it0) / dx;
  return y[it0 - x.cbegin()] * (1. - f) + f * y[it1 - x.cbegin()];
}

}  // namespace

namespace Garfield {

ViewField::ViewField() : ViewBase("ViewField") {}

ViewField::ViewField(Sensor* sensor) : ViewBase("ViewField") {
  SetSensor(sensor);
}

ViewField::ViewField(Component* component) : ViewBase("ViewField") {
  SetComponent(component);
}

// Defined here (not defaulted in the header) so the unique_ptr<Sensor> member
// is destroyed where Sensor is a complete type.
ViewField::~ViewField() = default;

void ViewField::SetSensor(Sensor* sensor) {
  if (!sensor) throw Exception("ViewField::SetSensor: Null pointer");
  m_sensor = sensor;
  m_component = nullptr;
}

void ViewField::SetComponent(Component* component) {
  if (!component) throw Exception("ViewField::SetComponent: Null pointer");
  m_component = component;
  m_sensor = nullptr;
}

void ViewField::SetVoltageRange(const double vmin, const double vmax) {
  m_vmin = std::min(vmin, vmax);
  m_vmax = std::max(vmin, vmax);
  m_useAutoRange = false;
}

void ViewField::SetElectricFieldRange(const double emin, const double emax) {
  m_emin = std::min(emin, emax);
  m_emax = std::max(emin, emax);
  m_useAutoRange = false;
}

void ViewField::SetWeightingFieldRange(const double wmin, const double wmax) {
  m_wmin = std::min(wmin, wmax);
  m_wmax = std::max(wmin, wmax);
  m_useAutoRange = false;
}

void ViewField::SetMagneticFieldRange(const double bmin, const double bmax) {
  m_bmin = std::min(bmin, bmax);
  m_bmax = std::max(bmin, bmax);
  m_useAutoRange = false;
}

void ViewField::SetNumberOfContours(const std::size_t n) {
  if (n > 0) m_nContours = n;
}

void ViewField::SetNumberOfSamples1d(const std::size_t n) {
  m_nSamples1d = std::max(static_cast<std::size_t>(4), n);
}

void ViewField::SetNumberOfSamples2d(const std::size_t nx,
                                     const std::size_t ny) {
  m_nSamples2dX = std::max(static_cast<std::size_t>(4), nx);
  m_nSamples2dY = std::max(static_cast<std::size_t>(4), ny);
}

void ViewField::PlotContour(const std::string& option) {
  Draw2d(option, true, false, "", "CONT1Z");
}

void ViewField::Plot(const std::string& option, const std::string& drawopt) {
  std::string opt1;
  std::transform(drawopt.begin(), drawopt.end(), std::back_inserter(opt1),
                 toupper);
  if (opt1.find("CONT") != std::string::npos) {
    Draw2d(option, true, false, "", drawopt);
  } else {
    Draw2d(option, false, false, "", drawopt);
  }
}

void ViewField::PlotProfile(const double x0, const double y0, const double z0,
                            const double x1, const double y1, const double z1,
                            const std::string& option, const bool normalised) {
  DrawProfile(x0, y0, z0, x1, y1, z1, option, false, "", normalised);
}

void ViewField::PlotWeightingField(const std::string& label,
                                   const std::string& option,
                                   const std::string& drawopt, const double t) {
  Draw2d(option, false, true, label, drawopt, t);
}

void ViewField::PlotContourWeightingField(const std::string& label,
                                          const std::string& option) {
  Draw2d(option, true, true, label, "CONT1Z");
}

void ViewField::PlotProfileWeightingField(const std::string& label,
                                          const double x0, const double y0,
                                          const double z0, const double x1,
                                          const double y1, const double z1,
                                          const std::string& option,
                                          const bool normalised) {
  DrawProfile(x0, y0, z0, x1, y1, z1, option, true, label, normalised);
}

ViewField::Parameter ViewField::GetPar(const std::string& option,
                                       std::string& title, bool& bfield) const {
  bfield = false;
  std::string opt;
  std::transform(option.begin(), option.end(), std::back_inserter(opt),
                 toupper);
  // Transport parameters (internal option strings set by the Plot* methods).
  if (opt == "VD_E") {
    title = "electron drift velocity [cm/ns]";
    return Parameter::ElectronDriftVelocity;
  } else if (opt == "VD_H") {
    title = "hole drift velocity [cm/ns]";
    return Parameter::HoleDriftVelocity;
  } else if (opt == "VD_I") {
    title = "ion drift velocity [cm/ns]";
    return Parameter::IonDriftVelocity;
  } else if (opt == "ALPHA_E") {
    title = "electron Townsend coefficient [1/cm]";
    return Parameter::ElectronTownsend;
  } else if (opt == "ALPHA_H") {
    title = "hole Townsend coefficient [1/cm]";
    return Parameter::HoleTownsend;
  } else if (opt == "ETA_E") {
    title = "electron attachment coefficient [1/cm]";
    return Parameter::ElectronAttachment;
  } else if (opt == "ETA_H") {
    title = "hole attachment coefficient [1/cm]";
    return Parameter::HoleAttachment;
  }
  if (opt == "BMAG") {
    title = "field";
    bfield = true;
    return Parameter::Bmag;
  } else if (opt == "BX") {
    title = "field (x-component)";
    bfield = true;
    return Parameter::Bx;
  } else if (opt == "BY") {
    title = "field (y-component)";
    bfield = true;
    return Parameter::By;
  } else if (opt == "BZ") {
    title = "field (z-component)";
    bfield = true;
    return Parameter::Bz;
  } else if (opt == "V" || opt == "P" || opt == "PHI" ||
             opt.find("VOLT") != std::string::npos ||
             opt.find("POT") != std::string::npos) {
    title = "potential";
    return Parameter::Potential;
  } else if (opt == "E" || opt == "FIELD" || opt == "NORM" ||
             opt.find("MAG") != std::string::npos) {
    title = "field";
    return Parameter::Emag;
  } else if (opt.find("X") != std::string::npos) {
    title = "field (x-component)";
    return Parameter::Ex;
  } else if (opt.find("Y") != std::string::npos) {
    title = "field (y-component)";
    return Parameter::Ey;
  } else if (opt.find("Z") != std::string::npos) {
    title = "field (z-component)";
    return Parameter::Ez;
  }
  std::cerr << m_className << "::GetPar: Unknown option (" << option << ").\n";
  title = "potential";
  return Parameter::Potential;
}

void ViewField::Draw2d(const std::string& option, const bool contour,
                       const bool wfield, const std::string& electrode,
                       const std::string& drawopt, const double t) {
  if (!m_sensor && !m_component)
    throw Exception("Neither sensor nor component are defined");
  // When overlaying onto an existing frame, adopt its configuration
  // (viewing plane, plot limits, display unit), unless set explicitly.
  AdoptViewConfig(GetCanvas());
  // Determine the x-y range.
  if (!SetPlotLimits()) throw Exception("x-y range udefined");

  // Choose the display length unit (if automatic selection is enabled).
  ChooseLengthUnit(std::max(fabs(m_xMaxPlot - m_xMinPlot),
                            fabs(m_yMaxPlot - m_yMinPlot)));
  // When overlaying onto an existing frame, use the display unit that frame
  // was established with instead.
  if (RangeSet(GetCanvas())) AdoptDisplayUnit(GetCanvas());
  // Plot limits in display units (the pad/histogram coordinate system).
  const double ux0 = ToDisplay(m_xMinPlot), uy0 = ToDisplay(m_yMinPlot);
  const double ux1 = ToDisplay(m_xMaxPlot), uy1 = ToDisplay(m_yMaxPlot);

  // Determine the quantity to be plotted.
  std::string title;
  bool bfield = false;
  const Parameter par = GetPar(option, title, bfield);
  const bool transport = IsTransport(par);

  auto eval = [this, par, wfield, bfield, transport, electrode, t](
                  double* u, double* /*p*/) {
    // The function domain is in display units; convert (u, v) back to cm
    // before transforming to global coordinates.
    const double uc = ToInternal(u[0]);
    const double vc = ToInternal(u[1]);
    const double x = m_proj[0][0] * uc + m_proj[1][0] * vc + m_proj[2][0];
    const double y = m_proj[0][1] * uc + m_proj[1][1] * vc + m_proj[2][1];
    const double z = m_proj[0][2] * uc + m_proj[1][2] * vc + m_proj[2][2];
    return transport ? Transport(x, y, z, par)
           : wfield  ? Wfield(x, y, z, par, electrode, t)
           : bfield  ? Bfield(x, y, z, par)
                     : Efield(x, y, z, par);
  };
  const std::string fname = FindUnusedFunctionName("f2D");
  TF2 f2(fname.c_str(), eval, ux0, ux1, uy0, uy1, 0);

  // Set the x-y range.
  f2.SetRange(ux0, uy0, ux1, uy1);

  // Set the z-range.
  double zmin = m_vmin;
  double zmax = m_vmax;
  if (transport) {
    if (contour) title = "Contours of the " + title;
    // Transport parameters span a wide range; determine it from the map.
    SampleRange(ux0, uy0, ux1, uy1, &f2, zmin, zmax);
    if (zmax <= zmin) zmax = zmin + 1.;
  } else if (wfield) {
    if (contour) {
      title = "Contours of the weighting " + title;
    } else {
      title = "Weighting " + title;
    }
    if (m_useAutoRange) {
      SampleRange(ux0, uy0, ux1, uy1, &f2, zmin,
                  zmax);
    } else if (par == Parameter::Potential) {
      zmin = 0.;
      zmax = 1.;
    } else {
      zmin = m_wmin;
      zmax = m_wmax;
    }
  } else if (bfield) {
    if (contour) {
      title = "Contours of the magnetic " + title;
    } else {
      title = "Magnetic " + title;
    }
    if (m_useAutoRange) {
      SampleRange(ux0, uy0, ux1, uy1, &f2, zmin,
                  zmax);
    } else {
      zmin = m_bmin;
      zmax = m_bmax;
    }
  } else {
    if (contour) {
      title = "Contours of the electric " + title;
    } else {
      title = "Electric " + title;
    }
    if (par == Parameter::Potential) {
      if (m_useAutoRange) {
        if (m_component) {
          if (m_samplePotential || !m_component->GetVoltageRange(zmin, zmax)) {
            SampleRange(ux0, uy0, ux1, uy1, &f2,
                        zmin, zmax);
          }
        } else if (m_sensor) {
          if (m_samplePotential || !m_sensor->GetVoltageRange(zmin, zmax)) {
            SampleRange(ux0, uy0, ux1, uy1, &f2,
                        zmin, zmax);
          }
        }
      } else {
        zmin = m_vmin;
        zmax = m_vmax;
      }
    } else {
      if (m_useAutoRange) {
        SampleRange(ux0, uy0, ux1, uy1, &f2, zmin,
                    zmax);
      } else {
        zmin = m_emin;
        zmax = m_emax;
      }
    }
  }
  f2.SetMinimum(zmin);
  f2.SetMaximum(zmax);

  // Set the contours if requested.
  if (contour) {
    std::vector<double> level(m_nContours, 0.);
    if (m_nContours > 1) {
      // const double step = (zmax - zmin) / (m_nContours - 1.);
      // Space the contour levels strictly between zmin and zmax. 
      // A level placed exactly at the maximum (or minimum) is not drawn 
      // by ROOT (the extremum is a single point).
      const double step = (zmax - zmin) / (m_nContours + 1.);
      for (std::size_t i = 0; i < m_nContours; ++i) {
        level[i] = zmin + (i + 1) * step;
      }
    } else {
      level[0] = 0.5 * (zmax + zmin);
    }
    if (m_debug) {
      std::cout << m_className << "::Draw2d:\n"
                << "    Number of contours: " << m_nContours << "\n";
      for (std::size_t i = 0; i < m_nContours; ++i) {
        std::cout << "        Level " << i << " = " << level[i] << "\n";
      }
    }
    f2.SetContour(m_nContours, level.data());
  }

  // Set the resolution.
  f2.SetNpx(m_nSamples2dX);
  f2.SetNpy(m_nSamples2dY);

  // Set the labels.
  std::string labels = ";" + LabelX() + ";" + LabelY();
  f2.SetTitle(labels.c_str());

  auto pad = GetCanvas();
  pad->cd();
  pad->SetTitle(title.c_str());
  // If a frame already exists on the pad, overlay the field map onto it with
  // the "same" option so the existing axes/margins are not reset; otherwise
  // leave room on the right for the colour (z-axis) palette.
  std::string opt = drawopt;
  if (RangeSet(pad)) {
    opt += " same";
  } else {
    pad->SetRightMargin(0.15);
    // Record the plot configuration for later overlays. (Draw2d establishes
    // the frame through the function's own axes rather than SetupFrame,
    // which would otherwise do this.)
    StoreViewConfig(pad, m_xMinPlot, m_yMinPlot, m_xMaxPlot, m_yMaxPlot);
  }
  f2.DrawCopy(opt.c_str());
  gPad->Update();
}

void ViewField::Plot3d(const std::string& option, const bool ogl) {
  if (!m_sensor && !m_component)
    throw Exception("Neither sensor nor component are defined");
  auto pad3d = GetCanvas();
  if (!pad3d) {
    std::cerr << m_className << "::Plot3d: No current pad.\n";
    return;
  }
  pad3d->cd();
  if (!SetPlotLimits()) throw Exception("x-y range undefined");

  // If no geometry has established a 3D view on the pad (i.e. Plot3d is used
  // standalone rather than overlaid), set one up from the 3D extent of the
  // projection plane, padding the (degenerate) plane-normal direction.
  // When overlaying, SetupView3d reuses the existing view and adopts the
  // display unit it was established with.
  double xmn = 1.e30, ymn = 1.e30, zmn = 1.e30;
  double xmx = -1.e30, ymx = -1.e30, zmx = -1.e30;
  const double uc[4] = {m_xMinPlot, m_xMaxPlot, m_xMaxPlot, m_xMinPlot};
  const double vc[4] = {m_yMinPlot, m_yMinPlot, m_yMaxPlot, m_yMaxPlot};
  for (int k = 0; k < 4; ++k) {
    const double x =
        m_proj[0][0] * uc[k] + m_proj[1][0] * vc[k] + m_proj[2][0];
    const double y =
        m_proj[0][1] * uc[k] + m_proj[1][1] * vc[k] + m_proj[2][1];
    const double z =
        m_proj[0][2] * uc[k] + m_proj[1][2] * vc[k] + m_proj[2][2];
    xmn = std::min(xmn, x); xmx = std::max(xmx, x);
    ymn = std::min(ymn, y); ymx = std::max(ymx, y);
    zmn = std::min(zmn, z); zmx = std::max(zmx, z);
  }
  const double eps =
      0.1 * std::max({xmx - xmn, ymx - ymn, zmx - zmn, 1.e-6});
  if (xmx - xmn < eps) { xmn -= eps; xmx += eps; }
  if (ymx - ymn < eps) { ymn -= eps; ymx += eps; }
  if (zmx - zmn < eps) { zmn -= eps; zmx += eps; }
  if (!pad3d->GetView()) {
    ChooseLengthUnit(std::max({xmx - xmn, ymx - ymn, zmx - zmn}));
  }
  SetupView3d(xmn, ymn, zmn, xmx, ymx, zmx, true);

  std::string title;
  bool bfield = false;
  const Parameter par = GetPar(option, title, bfield);

  // Evaluate the (electric) field/potential at plane coordinates (u, v).
  auto eval = [this, par](const double u, const double v) {
    const double x = m_proj[0][0] * u + m_proj[1][0] * v + m_proj[2][0];
    const double y = m_proj[0][1] * u + m_proj[1][1] * v + m_proj[2][1];
    const double z = m_proj[0][2] * u + m_proj[1][2] * v + m_proj[2][2];
    return Efield(x, y, z, par);
  };

  // Sample the field into a histogram on the projection plane.
  const int npx = std::max<int>(2, static_cast<int>(m_nSamples2dX));
  const int npy = std::max<int>(2, static_cast<int>(m_nSamples2dY));
  const std::string hname = FindUnusedHistogramName("hField3d");
  TH2D hist(hname.c_str(), "", npx, m_xMinPlot, m_xMaxPlot, npy, m_yMinPlot,
            m_yMaxPlot);
  hist.SetDirectory(nullptr);
  for (int ix = 1; ix <= npx; ++ix) {
    const double u = hist.GetXaxis()->GetBinCenter(ix);
    for (int iy = 1; iy <= npy; ++iy) {
      const double v = hist.GetYaxis()->GetBinCenter(iy);
      hist.SetBinContent(ix, iy, eval(u, v));
    }
  }

  // Determine the value range and the contour levels: the sampled range of
  // the plane (auto), or the range set by the user (SetVoltageRange /
  // SetElectricFieldRange), consistent with Draw2d.
  double zmin = hist.GetMinimum();
  double zmax = hist.GetMaximum();
  if (!m_useAutoRange) {
    if (par == Parameter::Potential) {
      zmin = m_vmin;
      zmax = m_vmax;
    } else {
      zmin = m_emin;
      zmax = m_emax;
    }
  }
  if (zmax <= zmin) {
    zmin -= 1.;
    zmax += 1.;
  }
  const int nLevels = std::max<int>(2, static_cast<int>(m_nContours));
  std::vector<double> level(nLevels);
  const double step = (zmax - zmin) / (nLevels - 1.);
  for (int i = 0; i < nLevels; ++i) level[i] = zmin + i * step;
  hist.SetContour(nLevels, level.data());

  // Extract the contour lines (in plane coordinates) on a scratch canvas - the
  // "LIST" option stores the contour graphs in the gROOT "contours" special -
  // and map each point into 3D. Do the mapping while the graphs are alive.
  struct Line3d {
    short col;
    std::vector<float> pts;
  };
  std::vector<Line3d> lines;
  {
    TCanvas scratch(FindUnusedCanvasName("cScratch").c_str(), "", 10, 10);
    scratch.cd();
    hist.Draw("CONT Z LIST");
    scratch.Update();
    auto contours = dynamic_cast<TObjArray*>(
        gROOT->GetListOfSpecials()->FindObject("contours"));
    const int ncol = gStyle->GetNumberOfColors();
    if (contours) {
      const int nc = contours->GetSize();
      for (int i = 0; i < nc; ++i) {
        auto glist = dynamic_cast<TList*>(contours->At(i));
        if (!glist) continue;
        const int idx = (nc > 1) ? (i * (ncol - 1)) / (nc - 1) : 0;
        const short col = TColor::GetColorPalette(idx);
        TIter next(glist);
        while (auto obj = next()) {
          auto g = dynamic_cast<TGraph*>(obj);
          if (!g || g->GetN() < 2) continue;
          const int n = g->GetN();
          Line3d line;
          line.col = col;
          line.pts.reserve(3 * n);
          for (int k = 0; k < n; ++k) {
            const double u = g->GetX()[k];
            const double v = g->GetY()[k];
            line.pts.push_back(ToDisplay(m_proj[0][0] * u + m_proj[1][0] * v +
                                         m_proj[2][0]));
            line.pts.push_back(ToDisplay(m_proj[0][1] * u + m_proj[1][1] * v +
                                         m_proj[2][1]));
            line.pts.push_back(ToDisplay(m_proj[0][2] * u + m_proj[1][2] * v +
                                         m_proj[2][2]));
          }
          lines.push_back(std::move(line));
        }
      }
    }
  }

  // Draw the contour lines and the plane outline onto the 3D pad,
  // replacing those drawn by a previous call on this pad (so that e.g.
  // re-plotting or animations do not accumulate stale lines). Content from
  // other views or methods is not touched. Tracking is enabled only within
  // this method: other methods of this view draw untracked content.
  pad3d->cd();
  RemoveDrawnObjects(pad3d);
  m_trackDrawnObjects = true;
  for (auto& line : lines) {
    const int n = line.pts.size() / 3;
    auto pl = new TPolyLine3D(n, line.pts.data());
    pl->SetLineColor(line.col);
    pl->SetLineWidth(1);
    pl->SetBit(kCanDelete);
    pl->Draw("same");
    RegisterDrawnObject(pl);
  }
  // Outline of the projection plane.
  const double us[5] = {m_xMinPlot, m_xMaxPlot, m_xMaxPlot, m_xMinPlot,
                        m_xMinPlot};
  const double vs[5] = {m_yMinPlot, m_yMinPlot, m_yMaxPlot, m_yMaxPlot,
                        m_yMinPlot};
  std::vector<float> frame;
  frame.reserve(15);
  for (int k = 0; k < 5; ++k) {
    frame.push_back(
        ToDisplay(m_proj[0][0] * us[k] + m_proj[1][0] * vs[k] + m_proj[2][0]));
    frame.push_back(
        ToDisplay(m_proj[0][1] * us[k] + m_proj[1][1] * vs[k] + m_proj[2][1]));
    frame.push_back(
        ToDisplay(m_proj[0][2] * us[k] + m_proj[1][2] * vs[k] + m_proj[2][2]));
  }
  auto outline = new TPolyLine3D(5, frame.data());
  outline->SetLineColor(kGray + 2);
  outline->SetLineStyle(2);
  outline->SetBit(kCanDelete);
  outline->Draw("same");
  RegisterDrawnObject(outline);
  m_trackDrawnObjects = false;

  pad3d->Modified();
  pad3d->Update();
  StyleAxes3d(pad3d);
  // Open an interactive GL viewer (in addition to the canvas), once the
  // current plotting sequence (including any subsequent overlays) is done.
  if (ogl) AttachGLViewer(pad3d);
}

void ViewField::DrawProfile(const double x0, const double y0, const double z0,
                            const double x1, const double y1, const double z1,
                            const std::string& option, const bool wfield,
                            const std::string& electrode,
                            const bool normalised) {
  if (!m_sensor && !m_component)
    throw Exception("Neither sensor nor component are defined");
  // Check the distance between the two points.
  double dx = x1 - x0;
  double dy = y1 - y0;
  double dz = z1 - z0;
  if (dx * dx + dy * dy + dz * dz <= 0.)
    throw Exception("Start and end points coincide");
  // Determine the quantity to be plotted.
  std::string title;
  bool bfield = false;
  const Parameter par = GetPar(option, title, bfield);
  const bool transport = IsTransport(par);

  double t0 = 0.;
  double t1 = 1.;
  std::size_t dir = 3;
  if (fabs(dy) + fabs(dz) < 1.e-6 * fabs(dx)) {
    t0 = x0;
    t1 = x1;
    dir = 0;
  } else if (fabs(dx) + fabs(dz) < 1.e-6 * fabs(dy)) {
    t0 = y0;
    t1 = y1;
    dir = 1;
  } else if (fabs(dx) + fabs(dy) < 1.e-6 * fabs(dz)) {
    t0 = z0;
    t1 = z1;
    dir = 2;
  } else if (!normalised) {
    t1 = sqrt(dx * dx + dy * dy + dz * dz);
    dx /= t1;
    dy /= t1;
    dz /= t1;
  }

  // The profile axis is a length (in cm) in every case except the normalised
  // distance; choose and apply the display unit accordingly.
  const bool lengthAxis = (dir <= 2) || !normalised;
  if (lengthAxis) ChooseLengthUnit(fabs(t1 - t0));
  const double axisScale = lengthAxis ? m_lengthScale : 1.;

  auto eval = [this, par, wfield, bfield, transport, electrode, dir, x0, y0, z0,
               dx, dy, dz, axisScale](double* u, double* /*p*/) {
    // The function domain is in display units; convert back to cm.
    const double t = u[0] / axisScale;
    double x = dir == 0 ? t : x0;
    double y = dir == 1 ? t : y0;
    double z = dir == 2 ? t : z0;
    if (dir > 2) {
      x += t * dx;
      y += t * dy;
      z += t * dz;
    }
    return transport ? Transport(x, y, z, par)
           : wfield  ? Wfield(x, y, z, par, electrode)
           : bfield  ? Bfield(x, y, z, par)
                     : Efield(x, y, z, par);
  };

  const std::string fname = FindUnusedFunctionName("fProfile");
  TF1 f1(fname.c_str(), eval, t0 * axisScale, t1 * axisScale, 0);

  double fmin = m_vmin;
  double fmax = m_vmax;
  if (transport) {
    // Transport parameters span a wide range; determine it from the profile.
    SampleRange(&f1, fmin, fmax);
    if (fmax <= fmin) fmax = fmin + 1.;
  } else if (wfield) {
    title = "weighting " + title;
    if (par == Parameter::Potential) {
      if (m_useAutoRange && m_samplePotential) {
        SampleRange(&f1, fmin, fmax);
      } else {
        fmin = 0.;
        fmax = 1.;
      }
    } else {
      if (m_useAutoRange) {
        SampleRange(&f1, fmin, fmax);
      } else {
        fmin = m_wmin;
        fmax = m_wmax;
      }
    }
  } else if (bfield) {
    title = "magnetic " + title;
    if (m_useAutoRange) {
      SampleRange(&f1, fmin, fmax);
    } else {
      fmin = m_bmin;
      fmax = m_bmax;
    }
  } else {
    title = "electric " + title;
    if (par == Parameter::Potential) {
      if (m_useAutoRange) {
        if (m_component) {
          if (m_samplePotential || !m_component->GetVoltageRange(fmin, fmax)) {
            SampleRange(&f1, fmin, fmax);
          }
        } else if (m_sensor) {
          if (m_samplePotential || !m_sensor->GetVoltageRange(fmin, fmax)) {
            SampleRange(&f1, fmin, fmax);
          }
        }
      } else {
        fmin = m_vmin;
        fmax = m_vmax;
      }
    } else {
      if (m_useAutoRange) {
        SampleRange(&f1, fmin, fmax);
      } else {
        fmin = m_emin;
        fmax = m_emax;
      }
    }
  }
  f1.SetMinimum(fmin);
  f1.SetMaximum(fmax);

  const std::string u = " [" + m_lengthLabel + "]";
  std::string labels = ";normalised distance;";
  if (dir == 0) {
    labels = ";#it{x}" + u + ";";
  } else if (dir == 1) {
    labels = ";#it{y}" + u + ";";
  } else if (dir == 2) {
    labels = ";#it{z}" + u + ";";
  } else if (!normalised) {
    labels = ";distance" + u + ";";
  }
  if (transport) {
    labels += title;
  } else if (bfield) {
    labels += "#it{B}";
    if (par == Parameter::Bx) {
      labels += "_{x}";
    } else if (par == Parameter::By) {
      labels += "_{y}";
    } else if (par == Parameter::Bz) {
      labels += "_{z}";
    }
    labels += " [T]";
  } else if (par == Parameter::Potential) {
    labels += "#phi";
    if (wfield) {
      labels += "_{w}";
    } else {
      labels += " [V]";
    }
  } else {
    labels += "#it{E}";
    if (wfield) {
      labels += "_{w";
      if (par != Parameter::Emag) labels += ",";
    } else if (par != Parameter::Emag) {
      labels += "_{";
    }
    if (par == Parameter::Ex) {
      labels += "x";
    } else if (par == Parameter::Ey) {
      labels += "y";
    } else if (par == Parameter::Ez) {
      labels += "z";
    }
    if (wfield || par != Parameter::Emag) labels += "}";
    if (wfield) {
      labels += " [1/cm]";
    } else {
      labels += " [V/cm]";
    }
  }
  f1.SetTitle(labels.c_str());
  f1.SetNpx(m_nSamples1d);

  auto pad = GetCanvas();
  pad->cd();
  title = "Profile plot of the " + title;
  pad->SetTitle(title.c_str());
  f1.DrawCopy();
  gPad->Update();
}

bool ViewField::SetPlotLimits() {
  if (m_userPlotLimits) return true;
  double xmin = 0., ymin = 0., xmax = 0., ymax = 0.;
  if (m_userBox) {
    if (PlotLimitsFromUserBox(xmin, ymin, xmax, ymax)) {
      m_xMinPlot = xmin;
      m_xMaxPlot = xmax;
      m_yMinPlot = ymin;
      m_yMaxPlot = ymax;
      return true;
    }
  }
  // Try to get the area/bounding box from the sensor/component.
  bool ok = false;

  if (m_sensor) {
    ok = PlotLimits(m_sensor, xmin, ymin, xmax, ymax);
  } else {
    ok = PlotLimits(m_component, xmin, ymin, xmax, ymax);
  }
  if (ok) {
    m_xMinPlot = xmin;
    m_xMaxPlot = xmax;
    m_yMinPlot = ymin;
    m_yMaxPlot = ymax;
  }
  return ok;
}

double ViewField::Efield(const double x, const double y, const double z,
                         const Parameter par) const {
  // Compute the field.
  double ex = 0., ey = 0., ez = 0., volt = 0.;
  int status = 0;
  Medium* medium = nullptr;
  if (!m_sensor) {
    m_component->ElectricField(x, y, z, ex, ey, ez, volt, medium, status);
  } else {
    m_sensor->ElectricField(x, y, z, ex, ey, ez, volt, medium, status);
  }
  if (m_useStatus && status != 0) return m_vBkg;
  switch (par) {
    case Parameter::Potential:
      return volt;
    case Parameter::Emag:
      return sqrt(ex * ex + ey * ey + ez * ez);
    case Parameter::Ex:
      return ex;
    case Parameter::Ey:
      return ey;
    case Parameter::Ez:
      return ez;
    default:
      break;
  }
  return volt;
}

double ViewField::Wfield(const double x, const double y, const double z,
                         const Parameter par, const std::string& electrode,
                         const double t) const {
  if (par == Parameter::Potential) {
    double v = 0.;
    if (m_sensor) {
      v = m_sensor->WeightingPotential(x, y, z, electrode);
      if (t > 0.) {
        v += m_sensor->DelayedWeightingPotential(x, y, z, t, electrode);
      }
    } else {
      v = m_component->WeightingPotential(x, y, z, electrode);
      if (t > 0.) {
        v += m_component->DelayedWeightingPotential(x, y, z, t, electrode);
      }
    }
    // Outside the region where the weighting potential is defined there is
    // nothing to draw. Plot it as zero: neither the contour painter nor the
    // sampling of the plot range can do anything with a NaN.
    return std::isnan(v) ? 0. : v;
  }
  // TODO: delayed component.
  double ex = 0., ey = 0., ez = 0.;
  if (!m_sensor) {
    m_component->WeightingField(x, y, z, ex, ey, ez, electrode);
  } else {
    m_sensor->WeightingField(x, y, z, ex, ey, ez, electrode);
  }

  switch (par) {
    case Parameter::Emag:
      return sqrt(ex * ex + ey * ey + ez * ez);
    case Parameter::Ex:
      return ex;
    case Parameter::Ey:
      return ey;
    case Parameter::Ez:
      return ez;
    default:
      break;
  }
  return 0.;
}

double ViewField::Bfield(const double x, const double y, const double z,
                         const Parameter par) const {
  // Compute the field.
  double bx = 0., by = 0., bz = 0.;
  int status = 0;
  if (!m_sensor) {
    m_component->MagneticField(x, y, z, bx, by, bz, status);
  } else {
    m_sensor->MagneticField(x, y, z, bx, by, bz, status);
  }
  if (m_useStatus && status != 0) return 0.;
  switch (par) {
    case Parameter::Bmag:
      return sqrt(bx * bx + by * by + bz * bz);
    case Parameter::Bx:
      return bx;
    case Parameter::By:
      return by;
    case Parameter::Bz:
      return bz;
    default:
      break;
  }
  return 0.;
}

Sensor* ViewField::GetTransportSensor() {
  if (m_sensor) return m_sensor;
  if (!m_component) return nullptr;
  // Wrap the component in an internal sensor so we can reuse the sensor-level
  // transport resolution (component map or medium lookup).
  if (!m_localSensor) {
    m_localSensor.reset(new Sensor());
    m_localSensor->AddComponent(m_component);
  }
  return m_localSensor.get();
}

double ViewField::Transport(const double x, const double y, const double z,
                            const Parameter par) {
  Sensor* sensor = GetTransportSensor();
  if (!sensor) return 0.;
  const double bkg = m_useStatus ? m_vBkg : 0.;
  double vx = 0., vy = 0., vz = 0.;
  bool ok = false;
  switch (par) {
    case Parameter::ElectronDriftVelocity:
      ok = sensor->ElectronVelocity(x, y, z, vx, vy, vz);
      break;
    case Parameter::HoleDriftVelocity:
      ok = sensor->HoleVelocity(x, y, z, vx, vy, vz);
      break;
    case Parameter::IonDriftVelocity:
      ok = sensor->IonVelocity(x, y, z, vx, vy, vz);
      break;
    case Parameter::ElectronTownsend: {
      double alpha = 0.;
      return sensor->ElectronTownsend(x, y, z, alpha) ? alpha : bkg;
    }
    case Parameter::HoleTownsend: {
      double alpha = 0.;
      return sensor->HoleTownsend(x, y, z, alpha) ? alpha : bkg;
    }
    case Parameter::ElectronAttachment: {
      double eta = 0.;
      if (!sensor->ElectronAttachment(x, y, z, eta)) return bkg;
      if (eta < 0.) {
        // A negative value signals that the coefficient is actually a rate
        // (e.g. from a lifetime-based TCAD attachment map) rather than a
        // coefficient per unit length; convert it using the drift speed.
        if (!sensor->ElectronVelocity(x, y, z, vx, vy, vz)) return bkg;
        const double v = sqrt(vx * vx + vy * vy + vz * vz);
        if (v <= 0.) return bkg;
        eta = fabs(eta) / v;
      }
      return eta;
    }
    case Parameter::HoleAttachment: {
      double eta = 0.;
      if (!sensor->HoleAttachment(x, y, z, eta)) return bkg;
      if (eta < 0.) {
        if (!sensor->HoleVelocity(x, y, z, vx, vy, vz)) return bkg;
        const double v = sqrt(vx * vx + vy * vy + vz * vz);
        if (v <= 0.) return bkg;
        eta = fabs(eta) / v;
      }
      return eta;
    }
    default:
      return 0.;
  }
  // Drift velocity: return the magnitude (drift speed).
  return ok ? sqrt(vx * vx + vy * vy + vz * vz) : bkg;
}

void ViewField::PlotDriftVelocity(const std::string& carrier,
                                  const std::string& drawopt) {
  std::string opt = "VD_E";
  if (carrier == "h" || carrier == "H") {
    opt = "VD_H";
  } else if (carrier == "i" || carrier == "I") {
    opt = "VD_I";
  }
  Plot(opt, drawopt);
}

void ViewField::PlotTownsend(const std::string& carrier,
                             const std::string& drawopt) {
  const std::string opt =
      (carrier == "h" || carrier == "H") ? "ALPHA_H" : "ALPHA_E";
  Plot(opt, drawopt);
}

void ViewField::PlotAttachment(const std::string& carrier,
                               const std::string& drawopt) {
  const std::string opt =
      (carrier == "h" || carrier == "H") ? "ETA_H" : "ETA_E";
  Plot(opt, drawopt);
}

void ViewField::PlotProfileDriftVelocity(const double x0, const double y0,
                                         const double z0, const double x1,
                                         const double y1, const double z1,
                                         const std::string& carrier,
                                         const bool normalised) {
  std::string opt = "VD_E";
  if (carrier == "h" || carrier == "H") {
    opt = "VD_H";
  } else if (carrier == "i" || carrier == "I") {
    opt = "VD_I";
  }
  DrawProfile(x0, y0, z0, x1, y1, z1, opt, false, "", normalised);
}

void ViewField::PlotProfileTownsend(const double x0, const double y0,
                                    const double z0, const double x1,
                                    const double y1, const double z1,
                                    const std::string& carrier,
                                    const bool normalised) {
  const std::string opt =
      (carrier == "h" || carrier == "H") ? "ALPHA_H" : "ALPHA_E";
  DrawProfile(x0, y0, z0, x1, y1, z1, opt, false, "", normalised);
}

void ViewField::PlotProfileAttachment(const double x0, const double y0,
                                      const double z0, const double x1,
                                      const double y1, const double z1,
                                      const std::string& carrier,
                                      const bool normalised) {
  const std::string opt =
      (carrier == "h" || carrier == "H") ? "ETA_H" : "ETA_E";
  DrawProfile(x0, y0, z0, x1, y1, z1, opt, false, "", normalised);
}

void ViewField::PlotFieldLines(const std::vector<double>& x0,
                               const std::vector<double>& y0,
                               const std::vector<double>& z0,
                               const bool electron, const bool axis,
                               const short col) {
  if (x0.empty() || y0.empty() || z0.empty())
    throw Exception("x0, y0 or z0 is empty");
  const size_t nLines = x0.size();
  if (y0.size() != nLines || z0.size() != nLines)
    throw Exception("Mismatch in number of x/y/z coordinates");
  if (!m_sensor && !m_component)
    throw Exception("Neither sensor nor component are defined");
  auto pad = GetCanvas();
  pad->cd();
  pad->SetTitle("Field lines");
  // When overlaying onto an existing frame, adopt its configuration
  // (viewing plane, plot limits, display unit), unless set explicitly.
  AdoptViewConfig(pad);
  // Determine the plot limits when creating a new frame; reuse the existing
  // frame when overlaying.
  if (axis || !RangeSet(pad)) {
    if (!SetPlotLimits())
      throw Exception("Could not determine the plot limits");
    ChooseLengthUnit(std::max(fabs(m_xMaxPlot - m_xMinPlot),
                              fabs(m_yMaxPlot - m_yMinPlot)));
  }
  SetupFrame(m_xMinPlot, m_yMinPlot, m_xMaxPlot, m_yMaxPlot, axis);
  pad->Update();

  DriftLineRKF drift;
  Sensor sensor;
  if (m_sensor) {
    drift.SetSensor(m_sensor);
  } else {
    double xmin = 0., ymin = 0., zmin = 0.;
    double xmax = 0., ymax = 0., zmax = 0.;
    if (!m_component->GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax)) {
      if (m_userBox) {
        sensor.SetArea(m_xMinBox, m_yMinBox, m_zMinBox, m_xMaxBox, m_yMaxBox,
                       m_zMaxBox);
      }
    }
    sensor.AddComponent(m_component);
    drift.SetSensor(&sensor);
  }
  const double lx = 0.01 * fabs(m_xMaxPlot - m_xMinPlot);
  const double ly = 0.01 * fabs(m_yMaxPlot - m_yMinPlot);
  drift.SetMaximumStepSize(std::min(lx, ly));
  if (m_debug) {
    std::cout << m_className << "::PlotFieldLines:\n"
              << "    Max. step size: " << std::min(lx, ly) << " cm.\n"
              << "    Plotting " << nLines << " lines.\n";
  }
  for (size_t i = 0; i < nLines; ++i) {
    std::vector<std::array<float, 3> > xl;
    if (m_debug) {
      std::printf("    Line %5zu: (%10.3f, %10.3f, %10.3f)\n", i, x0[i], y0[i],
                  z0[i]);
    }
    if (!drift.FieldLine(x0[i], y0[i], z0[i], xl, electron)) continue;
    DrawLine(xl, col, 1);
  }
  pad->Update();
}

bool ViewField::EqualFluxIntervals(const double x0, const double y0,
                                   const double z0, const double x1,
                                   const double y1, const double z1,
                                   std::vector<double>& xf,
                                   std::vector<double>& yf,
                                   std::vector<double>& zf,
                                   const std::size_t nPoints) const {
  if (nPoints < 2) throw Exception("Number of flux lines must be > 1");

  // Set integration intervals.
  constexpr std::size_t nV = 5;
  // Compute the inplane vector normal to the track.
  const double xp = (y1 - y0) * m_plane[2] - (z1 - z0) * m_plane[1];
  const double yp = (z1 - z0) * m_plane[0] - (x1 - x0) * m_plane[2];
  const double zp = (x1 - x0) * m_plane[1] - (y1 - y0) * m_plane[0];
  // Compute the total flux, accepting positive and negative parts.
  double q = 0.;
  if (m_component) {
    q = m_component->IntegrateFluxLine(x0, y0, z0, x1, y1, z1, xp, yp, zp,
                                       20 * nV, 0);
  } else {
    q = m_sensor->IntegrateFluxLine(x0, y0, z0, x1, y1, z1, xp, yp, zp, 20 * nV,
                                    0);
  }
  const int isign = q > 0 ? +1 : -1;
  if (m_debug) {
    std::cout << m_className << "::EqualFluxIntervals:\n";
    std::printf("    Total flux: %15.8e\n", q);
  }
  // Compute the 1-sided flux in a number of steps.
  double fsum = 0.;
  std::size_t nOtherSign = 0;
  double s0 = -1.;
  double s1 = -1.;
  constexpr size_t nSteps = 1000;
  std::array<double, nSteps> sTab;
  std::array<double, nSteps> fTab;
  constexpr double ds = 1. / nSteps;
  const double dx = (x1 - x0) * ds;
  const double dy = (y1 - y0) * ds;
  const double dz = (z1 - z0) * ds;
  for (size_t i = 0; i < nSteps; ++i) {
    const double x = x0 + i * dx;
    const double y = y0 + i * dy;
    const double z = z0 + i * dz;
    if (m_component) {
      q = m_component->IntegrateFluxLine(x, y, z, x + dx, y + dy, z + dz, xp,
                                         yp, zp, nV, isign);
    } else {
      q = m_sensor->IntegrateFluxLine(x, y, z, x + dx, y + dy, z + dz, xp, yp,
                                      zp, nV, isign);
    }
    sTab[i] = (i + 1) * ds;
    if (q > 0) {
      fsum += q;
      if (s0 < -0.5) s0 = i * ds;
      s1 = (i + 1) * ds;
    }
    if (q < 0) ++nOtherSign;
    fTab[i] = fsum;
  }
  if (m_debug) {
    std::printf("    Used flux: %15.8e V. Start: %10.3f End: %10.3f\n", fsum,
                s0, s1);
  }
  // Make sure that the sum is positive.
  if (fsum <= 0) {
    std::cerr << m_className << "::EqualFluxIntervals:\n"
              << "    1-Sided flux integral is not > 0.\n";
    return false;
  } else if (s0 < -0.5 || s1 < -0.5 || s1 <= s0) {
    std::cerr << m_className << "::EqualFluxIntervals:\n"
              << "    No flux interval without sign change found.\n";
    return false;
  } else if (nOtherSign > 0) {
    std::cerr << m_className << "::EqualFluxIntervals:\n"
              << " The flux changes sign over the line.\n";
  }
  // Normalise the flux.
  const double scale = (nPoints - 1) / fsum;
  for (size_t i = 0; i < nSteps; ++i) fTab[i] *= scale;

  // Compute new cluster position.
  for (size_t i = 0; i < nPoints; ++i) {
    double s = std::min(s1, std::max(s0, Interpolate(sTab, fTab, i)));
    xf.push_back(x0 + s * (x1 - x0));
    yf.push_back(y0 + s * (y1 - y0));
    zf.push_back(z0 + s * (z1 - z0));
  }
  return true;
}

bool ViewField::FixedFluxIntervals(const double x0, const double y0,
                                   const double z0, const double x1,
                                   const double y1, const double z1,
                                   std::vector<double>& xf,
                                   std::vector<double>& yf,
                                   std::vector<double>& zf,
                                   const double interval) const {
  if (interval <= 0.) throw Exception("Flux interval must be > 0");
  // Set integration intervals.
  constexpr std::size_t nV = 5;
  // Compute the inplane vector normal to the track.
  const double xp = (y1 - y0) * m_plane[2] - (z1 - z0) * m_plane[1];
  const double yp = (z1 - z0) * m_plane[0] - (x1 - x0) * m_plane[2];
  const double zp = (x1 - x0) * m_plane[1] - (y1 - y0) * m_plane[0];
  // Compute the total flux, accepting positive and negative parts.
  double q = 0.;
  if (m_component) {
    q = m_component->IntegrateFluxLine(x0, y0, z0, x1, y1, z1, xp, yp, zp,
                                       20 * nV, 0);
  } else {
    q = m_sensor->IntegrateFluxLine(x0, y0, z0, x1, y1, z1, xp, yp, zp, 20 * nV,
                                    0);
  }
  const int isign = q > 0 ? +1 : -1;
  if (m_debug) {
    std::cout << m_className << "::FixedFluxIntervals:\n";
    std::printf("    Total flux: %15.8e V\n", q);
  }
  // Compute the 1-sided flux in a number of steps.
  double fsum = 0.;
  std::size_t nOtherSign = 0;
  double s0 = -1.;
  constexpr size_t nSteps = 1000;
  std::array<double, nSteps> sTab;
  std::array<double, nSteps> fTab;
  constexpr double ds = 1. / nSteps;
  const double dx = (x1 - x0) * ds;
  const double dy = (y1 - y0) * ds;
  const double dz = (z1 - z0) * ds;
  for (size_t i = 0; i < nSteps; ++i) {
    const double x = x0 + i * dx;
    const double y = y0 + i * dy;
    const double z = z0 + i * dz;
    if (m_component) {
      q = m_component->IntegrateFluxLine(x, y, z, x + dx, y + dy, z + dz, xp,
                                         yp, zp, nV, isign);
    } else {
      q = m_sensor->IntegrateFluxLine(x, y, z, x + dx, y + dy, z + dz, xp, yp,
                                      zp, nV, isign);
    }
    sTab[i] = (i + 1) * ds;
    if (q > 0) {
      fsum += q;
      if (s0 < -0.5) s0 = i * ds;
    }
    if (q < 0) ++nOtherSign;
    fTab[i] = fsum;
  }
  // Make sure that the sum is positive.
  if (m_debug) {
    std::printf("    Used flux: %15.8e V. Start offset: %10.3f\n", fsum, s0);
  }
  if (fsum <= 0) {
    std::cerr << m_className << "::FixedFluxIntervals:\n"
              << "    1-Sided flux integral is not > 0.\n";
    return false;
  } else if (s0 < -0.5) {
    std::cerr << m_className << "::FixedFluxIntervals:\n"
              << "    No flux interval without sign change found.\n";
    return false;
  } else if (nOtherSign > 0) {
    std::cerr << m_className << "::FixedFluxIntervals:\n"
              << "    Warning: The flux changes sign over the line.\n";
  }

  double f = 0.;
  while (f < fsum) {
    const double s = Interpolate(sTab, fTab, f);
    f += interval;
    xf.push_back(x0 + s * (x1 - x0));
    yf.push_back(y0 + s * (y1 - y0));
    zf.push_back(z0 + s * (z1 - z0));
  }
  return true;
}
}  // namespace Garfield
