#include "Garfield/ViewBase.hh"

#include <TAxis3D.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TH1.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTimer.h>
#include <TView.h>
#include <TVirtualPad.h>
#include <TVirtualViewer3D.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "Garfield/Component.hh"
#include "Garfield/Exceptions.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/Sensor.hh"

namespace {

// Colour palette used by the Garfield style (default: kBird). Overridable via
// Garfield::SetPalette.
int g_palette = kBird;

// Name of the (invisible) marker object used to record the plot
// configuration of a frame/3D view in the pad's list of primitives.
constexpr auto kViewConfigMarker = "gfViewConfig";

// Plot configuration recorded on a pad. Marker title formats:
// units only (3D views):  "u;<scale>;<label>"
// full (2D frames):       "f;<scale>;<proj 9x>;<plane 4x>;<limits 4x>;<label>"
struct PadViewConfig {
  double scale = 1.;
  std::string label = "cm";
  bool full = false;  // includes the viewing plane and the plot limits
  std::array<std::array<double, 3>, 3> proj;
  std::array<double, 4> plane;
  std::array<double, 4> limits;  // x0, y0, x1, y1 (cm, plane coordinates)
};

std::string FmtNum(const double v) {
  char buf[32];
  snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

void WriteViewConfigMarker(TVirtualPad* pad, const std::string& title) {
  if (!pad) return;
  auto primitives = pad->GetListOfPrimitives();
  if (!primitives) return;
  auto marker =
      dynamic_cast<TNamed*>(primitives->FindObject(kViewConfigMarker));
  if (marker) {
    marker->SetTitle(title.c_str());
    return;
  }
  // TNamed does not paint anything; it just rides along in the list.
  marker = new TNamed(kViewConfigMarker, title.c_str());
  marker->SetBit(kCanDelete);
  primitives->Add(marker);
}

bool ReadViewConfigMarker(TVirtualPad* pad, PadViewConfig& cfg) {
  if (!pad) return false;
  auto primitives = pad->GetListOfPrimitives();
  if (!primitives) return false;
  auto marker =
      dynamic_cast<TNamed*>(primitives->FindObject(kViewConfigMarker));
  if (!marker) return false;
  const std::string title = marker->GetTitle();
  const bool full = title.rfind("f;", 0) == 0;
  if (!full && title.rfind("u;", 0) != 0) return false;
  // Parse the numbers; the remainder is the unit label.
  std::vector<double> num;
  const std::size_t nNumbers = full ? 18 : 1;
  std::size_t pos = 2;
  for (std::size_t i = 0; i < nNumbers; ++i) {
    const auto sep = title.find(';', pos);
    if (sep == std::string::npos) return false;
    num.push_back(std::atof(title.substr(pos, sep - pos).c_str()));
    pos = sep + 1;
  }
  if (!(num[0] > 0.)) return false;
  cfg.scale = num[0];
  cfg.label = title.substr(pos);
  cfg.full = full;
  if (full) {
    for (std::size_t i = 0; i < 3; ++i) {
      for (std::size_t j = 0; j < 3; ++j) cfg.proj[i][j] = num[1 + 3 * i + j];
    }
    for (std::size_t i = 0; i < 4; ++i) cfg.plane[i] = num[10 + i];
    for (std::size_t i = 0; i < 4; ++i) cfg.limits[i] = num[14 + i];
  }
  return true;
}

// Attach an interactive OpenGL viewer to a pad, unless one is present.
void OpenGLViewer(TVirtualPad* pad) {
  if (!pad) return;
  if (pad->HasViewer3D()) {
    auto viewer = pad->GetViewer3D();
    if (viewer && strstr(viewer->ClassName(), "TGL")) return;
  }
  auto viewer = pad->GetViewer3D("ogl");
  // Keep the viewpoint when the scene is updated later on (e.g. drift-line
  // animations): by default the GL viewer resets its camera on every pad
  // update. Called via the interpreter, so that libRGL remains a runtime
  // plugin rather than a link-time dependency.
  if (viewer && strstr(viewer->ClassName(), "TGL")) {
    viewer->Execute("SetResetCamerasOnUpdate", "kFALSE");
  }
}

// One-shot timer opening GL viewers on the next event-loop tick (see the
// documentation of ViewBase::AttachGLViewer for why this is deferred).
class GLViewerScheduler : public TTimer {
 public:
  static GLViewerScheduler& Instance() {
    static GLViewerScheduler scheduler;
    return scheduler;
  }
  void Schedule(TCanvas* canvas, TVirtualPad* pad) {
    const auto match = [pad](const std::pair<TCanvas*, TVirtualPad*>& p) {
      return p.second == pad;
    };
    if (std::find_if(m_pending.begin(), m_pending.end(), match) ==
        m_pending.end()) {
      m_pending.emplace_back(canvas, pad);
    }
    Start(0, kTRUE);
  }
  Bool_t Notify() override {
    for (const auto& [canvas, pad] : m_pending) {
      // Skip pads whose canvas has been closed in the meantime.
      if (!gROOT->GetListOfCanvases()->FindObject(canvas)) continue;
      OpenGLViewer(pad);
    }
    m_pending.clear();
    TurnOff();
    return kTRUE;
  }

 private:
  GLViewerScheduler() : TTimer(0, kTRUE) {}
  std::vector<std::pair<TCanvas*, TVirtualPad*> > m_pending;
};

bool Invert(std::array<std::array<double, 3>, 3>& a) {
  // Compute cofactors.
  const double c11 = a[1][1] * a[2][2] - a[1][2] * a[2][1];
  const double c12 = a[1][2] * a[2][0] - a[1][0] * a[2][2];
  const double c13 = a[1][0] * a[2][1] - a[1][1] * a[2][0];
  const double c21 = a[2][1] * a[0][2] - a[2][2] * a[0][1];
  const double c22 = a[2][2] * a[0][0] - a[2][0] * a[0][2];
  const double c23 = a[2][0] * a[0][1] - a[2][1] * a[0][0];
  const double c31 = a[0][1] * a[1][2] - a[0][2] * a[1][1];
  const double c32 = a[0][2] * a[1][0] - a[0][0] * a[1][2];
  const double c33 = a[0][0] * a[1][1] - a[0][1] * a[1][0];
  const double t1 = fabs(a[0][0]);
  const double t2 = fabs(a[1][0]);
  const double t3 = fabs(a[2][0]);
  double det = 0.;
  double pivot = 0.;
  if (t2 < t1 && t3 < t1) {
    pivot = a[0][0];
    det = c22 * c33 - c23 * c32;
  } else if (t1 < t2 && t3 < t2) {
    pivot = a[1][0];
    det = c13 * c32 - c12 * c33;
  } else {
    pivot = a[2][0];
    det = c23 * c12 - c22 * c13;
  }
  if (det == 0.) return false;
  const double s = pivot / det;
  a[0][0] = s * c11;
  a[0][1] = s * c21;
  a[0][2] = s * c31;
  a[1][0] = s * c12;
  a[1][1] = s * c22;
  a[1][2] = s * c32;
  a[2][0] = s * c13;
  a[2][1] = s * c23;
  a[2][2] = s * c33;
  return true;
}

std::string Fmt(const double x) {
  char buf[100];
  snprintf(buf, 100, "%g", x);
  return std::string(buf);
}

}  // namespace

namespace Garfield {

void SetDefaultStyle(const bool serif) {
  auto style = gROOT->GetStyle("Garfield");
  if (style) return;
  style = new TStyle("Garfield", "Garfield Style");
  style->SetFillColor(1);
  style->SetFillStyle(1001);
  style->SetCanvasBorderMode(0);
  style->SetCanvasColor(0);
  style->SetCanvasDefH(600);
  style->SetCanvasDefW(600);
  style->SetPadBorderMode(0);
  style->SetPadColor(0);
  style->SetPadLeftMargin(0.15);
  style->SetPadBottomMargin(0.1);
  style->SetPadRightMargin(0.05);
  style->SetPadTopMargin(0.05);
  style->SetPadTickX(1);
  style->SetPadTickY(1);
  style->SetFrameFillColor(0);
  style->SetFrameBorderMode(0);
  style->SetDrawBorder(0);
  style->SetLegendBorderSize(0);

  style->SetGridColor(kGray);
  style->SetGridStyle(3);
  style->SetGridWidth(1);
  style->SetPadGridX(kTRUE);
  style->SetPadGridY(kTRUE);

  const double tsize = 0.04;
  style->SetTextSize(tsize);
  style->SetTitleStyle(0);
  style->SetTitleBorderSize(0);
  style->SetTitleColor(1, "xyz");
  style->SetTitleColor(1, "t");
  style->SetTitleFillColor(0);
  style->SetTitleOffset(1.2, "x");
  style->SetTitleOffset(0, "y");
  style->SetTitleSize(tsize, "xyz");
  style->SetTitleSize(tsize, "t");
  style->SetLegendTextSize(tsize);
  style->SetStatStyle(0);
  style->SetStatBorderSize(0);
  style->SetStatColor(0);
  style->SetStatFontSize(tsize);
  style->SetStatX(0.88);
  style->SetStatY(0.88);
  style->SetStatW(0.25);
  style->SetStatH(0.1);
  style->SetOptStat(111110);
  style->SetStatFormat("6.3g");
  style->SetLabelSize(tsize, "xyz");
  style->SetLabelOffset(0.01, "xyz");
  style->SetOptTitle(0);
  style->SetPaperSize(TStyle::kA4);
  style->SetFuncWidth(2);
  style->SetHistLineColor(kOrange - 3);
  style->SetAxisColor(kBlack, "X");
  style->SetAxisColor(kBlack, "Y");
  style->SetAxisColor(kBlack, "Z");
  style->SetNdivisions(505, "x");
  style->SetNdivisions(510, "y");
  style->SetMarkerStyle(20);
  style->SetMarkerSize(1.2);
  const short lw = 2;
  style->SetLineWidth(lw);
  style->SetLineStyleString(2, "[12 12]");
  style->SetFrameLineWidth(lw);
  style->SetHistLineWidth(lw);
  style->SetFuncWidth(lw);
  style->SetGridWidth(lw);

  const int font = serif ? 42 : 132;
  style->SetTextFont(font);
  style->SetLegendFont(font);
  style->SetStatFont(font);
  style->SetLabelFont(font, "xyz");
  style->SetTitleFont(font, "xyz");
  style->SetTitleFont(font, "t");

  style->cd();

  // Use a fine contour resolution so that field maps look smooth, and apply
  // the currently selected palette. This is done after cd() so that it also
  // updates the global (current) palette.
  style->SetNumberContours(64);
  style->SetPalette(g_palette);
}

void SetPalette(const int ncolors) {
  g_palette = ncolors;
  // Apply immediately so that a call made after the style has been created
  // still takes effect. TStyle::SetPalette also updates the global palette.
  auto style = gROOT->GetStyle("Garfield");
  if (style) {
    style->SetPalette(ncolors);
  } else {
    gStyle->SetPalette(ncolors);
  }
}

ViewBase::ViewBase(const std::string& name) : m_className(name) {
  SetDefaultStyle();
}

TPad* ViewBase::GetCanvas() {
  if (!m_pad) {
    std::string name = FindUnusedCanvasName("c" + m_className);
    if (!m_canvas) m_canvas.reset(new TCanvas(name.c_str(), ""));
    m_pad = m_canvas.get();
  }
  return m_pad;
}

bool ViewBase::RangeSet(TVirtualPad* pad) {
  if (!pad) return false;
  // A pad with no primitives has no frame/content to overlay onto, so it is
  // not considered "set" - even if a stale user range lingers on it (as is the
  // case after TPad::Clear, which removes the primitives but keeps the range).
  if (pad->GetListOfPrimitives()->GetSize() == 0) return false;
  return true;
}

void ViewBase::SetRange(TVirtualPad* pad, const double x0, const double y0,
                        const double x1, const double y1) {
  if (!pad) return;
  const double bm = pad->GetBottomMargin();
  const double lm = pad->GetLeftMargin();
  const double rm = pad->GetRightMargin();
  const double tm = pad->GetTopMargin();
  const double dx = x1 - x0;
  const double dy = y1 - y0;
  pad->Range(x0 - dx * (lm / (1. - rm - lm)), y0 - dy * (bm / (1. - tm - bm)),
             x1 + dx * (rm / (1. - rm - lm)), y1 + dy * (tm / (1. - tm - bm)));
}

bool ViewBase::SetupFrame(const double x0, const double y0, const double x1,
                          const double y1, const bool drawAxes,
                          const bool overlayPad, const std::string& xtitle,
                          const std::string& ytitle) {
  auto pad = GetCanvas();
  if (!pad) return false;
  pad->cd();
  // The pad's coordinate system is in display units. When overlaying, that is
  // the display unit of the view that established the frame, so adopt it
  // before converting the (cm) limits.
  if (RangeSet(pad)) AdoptDisplayUnit(pad);
  const double dx0 = ToDisplay(x0), dy0 = ToDisplay(y0);
  const double dx1 = ToDisplay(x1), dy1 = ToDisplay(y1);
  if (RangeSet(pad)) {
    // A frame/range already exists on this pad: overlay onto it without
    // clobbering the existing coordinate system.
    if (overlayPad) {
      // Draw into a transparent pad covering the whole canvas so that filled
      // content does not occlude what is underneath, reusing the same range.
      TPad* p = new TPad("overlay", "", 0, 0, 1, 1);
      // Copy the base pad's margins so the overlay's coordinate system lines
      // up with the plot underneath - which may reserve extra margin, e.g. on
      // the right for a colour palette.
      p->SetLeftMargin(pad->GetLeftMargin());
      p->SetRightMargin(pad->GetRightMargin());
      p->SetBottomMargin(pad->GetBottomMargin());
      p->SetTopMargin(pad->GetTopMargin());
      p->SetFillStyle(0);
      p->SetFrameFillStyle(0);
      p->Draw();
      p->cd();
      SetRange(p, dx0, dy0, dx1, dy1);
    }
    return false;
  }
  if (drawAxes) {
    auto frame = pad->DrawFrame(dx0, dy0, dx1, dy1);
    frame->GetXaxis()->SetTitle(xtitle.empty() ? LabelX().c_str()
                                               : xtitle.c_str());
    frame->GetYaxis()->SetTitle(ytitle.empty() ? LabelY().c_str()
                                               : ytitle.c_str());
  } else {
    SetRange(pad, dx0, dy0, dx1, dy1);
  }
  // Record the plot configuration (display unit, viewing plane, limits) so
  // later overlays can pick it up.
  StoreViewConfig(pad, x0, y0, x1, y1);
  return true;
}

bool ViewBase::SetupView3d(const double x0, const double y0, const double z0,
                           const double x1, const double y1, const double z1,
                           const bool drawAxes) {
  auto pad = GetCanvas();
  if (!pad) return false;
  pad->cd();
  // Reuse an existing 3D view (overlay) instead of replacing it. The view's
  // coordinate system is in the display unit of the view that established it,
  // so adopt that unit for our own cm -> display conversions.
  if (pad->GetView()) {
    AdoptDisplayUnit(pad);
    return false;
  }
  auto view = TView::CreateView(1, 0, 0);
  // The view's coordinate system is in display units; convert the (cm) box.
  view->SetRange(ToDisplay(x0), ToDisplay(y0), ToDisplay(z0), ToDisplay(x1),
                 ToDisplay(y1), ToDisplay(z1));
  if (drawAxes) view->ShowAxis();
  pad->SetView(view);
  // Record the display unit so later overlays can convert consistently.
  StoreDisplayUnit(pad);
  return true;
}

void ViewBase::StyleAxes3d(TVirtualPad* pad) const {
  if (!pad) return;
  // Make sure the pad has been painted (the axes only exist afterwards).
  pad->Update();
  auto ax3d = TAxis3D::GetPadAxis(pad);
  if (!ax3d) return;
  ax3d->SetLabelColor(kGray + 2);
  ax3d->SetAxisColor(kGray + 2);
  // The 3D axes are drawn in display units.
  const std::string unit = " [" + m_lengthLabel + "]";
  ax3d->SetXTitle(("#it{x}" + unit).c_str());
  ax3d->SetYTitle(("#it{y}" + unit).c_str());
  ax3d->SetZTitle(("#it{z}" + unit).c_str());
  // Move the titles away from the numeric labels.
  ax3d->GetXaxis()->SetTitleOffset(1.6);
  ax3d->GetYaxis()->SetTitleOffset(1.9);
  ax3d->GetZaxis()->SetTitleOffset(1.6);
  for (int i = 0; i < 3; ++i) {
    auto axis = i == 0 ? ax3d->GetXaxis()
              : i == 1 ? ax3d->GetYaxis()
                       : ax3d->GetZaxis();
    axis->SetTitleColor(kGray + 3);
  }
  pad->Modified();
  pad->Update();
}

void ViewBase::AttachGLViewer(TVirtualPad* pad) {
  // The interactive GL viewer cannot be created in batch mode.
  if (!pad || gROOT->IsBatch()) return;
  GLViewerScheduler::Instance().Schedule(pad->GetCanvas(), pad);
}

void ViewBase::StoreDisplayUnit(TVirtualPad* pad) const {
  WriteViewConfigMarker(pad,
                        "u;" + FmtNum(m_lengthScale) + ";" + m_lengthLabel);
}

void ViewBase::StoreViewConfig(TVirtualPad* pad, const double x0,
                               const double y0, const double x1,
                               const double y1) const {
  std::string title = "f;" + FmtNum(m_lengthScale);
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t j = 0; j < 3; ++j) title += ";" + FmtNum(m_proj[i][j]);
  }
  for (std::size_t i = 0; i < 4; ++i) title += ";" + FmtNum(m_plane[i]);
  for (const double v : {x0, y0, x1, y1}) title += ";" + FmtNum(v);
  title += ";" + m_lengthLabel;
  WriteViewConfigMarker(pad, title);
}

bool ViewBase::AdoptDisplayUnit(TVirtualPad* pad) {
  PadViewConfig cfg;
  if (!ReadViewConfigMarker(pad, cfg)) return false;
  m_lengthScale = cfg.scale;
  m_lengthLabel = cfg.label;
  return true;
}

bool ViewBase::AdoptViewConfig(TVirtualPad* pad) {
  // Only adopt when overlaying onto an existing frame.
  if (!pad || !RangeSet(pad)) {
    // A previously adopted configuration is only valid while overlaying;
    // when plotting on a fresh pad, revert to this view's own settings.
    if (m_adoptedPlotLimits) {
      m_userPlotLimits = false;
      m_adoptedPlotLimits = false;
    }
    return false;
  }
  PadViewConfig cfg;
  if (!ReadViewConfigMarker(pad, cfg)) return false;
  // Display unit: always adopt (needed for geometric consistency).
  m_lengthScale = cfg.scale;
  m_lengthLabel = cfg.label;
  if (!cfg.full) return true;
  // Check whether this view's plane coincides with the pad's.
  constexpr double tol = 1.e-6;
  bool samePlane = true;
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t j = 0; j < 3; ++j) {
      if (fabs(cfg.proj[i][j] - m_proj[i][j]) > tol) samePlane = false;
    }
  }
  for (std::size_t i = 0; i < 4; ++i) {
    if (fabs(cfg.plane[i] - m_plane[i]) > tol) samePlane = false;
  }
  // Viewing plane: adopt unless set explicitly on this view; in that case
  // keep the user's choice, but warn if it differs from the pad's.
  if (!m_userPlane) {
    if (!samePlane) {
      m_proj = cfg.proj;
      m_plane = cfg.plane;
      UpdateProjectionMatrix();
    }
  } else if (!samePlane) {
    std::cerr << m_className << "::AdoptViewConfig:\n"
              << "    Warning: overlaying with a viewing plane different "
              << "from the pad's;\n"
              << "    keeping this view's plane (use MatchView to copy the "
              << "pad view's).\n";
  }
  // Plot limits: adopt unless set explicitly on this view. Limits adopted
  // earlier (e.g. from a previous plot in a loop) are refreshed.
  if (!m_userPlotLimits || m_adoptedPlotLimits) {
    m_xMinPlot = cfg.limits[0];
    m_yMinPlot = cfg.limits[1];
    m_xMaxPlot = cfg.limits[2];
    m_yMaxPlot = cfg.limits[3];
    m_userPlotLimits = true;
    m_adoptedPlotLimits = true;
  }
  return true;
}

void ViewBase::MatchView(const ViewBase& view) {
  // Copy the viewing plane (and its projection matrix).
  m_proj = view.m_proj;
  m_plane = view.m_plane;
  m_prmat = view.m_prmat;
  m_userPlane = view.m_userPlane;
  // Copy the bounding box (and the pristine user values).
  m_userBox = view.m_userBox;
  m_xMinBox = view.m_xMinBox;
  m_xMaxBox = view.m_xMaxBox;
  m_yMinBox = view.m_yMinBox;
  m_yMaxBox = view.m_yMaxBox;
  m_zMinBox = view.m_zMinBox;
  m_zMaxBox = view.m_zMaxBox;
  m_xMinBoxUser = view.m_xMinBoxUser;
  m_xMaxBoxUser = view.m_xMaxBoxUser;
  m_yMinBoxUser = view.m_yMinBoxUser;
  m_yMaxBoxUser = view.m_yMaxBoxUser;
  m_zMinBoxUser = view.m_zMinBoxUser;
  m_zMaxBoxUser = view.m_zMaxBoxUser;
  // Copy the plot limits.
  m_userPlotLimits = view.m_userPlotLimits;
  m_adoptedPlotLimits = view.m_adoptedPlotLimits;
  m_xMinPlot = view.m_xMinPlot;
  m_xMaxPlot = view.m_xMaxPlot;
  m_yMinPlot = view.m_yMinPlot;
  m_yMaxPlot = view.m_yMaxPlot;
  // Copy the display length unit, so that an overlay shares the base's axes.
  m_lengthScale = view.m_lengthScale;
  m_lengthLabel = view.m_lengthLabel;
  m_autoLengthUnit = view.m_autoLengthUnit;
}

void ViewBase::SetLengthUnit(const std::string& unit) {
  m_autoLengthUnit = false;
  if (unit == "m") {
    m_lengthScale = 1.e-2;
    m_lengthLabel = "m";
  } else if (unit == "cm") {
    m_lengthScale = 1.;
    m_lengthLabel = "cm";
  } else if (unit == "mm") {
    m_lengthScale = 1.e1;
    m_lengthLabel = "mm";
  } else if (unit == "um" || unit == "micron" || unit == "micrometer" ||
             unit == "μm") {
    m_lengthScale = 1.e4;
    m_lengthLabel = "#mum";
  } else if (unit == "nm") {
    m_lengthScale = 1.e7;
    m_lengthLabel = "nm";
  } else {
    std::cerr << m_className << "::SetLengthUnit:\n    Unknown unit \'" << unit
              << "\'; keeping " << m_lengthLabel << ".\n";
  }
}

void ViewBase::SetLengthUnit(const std::string& label, const double perCm) {
  if (perCm <= 0.) {
    std::cerr << m_className << "::SetLengthUnit:\n    Units per cm must be "
              << "positive.\n";
    return;
  }
  m_autoLengthUnit = false;
  m_lengthLabel = label;
  m_lengthScale = perCm;
}

void ViewBase::ChooseLengthUnit(const double extentCm) {
  if (!m_autoLengthUnit) return;
  // Candidate units (display units per cm) and their labels, coarse to fine.
  constexpr std::size_t nUnits = 5;
  const double perCm[nUnits] = {1.e-2, 1., 1.e1, 1.e4, 1.e7};
  const std::string labels[nUnits] = {"m", "cm", "mm", "#mum", "nm"};
  const double e = fabs(extentCm);
  // Default to cm for a degenerate extent.
  m_lengthScale = 1.;
  m_lengthLabel = "cm";
  if (e <= 0.) return;
  // Pick the coarsest unit for which the extent is at least one unit; if even
  // the finest unit does not reach that, use the finest.
  for (std::size_t i = 0; i < nUnits; ++i) {
    m_lengthScale = perCm[i];
    m_lengthLabel = labels[i];
    if (e * perCm[i] >= 1.) break;
  }
}

void ViewBase::SetArea(const double xmin, const double ymin, const double xmax,
                       const double ymax) {
  // Check range, assign if non-null.
  if (xmin == xmax || ymin == ymax)
    throw Exception("Null area range not permitted");
  m_xMinPlot = std::min(xmin, xmax);
  m_yMinPlot = std::min(ymin, ymax);
  m_xMaxPlot = std::max(xmin, xmax);
  m_yMaxPlot = std::max(ymin, ymax);
  m_userPlotLimits = true;
  m_adoptedPlotLimits = false;
}

void ViewBase::SetArea(const double xmin, const double ymin, const double zmin,
                       const double xmax, const double ymax,
                       const double zmax) {
  // Check range, assign if non-null
  if (xmin == xmax || ymin == ymax || zmin == zmax)
    throw Exception("Null area range not permitted");
  m_xMinBox = std::min(xmin, xmax);
  m_yMinBox = std::min(ymin, ymax);
  m_zMinBox = std::min(zmin, zmax);
  m_xMaxBox = std::max(xmin, xmax);
  m_yMaxBox = std::max(ymin, ymax);
  m_zMaxBox = std::max(zmin, zmax);
  // Keep a pristine copy of the user values (m_*Box may be re-derived for
  // the current plot, see RestoreUserBox).
  m_xMinBoxUser = m_xMinBox;
  m_xMaxBoxUser = m_xMaxBox;
  m_yMinBoxUser = m_yMinBox;
  m_yMaxBoxUser = m_yMaxBox;
  m_zMinBoxUser = m_zMinBox;
  m_zMaxBoxUser = m_zMaxBox;
  m_userBox = true;
}

void ViewBase::SetPlane(const double fx, const double fy, const double fz,
                        const double x0, const double y0, const double z0) {
  // Calculate two in-plane vectors for the normal vector
  const double fnorm = sqrt(fx * fx + fy * fy + fz * fz);
  if (fnorm > 0 && fx * fx + fz * fz > 0) {
    const double fxz = sqrt(fx * fx + fz * fz);
    m_proj[0][0] = fz / fxz;
    m_proj[0][1] = 0;
    m_proj[0][2] = -fx / fxz;
    m_proj[1][0] = -fx * fy / (fxz * fnorm);
    m_proj[1][1] = (fx * fx + fz * fz) / (fxz * fnorm);
    m_proj[1][2] = -fy * fz / (fxz * fnorm);
    m_proj[2][0] = x0;
    m_proj[2][1] = y0;
    m_proj[2][2] = z0;
  } else if (fnorm > 0 && fy * fy + fz * fz > 0) {
    const double fyz = sqrt(fy * fy + fz * fz);
    m_proj[0][0] = (fy * fy + fz * fz) / (fyz * fnorm);
    m_proj[0][1] = -fx * fz / (fyz * fnorm);
    m_proj[0][2] = -fy * fz / (fyz * fnorm);
    m_proj[1][0] = 0;
    m_proj[1][1] = fz / fyz;
    m_proj[1][2] = -fy / fyz;
    m_proj[2][0] = x0;
    m_proj[2][1] = y0;
    m_proj[2][2] = z0;
  } else {
    std::cout << m_className << "::SetPlane:\n"
              << "    Normal vector has zero norm. No new projection set.\n";
  }

  // Store the plane description
  m_plane[0] = fx;
  m_plane[1] = fy;
  m_plane[2] = fz;
  m_plane[3] = fx * x0 + fy * y0 + fz * z0;
  m_userPlane = true;

  UpdateProjectionMatrix();
}

void ViewBase::SetPlane(const double fx, const double fy, const double fz,
                        const double x0, const double y0, const double z0,
                        const double hx, const double hy, const double hz) {
  const double fnorm = sqrt(fx * fx + fy * fy + fz * fz);
  if (fnorm < Small)
    throw Exception("Normal vector has zero norm. No new projection set");
  // Normalise the vector.
  const double wx = fx / fnorm;
  const double wy = fy / fnorm;
  const double wz = fz / fnorm;
  // Store the plane description.
  m_plane[0] = wx;
  m_plane[1] = wy;
  m_plane[2] = wz;
  m_plane[3] = wx * x0 + wy * y0 + wz * z0;

  double d = hx * wx + hy * wy + hz * wz;
  double ux = hx - d * wx;
  double uy = hy - d * wy;
  double uz = hz - d * wz;
  double unorm = std::sqrt(ux * ux + uy * uy + uz * uz);
  if (unorm < 1.e-10) {
    // Wrong in-plane x hint (close to norm).
    if (fy * fy + fz * fz > 0) {
      // Taking global x as in-plane x hint.
      ux = 1;
      uy = 0;
      uz = 0;
    } else {
      // Taking global y as in-plane x hint.
      ux = 0;
      uy = 1;
      uz = 0;
    }
    d = ux * wx + uy * wy + uz * wz;
    ux -= d * wx;
    uy -= d * wy;
    uz -= d * wz;
    unorm = std::sqrt(ux * ux + uy * uy + uz * uz);
  }
  ux /= unorm;
  uy /= unorm;
  uz /= unorm;

  m_prmat[0][0] = ux;
  m_prmat[1][0] = uy;
  m_prmat[2][0] = uz;
  // In-plane y = cross product [z,x]
  m_prmat[0][1] = wy * uz - wz * uy;
  m_prmat[1][1] = wz * ux - wx * uz;
  m_prmat[2][1] = wx * uy - wy * ux;
  m_prmat[0][2] = wx;
  m_prmat[1][2] = wy;
  m_prmat[2][2] = wz;

  for (std::size_t i = 0; i < 3; ++i) {
    m_proj[0][i] = m_prmat[i][0];
    m_proj[1][i] = m_prmat[i][1];
  }
  m_proj[2][0] = x0;
  m_proj[2][1] = y0;
  m_proj[2][2] = z0;
  m_userPlane = true;
  if (!Invert(m_prmat)) {
    std::cerr << m_className << "::SetPlane:\n"
              << "    Inversion failed; reset to default.\n";
    SetPlaneXY();
  }
  if (m_debug) {
    std::cout << m_className << "::SetPlane:\n    PRMAT:\n";
    for (size_t i = 0; i < 3; ++i) {
      std::printf("  %10.5f  %10.5f  %10.5f\n", m_prmat[i][0], m_prmat[i][1],
                  m_prmat[i][2]);
    }
    std::cout << "    PROJ:\n";
    for (size_t i = 0; i < 3; ++i) {
      std::printf("  %10.5f  %10.5f  %10.5f\n", m_proj[i][0], m_proj[i][1],
                  m_proj[i][2]);
    }
    std::cout << "   PLANE:\n";
    std::printf("  %10.5f  %10.5f  %10.5f  %10.5f\n", m_plane[0], m_plane[1],
                m_plane[2], m_plane[3]);
  }
}

void ViewBase::Rotate(const double theta) {
  // Rotate the axes
  double auxu[3], auxv[3];
  const double ctheta = cos(theta);
  const double stheta = sin(theta);
  for (int i = 0; i < 3; ++i) {
    auxu[i] = ctheta * m_proj[0][i] - stheta * m_proj[1][i];
    auxv[i] = stheta * m_proj[0][i] + ctheta * m_proj[1][i];
  }
  for (int i = 0; i < 3; ++i) {
    m_proj[0][i] = auxu[i];
    m_proj[1][i] = auxv[i];
  }

  UpdateProjectionMatrix();
}

void ViewBase::SetPlaneXY() {
  m_proj = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 0}}};
  m_plane = {0, 0, 1, 0};
  m_prmat = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
  m_userPlane = true;
}

void ViewBase::SetPlaneXZ() {
  m_proj = {{{1, 0, 0}, {0, 0, 1}, {0, 0, 0}}};
  m_plane = {0, 1, 0, 0};
  m_userPlane = true;
  UpdateProjectionMatrix();
}

void ViewBase::SetPlaneYZ() {
  m_proj = {{{0, 1, 0}, {0, 0, 1}, {0, 0, 0}}};
  m_plane = {1, 0, 0, 0};
  m_userPlane = true;
  UpdateProjectionMatrix();
}

void ViewBase::SetPlaneZX() {
  m_proj = {{{0, 0, 1}, {1, 0, 0}, {0, 0, 0}}};
  m_plane = {0, 1, 0, 0};
  m_userPlane = true;
  UpdateProjectionMatrix();
}

void ViewBase::SetPlaneZY() {
  m_proj = {{{0, 0, 1}, {0, 1, 0}, {0, 0, 0}}};
  m_plane = {1, 0, 0, 0};
  m_userPlane = true;
  UpdateProjectionMatrix();
}

std::string ViewBase::FindUnusedFunctionName(const std::string& s) {
  int idx = 0;
  std::string fname = s + "_0";
  while (gROOT->GetListOfFunctions()->FindObject(fname.c_str())) {
    ++idx;
    fname = s + "_" + std::to_string(idx);
  }
  return fname;
}

std::string ViewBase::FindUnusedHistogramName(const std::string& s) {
  int idx = 0;
  std::string hname = s + "_0";
  while (gDirectory->GetList()->FindObject(hname.c_str())) {
    ++idx;
    hname = s + "_" + std::to_string(idx);
  }
  return hname;
}

std::string ViewBase::FindUnusedCanvasName(const std::string& s) {
  int idx = 0;
  std::string hname = s + "_0";
  while (gROOT->GetListOfCanvases()->FindObject(hname.c_str())) {
    ++idx;
    hname = s + "_" + std::to_string(idx);
  }
  return hname;
}

void ViewBase::UpdateProjectionMatrix() {
  m_prmat[0][0] = m_proj[0][0];
  m_prmat[1][0] = m_proj[0][1];
  m_prmat[2][0] = m_proj[0][2];
  m_prmat[0][1] = m_proj[1][0];
  m_prmat[1][1] = m_proj[1][1];
  m_prmat[2][1] = m_proj[1][2];
  const double vnorm = sqrt(m_plane[0] * m_plane[0] + m_plane[1] * m_plane[1] +
                            m_plane[2] * m_plane[2]);
  if (vnorm <= 0.) {
    std::cerr << m_className << "::UpdateProjectionMatrix:\n"
              << "    Zero norm vector; reset to default.\n";
    SetPlaneXY();
    return;
  }
  m_prmat[0][2] = m_plane[0] / vnorm;
  m_prmat[1][2] = m_plane[1] / vnorm;
  m_prmat[2][2] = m_plane[2] / vnorm;
  if (!Invert(m_prmat)) {
    std::cerr << m_className << "::UpdateProjectionMatrix:\n"
              << "    Inversion failed; reset to default.\n";
    SetPlaneXY();
  }
}

void ViewBase::Clip(const std::array<float, 3>& x0,
                    const std::array<float, 3>& x1,
                    std::array<float, 3>& xc) const {
  xc.fill(0.);
  const bool in0 = InBox(x0);
  const bool in1 = InBox(x1);
  if (in0 == in1) return;
  xc = in0 ? x1 : x0;
  const std::array<float, 3> dx = {x1[0] - x0[0], x1[1] - x0[1], x1[2] - x0[2]};
  std::array<double, 3> bmin = {m_xMinBox, m_yMinBox, m_zMinBox};
  std::array<double, 3> bmax = {m_xMaxBox, m_yMaxBox, m_zMaxBox};
  for (size_t i = 0; i < 3; ++i) {
    if (dx[i] == 0. || (xc[i] >= bmin[i] && xc[i] <= bmax[i])) continue;
    const double b = xc[i] < bmin[i] ? bmin[i] : bmax[i];
    const double s = (b - xc[i]) / dx[i];
    xc[i] = b;
    for (size_t j = 0; j < 3; ++j) {
      if (j != i) xc[j] += dx[j] * s;
    }
  }
}

void ViewBase::DrawLine(const std::vector<std::array<float, 3> >& xl,
                        const short col, const short lw, const double alpha) {
  const size_t nP = xl.size();
  if (nP < 2) return;

  std::vector<float> xgr;
  std::vector<float> ygr;
  // Project onto the viewing plane (in cm) and convert to display units.
  auto addPoint = [&](const float x, const float y, const float z) {
    float xp = 0., yp = 0.;
    ToPlane(x, y, z, xp, yp);
    xgr.push_back(ToDisplay(xp));
    ygr.push_back(ToDisplay(yp));
  };
  // Draw the accumulated segment as a self-owned graph on the pad (and remember
  // it, so it can be removed on the next plot of this view).
  auto drawSegment = [&]() {
    if (xgr.empty()) return;
    auto gr = new TGraph(xgr.size(), xgr.data(), ygr.data());
    if (alpha < 1.) {
      gr->SetLineColorAlpha(col, alpha);
    } else {
      gr->SetLineColor(col);
    }
    gr->SetLineWidth(lw);
    gr->SetBit(kCanDelete);
    gr->Draw("Lsame");
    RegisterDrawnObject(gr);
    xgr.clear();
    ygr.clear();
  };
  auto x0 = xl[0];
  bool in0 = InBox(x0);
  if (in0) addPoint(x0[0], x0[1], x0[2]);
  for (std::size_t j = 1; j < nP; ++j) {
    auto x1 = xl[j];
    bool in1 = InBox(x1);
    if (in1 != in0) {
      std::array<float, 3> xc;
      Clip(x0, x1, xc);
      addPoint(xc[0], xc[1], xc[2]);
    }
    if (in1) {
      addPoint(x1[0], x1[1], x1[2]);
    } else {
      drawSegment();
    }
    x0 = x1;
    in0 = in1;
  }
  drawSegment();
}

void ViewBase::RegisterDrawnObject(TObject* obj) {
  if (m_trackDrawnObjects && obj) m_drawnObjects.push_back(obj);
}

void ViewBase::RemoveDrawnObjects(TPad* pad) {
  if (pad) {
    auto prims = pad->GetListOfPrimitives();
    for (auto obj : m_drawnObjects) {
      // Only touch objects still present on the pad (guards against content
      // removed in the meantime, e.g. by an external Clear).
      if (prims && prims->FindObject(obj)) {
        prims->Remove(obj);
        delete obj;
      }
    }
  }
  m_drawnObjects.clear();
}

std::string ViewBase::LabelX() {
  std::string xLabel = "";
  constexpr double tol = 1.e-4;
  // x portion
  if (fabs(m_proj[0][0] - 1) < tol) {
    xLabel = "#it{x}";
  } else if (fabs(m_proj[0][0] + 1) < tol) {
    xLabel = "#minus#it{x}";
  } else if (fabs(m_proj[0][0]) > tol) {
    xLabel = Fmt(m_proj[0][0]) + " #it{x}";
  }

  // y portion
  if (!xLabel.empty()) {
    if (m_proj[0][1] < -tol) {
      xLabel += " #minus ";
    } else if (m_proj[0][1] > tol) {
      xLabel += " #plus ";
    }
    if (fabs(m_proj[0][1] - 1) < tol || fabs(m_proj[0][1] + 1) < tol) {
      xLabel += "#it{y}";
    } else if (fabs(m_proj[0][1]) > tol) {
      xLabel += Fmt(fabs(m_proj[0][1])) + " #it{y}";
    }
  } else {
    if (fabs(m_proj[0][1] - 1) < tol) {
      xLabel = "#it{y}";
    } else if (fabs(m_proj[0][1] + 1) < tol) {
      xLabel = "#minus#it{y}";
    } else if (fabs(m_proj[0][1]) > tol) {
      xLabel = Fmt(m_proj[0][1]) + " #it{y}";
    }
  }

  // z portion
  if (!xLabel.empty()) {
    if (m_proj[0][2] < -tol) {
      xLabel += " #minus ";
    } else if (m_proj[0][2] > tol) {
      xLabel += " #plus ";
    }
    if (fabs(m_proj[0][2] - 1) < tol || fabs(m_proj[0][2] + 1) < tol) {
      xLabel += "#it{z}";
    } else if (fabs(m_proj[0][2]) > tol) {
      xLabel += Fmt(fabs(m_proj[0][2])) + " #it{z}";
    }
  } else {
    if (fabs(m_proj[0][2] - 1) < tol) {
      xLabel = "#it{z}";
    } else if (fabs(m_proj[0][2] + 1) < tol) {
      xLabel = "#minus#it{z}";
    } else if (fabs(m_proj[0][2]) > tol) {
      xLabel = Fmt(m_proj[0][2]) + " #it{z}";
    }
  }

  // Unit
  xLabel += " [" + m_lengthLabel + "]";
  return xLabel;
}

std::string ViewBase::LabelY() {
  std::string yLabel = "";
  constexpr double tol = 1.e-4;
  // x portion
  if (fabs(m_proj[1][0] - 1) < tol) {
    yLabel = "#it{x}";
  } else if (fabs(m_proj[1][0] + 1) < tol) {
    yLabel = "#minus#it{x}";
  } else if (fabs(m_proj[1][0]) > tol) {
    yLabel = Fmt(m_proj[1][0]) + " #it{x}";
  }

  // y portion
  if (!yLabel.empty()) {
    if (m_proj[1][1] < -tol) {
      yLabel += " #minus ";
    } else if (m_proj[1][1] > tol) {
      yLabel += " #plus ";
    }
    if (fabs(m_proj[1][1] - 1) < tol || fabs(m_proj[1][1] + 1) < tol) {
      yLabel += "#it{y}";
    } else if (fabs(m_proj[1][1]) > tol) {
      yLabel += Fmt(fabs(m_proj[1][1])) + " #it{y}";
    }
  } else {
    if (fabs(m_proj[1][1] - 1) < tol) {
      yLabel = "#it{y}";
    } else if (fabs(m_proj[1][1] + 1) < tol) {
      yLabel = "#minus#it{y}";
    } else if (fabs(m_proj[1][1]) > tol) {
      yLabel = Fmt(m_proj[1][1]) + " #it{y}";
    }
  }

  // z portion
  if (!yLabel.empty()) {
    if (m_proj[1][2] < -tol) {
      yLabel += " #minus ";
    } else if (m_proj[1][2] > tol) {
      yLabel += " #plus ";
    }
    if (fabs(m_proj[1][2] - 1) < tol || fabs(m_proj[1][2] + 1) < tol) {
      yLabel += "#it{z}";
    } else if (fabs(m_proj[1][2]) > tol) {
      yLabel += Fmt(fabs(m_proj[1][2])) + " #it{z}";
    }
  } else {
    if (fabs(m_proj[1][2] - 1) < tol) {
      yLabel = "#it{z}";
    } else if (fabs(m_proj[1][2] + 1) < tol) {
      yLabel = "#minus#it{z}";
    } else if (fabs(m_proj[1][2]) > tol) {
      yLabel = Fmt(m_proj[1][2]) + " #it{z}";
    }
  }

  // Unit
  yLabel += " [" + m_lengthLabel + "]";
  return yLabel;
}

std::string ViewBase::PlaneDescription() {
  std::string description;

  constexpr double tol = 1.e-4;
  // x portion
  if (fabs(m_plane[0] - 1) < tol) {
    description = "x";
  } else if (fabs(m_plane[0] + 1) < tol) {
    description = "-x";
  } else if (fabs(m_plane[0]) > tol) {
    description = Fmt(m_plane[0]) + " x";
  }

  // y portion
  if (!description.empty()) {
    if (m_plane[1] < -tol) {
      description += " - ";
    } else if (m_plane[1] > tol) {
      description += " + ";
    }
    if (fabs(m_plane[1] - 1) < tol || fabs(m_plane[1] + 1) < tol) {
      description += "y";
    } else if (fabs(m_plane[1]) > tol) {
      description += Fmt(fabs(m_plane[1])) + " y";
    }
  } else {
    if (fabs(m_plane[1] - 1) < tol) {
      description = "y";
    } else if (fabs(m_plane[1] + 1) < tol) {
      description = "-y";
    } else if (fabs(m_plane[1]) > tol) {
      description = Fmt(m_plane[1]) + " y";
    }
  }

  // z portion
  if (!description.empty()) {
    if (m_plane[2] < -tol) {
      description += " - ";
    } else if (m_plane[2] > tol) {
      description += " + ";
    }
    if (fabs(m_plane[2] - 1) < tol || fabs(m_plane[2] + 1) < tol) {
      description += "z";
    } else if (fabs(m_plane[2]) > tol) {
      description += Fmt(fabs(m_plane[2])) + " z";
    }
  } else {
    if (fabs(m_plane[2] - 1) < tol) {
      description = "z";
    } else if (fabs(m_plane[2] + 1) < tol) {
      description = "-z";
    } else if (fabs(m_plane[2]) > tol) {
      description = Fmt(m_plane[2]) + " z";
    }
  }

  // Constant
  description += " = " + Fmt(m_plane[3]);
  return description;
}

bool ViewBase::PlotLimits(Sensor* sensor, double& xmin, double& ymin,
                          double& xmax, double& ymax) const {
  if (!sensor) return false;
  // Try to get the area/bounding box from the sensor/component.
  std::array<double, 3> bbmin;
  std::array<double, 3> bbmax;
  if (!sensor->GetArea(bbmin[0], bbmin[1], bbmin[2], bbmax[0], bbmax[1],
                       bbmax[2]))
    throw Exception(
        "Sensor area is not defined. Please set the plot limits explicitly "
        "(SetArea)");
  return PlotLimits(bbmin, bbmax, xmin, ymin, xmax, ymax);
}

bool ViewBase::PlotLimits(Component* cmp, double& xmin, double& ymin,
                          double& xmax, double& ymax) const {
  if (!cmp) return false;
  // Try to get the area/bounding box from the sensor/component.
  std::array<double, 3> bbmin;
  std::array<double, 3> bbmax;
  if (!cmp->GetBoundingBox(bbmin[0], bbmin[1], bbmin[2], bbmax[0], bbmax[1],
                           bbmax[2]))
    throw Exception(
        "Bounding box of the component is not defined. Please set the plot "
        "limits explicitly (SetArea)");
  if (std::isinf(bbmin[0]) || std::isinf(bbmax[0]) || std::isinf(bbmin[1]) ||
      std::isinf(bbmax[1]) || std::isinf(bbmin[2]) || std::isinf(bbmax[2])) {
    std::array<double, 3> cellmin = {0., 0., 0.};
    std::array<double, 3> cellmax = {0., 0., 0.};
    if (!cmp->GetElementaryCell(cellmin[0], cellmin[1], cellmin[2], cellmax[0],
                                cellmax[1], cellmax[2]))
      throw Exception(
          "Cell boundaries are not defined. Please set the plot limits "
          "explicitly (SetArea)");
    for (size_t i = 0; i < 3; ++i) {
      if (std::isinf(bbmin[i]) || std::isinf(bbmax[i])) {
        bbmin[i] = cellmin[i];
        bbmax[i] = cellmax[i];
      }
    }
  }
  return PlotLimits(bbmin, bbmax, xmin, ymin, xmax, ymax);
}

bool ViewBase::PlotLimitsFromUserBox(double& xmin, double& ymin, double& xmax,
                                     double& ymax) const {
  std::array<double, 3> bbmin = {m_xMinBox, m_yMinBox, m_zMinBox};
  std::array<double, 3> bbmax = {m_xMaxBox, m_yMaxBox, m_zMaxBox};
  return PlotLimits(bbmin, bbmax, xmin, ymin, xmax, ymax);
}

bool ViewBase::PlotLimits(std::array<double, 3>& bbmin,
                          std::array<double, 3>& bbmax, double& xmin,
                          double& ymin, double& xmax, double& ymax) const {
  constexpr double tol = 1.e-4;
  double umin[2] = {-std::numeric_limits<double>::max(),
                    -std::numeric_limits<double>::max()};
  double umax[2] = {std::numeric_limits<double>::max(),
                    std::numeric_limits<double>::max()};
  for (std::size_t i = 0; i < 3; ++i) {
    bbmin[i] -= m_proj[2][i];
    bbmax[i] -= m_proj[2][i];
    for (std::size_t j = 0; j < 2; ++j) {
      if (fabs(m_proj[j][i]) < tol) continue;
      const double t1 = bbmin[i] / m_proj[j][i];
      const double t2 = bbmax[i] / m_proj[j][i];
      const double tmin = std::min(t1, t2);
      const double tmax = std::max(t1, t2);
      if (tmin > umin[j] && tmin < umax[j]) umin[j] = tmin;
      if (tmax < umax[j] && tmax > umin[j]) umax[j] = tmax;
    }
  }
  xmin = umin[0];
  xmax = umax[0];
  ymin = umin[1];
  ymax = umax[1];
  return true;
}

}  // namespace Garfield
