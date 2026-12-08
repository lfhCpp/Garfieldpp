#ifndef G_VIEW_BASE
#define G_VIEW_BASE

#include <TCanvas.h>

#include <algorithm>
#include <array>
#include <memory>
#include <string>

class TPad;
class TVirtualPad;
class TObject;

namespace Garfield {

class Sensor;
class Component;

/// Set Garfield style.
void SetDefaultStyle(const bool serif = false);

/// Set the colour palette used by the Garfield style for colour/field plots,
/// using the ROOT palette numbering (e.g. kBird, kViridis). Default: kBird.
/// Takes effect whether called before or after the first view is created.
void SetPalette(const int ncolors);

/// Base class for visualization classes.
///
/// Conventions:
/// - All coordinates and dimensions passed to a view (SetArea, SetPlane, ...)
///   are in cm. The display length unit (SetLengthUnit /
///   EnableAutoLengthUnit) only affects the plot axes.
/// - Viewers of spatial content provide Plot2d(...) and Plot3d(...) entry
///   points; where a generic Plot(twod, ...) exists, it is kept for
///   backward compatibility.
/// - 3D entry points take a final `ogl` flag (default true): in addition to
///   the (wireframe) rendering on the canvas, an interactive OpenGL viewer
///   is opened once the current plotting sequence has finished. No GL
///   viewer is opened in batch mode.
/// - To overlay several views on one pad: plot the "base" view first. It
///   establishes the frame (or 3D box), and records its configuration on
///   the pad; overlays automatically adopt the display unit, and - unless
///   set explicitly on the overlaying view - the viewing plane and the plot
///   limits. MatchView remains available to copy the configuration between
///   views explicitly (e.g. across canvases).

class ViewBase {
 public:
  /// Default constructor.
  ViewBase() = delete;
  /// Constructor.
  ViewBase(const std::string& name);
  /// Destructor.
  virtual ~ViewBase() = default;

  /// Set the canvas to be painted on.
  void SetCanvas(TPad* pad) { m_pad = pad; }
  /// Unset an external canvas.
  void SetCanvas() { m_pad = nullptr; }
  /// Retrieve the canvas.
  TPad* GetCanvas();

  /// Set the x- and y-axis limits
  /// (in local coordinates of the current viewing plane, if applicable).
  void SetArea(const double xmin, const double ymin, const double xmax,
               const double ymax);
  /// Set a bounding box (if applicable).
  virtual void SetArea(const double xmin, const double ymin, const double zmin,
                       const double xmax, const double ymax, const double zmax);
  /// Use default x- and y-axis limits
  /// (based on the bounding box of the sensor/component, if applicable).
  void SetArea() {
    m_userBox = false;
    m_userPlotLimits = false;
    m_adoptedPlotLimits = false;
  }

  /** Set the projection (viewing plane), if applicable.
   * \param fx,fy,fz normal vector
   * \param x0,y0,z0 in-plane point
   */
  virtual void SetPlane(const double fx, const double fy, const double fz,
                        const double x0, const double y0, const double z0);
  /// Set the projection plane specifying a hint for the in-plane x axis.
  virtual void SetPlane(const double fx, const double fy, const double fz,
                        const double x0, const double y0, const double z0,
                        const double hx, const double hy, const double hz);
  /// Rotate the viewing plane (angle in radian).
  void Rotate(const double angle);
  /// Set the viewing plane to x-y.
  void SetPlaneXY();
  /// Set the viewing plane to x-z.
  void SetPlaneXZ();
  /// Set the viewing plane to y-z.
  void SetPlaneYZ();
  /// Set the viewing plane to z-x.
  void SetPlaneZX();
  /// Set the viewing plane to z-y.
  void SetPlaneZY();

  /// Copy the viewing plane and plot area/limits from another view, so that
  /// this view can be superimposed on it with a consistent coordinate system.
  void MatchView(const ViewBase& view);

  /// Set the length unit used for the spatial axes of the plot. This affects
  /// the display only; all coordinates passed to the view (e.g. via SetArea)
  /// remain in cm, as everywhere else in Garfield++. Recognised units:
  /// "m", "cm" (default), "mm", "um"/"micron", "nm".
  void SetLengthUnit(const std::string& unit);
  /// Set a custom length unit for the spatial axes, specifying the display
  /// label and the number of display units per cm.
  void SetLengthUnit(const std::string& label, const double perCm);
  /// Automatically pick a suitable spatial length unit for each plot from its
  /// extent (default: off, i.e. cm throughout). An explicit call to
  /// SetLengthUnit disables the automatic choice again.
  void EnableAutoLengthUnit(const bool on = true) { m_autoLengthUnit = on; }

  /// Switch on/off debugging output.
  void EnableDebugging(const bool on = true) { m_debug = on; }

  /// Find an unused function name.
  static std::string FindUnusedFunctionName(const std::string& s);
  /// Find an unused histogram name.
  static std::string FindUnusedHistogramName(const std::string& s);
  /// Find an unused canvas name.
  static std::string FindUnusedCanvasName(const std::string& s);

 protected:
  std::string m_className{"ViewBase"};

  // Options
  bool m_debug{false};

  // Plot axis limits. m_adoptedPlotLimits records that the current limits
  // were adopted from a pad (AdoptViewConfig) rather than set by the user:
  // adopted limits are refreshed by the next adoption (and dropped when
  // plotting on a fresh pad), user-set ones are never overridden.
  bool m_userPlotLimits{false};
  bool m_adoptedPlotLimits{false};
  double m_xMinPlot{-1.};
  double m_xMaxPlot{1.};
  double m_yMinPlot{-1.};
  double m_yMaxPlot{1.};

  // Length unit for the (spatial) plot axes. Internal coordinates are always
  // in cm; m_lengthScale is the number of display units per cm, applied only
  // at the point where coordinates are handed to ROOT for drawing.
  double m_lengthScale{1.};
  std::string m_lengthLabel{"cm"};
  bool m_autoLengthUnit{false};

  // Bounding box. Some views re-derive m_*Box for the current plot (e.g.
  // replacing unset limits by the map boundaries, or extending to a full
  // period); m_*BoxUser always holds the pristine user-provided values, so
  // that each plot can restart the derivation from them (RestoreUserBox).
  bool m_userBox{false};
  double m_xMinBox{-1.};
  double m_xMaxBox{1.};
  double m_yMinBox{-1.};
  double m_yMaxBox{1.};
  double m_zMinBox{-1.};
  double m_zMaxBox{1.};
  double m_xMinBoxUser{-1.};
  double m_xMaxBoxUser{1.};
  double m_yMinBoxUser{-1.};
  double m_yMaxBoxUser{1.};
  double m_zMinBoxUser{-1.};
  double m_zMaxBoxUser{1.};
  // Reset the bounding box to the user-provided values.
  void RestoreUserBox() {
    m_xMinBox = m_xMinBoxUser;
    m_xMaxBox = m_xMaxBoxUser;
    m_yMinBox = m_yMinBoxUser;
    m_yMaxBox = m_yMaxBoxUser;
    m_zMinBox = m_zMinBoxUser;
    m_zMaxBox = m_zMaxBoxUser;
  }

  // Viewing plane (FPROJ).
  // Default projection: x-y at z = 0.
  std::array<std::array<double, 3>, 3> m_proj{
      {{{1, 0, 0}}, {{0, 1, 0}}, {{0, 0, 0}}}};
  std::array<double, 4> m_plane{{0, 0, 1, 0}};
  // Flag whether the viewing plane was set explicitly (via SetPlane...);
  // if not, an overlay adopts the plane recorded on the pad.
  bool m_userPlane{false};
  // Matrix used for projections (FPRMAT).
  std::array<std::array<double, 3>, 3> m_prmat{
      {{{1, 0, 0}}, {{0, 1, 0}}, {{0, 0, 1}}}};

  // Convert a length from internal units (cm) to display units and back.
  double ToDisplay(const double x) const { return x * m_lengthScale; }
  double ToInternal(const double x) const { return x / m_lengthScale; }
  // If automatic unit selection is enabled, pick a suitable spatial length
  // unit from the plot extent (given in cm). No-op otherwise.
  void ChooseLengthUnit(const double extentCm);

  // Update and invert the projection matrix.
  void UpdateProjectionMatrix();
  // Determine plane coordinates.
  template <typename T>
  void ToPlane(const T x, const T y, const T z, T& xp, T& yp) const {
    xp = m_prmat[0][0] * x + m_prmat[0][1] * y + m_prmat[0][2] * z;
    yp = m_prmat[1][0] * x + m_prmat[1][1] * y + m_prmat[1][2] * z;
  }
  // Determine plane coordinates in display units, for handing to ROOT drawing
  // primitives (project onto the viewing plane, then convert cm -> display).
  template <typename T>
  void ToPlaneDisplay(const T x, const T y, const T z, T& xp, T& yp) const {
    ToPlane(x, y, z, xp, yp);
    xp = static_cast<T>(ToDisplay(xp));
    yp = static_cast<T>(ToDisplay(yp));
  }
  // Determine whether a point is inside the bounding box.
  template <typename T>
  bool InBox(const std::array<T, 3>& x) const {
    if (!m_userBox) return true;
    if (x[0] < m_xMinBox || x[0] > m_xMaxBox || x[1] < m_yMinBox ||
        x[1] > m_yMaxBox || x[2] < m_zMinBox || x[2] > m_zMaxBox)
      return false;
    return true;
  }
  // Clip the line x0 - x1 to the extent of the bounding box.
  void Clip(const std::array<float, 3>& x0, const std::array<float, 3>& x1,
            std::array<float, 3>& xc) const;
  // Draw the projection of a line onto the current viewing plane.
  // alpha is the opacity (1 = opaque, the default; < 1 enables transparency).
  void DrawLine(const std::vector<std::array<float, 3> >& xl, const short col,
                const short lw, const double alpha = 1.);

  // Optional per-view layer tracking: when enabled, the primitives drawn by
  // this view are remembered so that the previous ones can be removed on the
  // next plot (keeping only the latest content of this view, without touching
  // the frame or content drawn by other views on the same pad).
  bool m_trackDrawnObjects{false};
  std::vector<TObject*> m_drawnObjects;
  // Remember an object just drawn on the current pad (no-op unless tracking).
  void RegisterDrawnObject(TObject* obj);
  // Remove this view's previously drawn objects from the given pad.
  void RemoveDrawnObjects(TPad* pad);

  // X-axis label for the current viewing plane.
  std::string LabelX();
  // Y-axis label for the current viewing plane.
  std::string LabelY();
  // Description of the current viewing plane.
  std::string PlaneDescription();

  bool PlotLimits(Sensor* sensor, double& xmin, double& ymin, double& xmax,
                  double& ymax) const;
  bool PlotLimits(Component* cmp, double& xmin, double& ymin, double& xmax,
                  double& ymax) const;
  bool PlotLimitsFromUserBox(double& xmin, double& ymin, double& xmax,
                             double& ymax) const;
  bool PlotLimits(std::array<double, 3>& bbmin, std::array<double, 3>& bbmax,
                  double& xmin, double& ymin, double& xmax, double& ymax) const;

  static bool RangeSet(TVirtualPad*);
  static void SetRange(TVirtualPad* pad, const double x0, const double y0,
                       const double x1, const double y1);

  /// Establish (or reuse) the 2D plotting frame on the current pad.
  /// If the pad already carries a frame/range (i.e. we are overlaying),
  /// its coordinate system is reused and never clobbered; otherwise the range
  /// [x0,x1] x [y0,y1] is set (with correct margins) and, if \a drawAxes, a
  /// frame with axis titles is drawn. When reusing and \a overlayPad is set,
  /// a transparent pad is created so filled content does not hide the base.
  /// Returns true if a new frame was created, false if an existing one was
  /// reused. If \a xtitle / \a ytitle are empty, the default labels for the
  /// current viewing plane are used.
  bool SetupFrame(const double x0, const double y0, const double x1,
                  const double y1, const bool drawAxes,
                  const bool overlayPad = false,
                  const std::string& xtitle = "",
                  const std::string& ytitle = "");

  /// Establish (or reuse) a 3D view (TView) on the current pad - the 3D
  /// analogue of SetupFrame. If the pad already carries a view (i.e. we are
  /// overlaying), it is reused and never replaced, and the display unit it
  /// was established with is adopted; otherwise a view spanning
  /// [x0,x1] x [y0,y1] x [z0,z1] is created, with axes if \a drawAxes.
  /// Establishing a view means overlaid 3D content lines up and renders at
  /// the right scale. Returns true if a new view was created, false if an
  /// existing one was reused.
  bool SetupView3d(const double x0, const double y0, const double z0,
                   const double x1, const double y1, const double z1,
                   const bool drawAxes);

  // Highest transparency (in per cent) at which TGeo volumes still render
  // when painted on a pad: the classic (non-GL) painter silently skips the
  // whole scene if it contains any volume with a higher transparency. (The
  // GL viewer renders any transparency.)
  static constexpr int kMaxPadTransparency = 50;

  // Style the 3D axes of the pad, if present: numeric labels and axis lines
  // in gray (instead of ROOT's default red/green/blue), and x/y/z titles
  // including the display length unit. To be called after the 3D content
  // has been drawn (the axes only exist once the pad has been painted).
  void StyleAxes3d(TVirtualPad* pad) const;

  // Schedule an interactive OpenGL viewer to be attached to the pad on the
  // next event-loop tick, i.e. once the current (synchronous) plotting
  // sequence has finished. Deferring matters: as soon as a GL viewer is
  // attached, the pad routes its updates to the viewer and the classic
  // canvas no longer receives subsequently drawn (overlay) content. At fire
  // time the GL scene is built from the complete pad, so canvas and GL
  // viewer both show the full overlay. No-op in batch mode; no-op at fire
  // time if the canvas is gone or a GL viewer is already attached.
  static void AttachGLViewer(TVirtualPad* pad);

  // Record this view's display length unit on the pad (as an invisible
  // marker in the list of primitives), so that views overlaying onto the
  // pad later can convert their coordinates consistently.
  void StoreDisplayUnit(TVirtualPad* pad) const;
  // Record this view's full plot configuration on the pad: display unit,
  // viewing plane, and the frame limits [x0, x1] x [y0, y1] (in cm, in
  // plane coordinates).
  void StoreViewConfig(TVirtualPad* pad, const double x0, const double y0,
                       const double x1, const double y1) const;
  // Adopt the display length unit recorded on the pad (by the view that
  // established the frame/3D view). Returns false if none is recorded.
  bool AdoptDisplayUnit(TVirtualPad* pad);
  // Adopt the plot configuration recorded on the pad (when overlaying onto
  // an existing frame): the display unit always, the viewing plane and the
  // plot limits only if they were not set explicitly on this view. Returns
  // false if the pad carries no frame or no recorded configuration.
  bool AdoptViewConfig(TVirtualPad* pad);

 private:
  // Current pad.
  TPad* m_pad{nullptr};
  std::unique_ptr<TCanvas> m_canvas;
};
}  // namespace Garfield
#endif
