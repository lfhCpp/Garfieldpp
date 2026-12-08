#ifndef G_VIEW_FIELD
#define G_VIEW_FIELD

#include <Rtypes.h>

#include <memory>
#include <string>
#include <vector>

#include "Garfield/ViewBase.hh"

namespace Garfield {

class Sensor;
class Component;

/// Visualize the potential or electric field of a component or sensor.

class ViewField : public ViewBase {
 public:
  /// Default constructor.
  ViewField();
  /// Constructor from sensor.
  explicit ViewField(Sensor* sensor);
  explicit ViewField(std::nullptr_t) = delete;
  /// Constructor from component.
  explicit ViewField(Component* component);
  /// Destructor.
  ~ViewField();

  /// Set the sensor for which to plot the field.
  void SetSensor(Sensor* sensor);
  /// Set the component for which to plot the field.
  void SetComponent(Component* component);

  /// Set the plot limits for the potential.
  void SetVoltageRange(const double vmin, const double vmax);
  /// Set the plot limits for the electric field.
  void SetElectricFieldRange(const double emin, const double emax);
  /// Set the plot limits for the weighting field.
  void SetWeightingFieldRange(const double wmin, const double wmax);
  /// Set the plot limits for the magnetic field.
  void SetMagneticFieldRange(const double bmin, const double bmax);

  /// Set the number of contour levels.
  void SetNumberOfContours(const std::size_t n);
  /// Set the number of points used for drawing 1D functions.
  void SetNumberOfSamples1d(const std::size_t n);
  /// Set the number of points used for drawing 2D functions.
  void SetNumberOfSamples2d(const std::size_t nx, const std::size_t ny);

  /** Make a contour plot of the electric potential, electric field,
   * or magnetic field.
   * \param option quantity to be plotted
   * - potential: "v", "voltage", "p", "potential"
   * - magnitude of the electric field: "emag", "field"
   * - x-component of the electric field: "ex"
   * - y-component of the electric field: "ey"
   * - z-component of the electric field: "ez"
   * - magnitude of the magnetic field: "bmag"
   * - x-component of the magnetic field: "bx"
   * - y-component of the magnetic field: "by"
   * - z-component of the magnetic field: "bz"
   **/
  void PlotContour(const std::string& option = "v");
  /** Plot field/potential contour lines in 3D, on the plane of the current
   * projection. If the pad already carries a 3D view (e.g. a geometry was
   * plotted first) it is reused so the contours are overlaid; otherwise a new
   * view is set up. Also outlines the projection plane. Contour lines drawn
   * by a previous call on the same pad are replaced.
   * \param option quantity to be plotted (see PlotContour)
   * \param ogl open an interactive OpenGL viewer in addition to the canvas
   *            (ignored in batch mode)
   **/
  void Plot3d(const std::string& option = "v", const bool ogl = true);
  /** Make a 2D plot of the electric potential, electric field or
   * magnetic field.
   * \param option quantity to be plotted (see PlotContour)
   * \param drawopt option string passed to TF2::Draw
   **/
  void Plot(const std::string& option = "v",
            const std::string& drawopt = "arr");
  /** Make a 1D plot of the potential or field along a line.
   * \param x0,y0,z0 starting point
   * \param x1,y1,z1 end point
   * \param option quantity to be plotted (see PlotContour)
   * \param normalised flag whether to use normalised x-axis coordinates
   **/
  void PlotProfile(const double x0, const double y0, const double z0,
                   const double x1, const double y1, const double z1,
                   const std::string& option = "v",
                   const bool normalised = true);

  /** Make a contour plot of the weighting potential or field.
   * \param label identifier of the electrode
   * \param option quantity to be plotted (see PlotContour)
   **/
  void PlotContourWeightingField(const std::string& label,
                                 const std::string& option);
  /** Make a 2D plot of the weighting potential or field.
   * \param label identifier of the electrode
   * \param option quantity to be plotted (see PlotContour)
   * \param drawopt option string passed to TF2::Draw
   *\param t time slice of dynamic weighting potential [ns].
   **/
  void PlotWeightingField(const std::string& label, const std::string& option,
                          const std::string& drawopt, const double t = 0.);

  /** Make a 1D plot of the weighting potential or field along a line.
   * \param label identifier of the electrode
   * \param x0,y0,z0 starting point
   * \param x1,y1,z1 end point
   * \param option quantity to be plotted (see PlotContour)
   * \param normalised flag whether to use normalised x-axis coordinates
   **/
  void PlotProfileWeightingField(const std::string& label, const double x0,
                                 const double y0, const double z0,
                                 const double x1, const double y1,
                                 const double z1,
                                 const std::string& option = "v",
                                 const bool normalised = true);
  /** Make a plot of the drift velocity, Townsend or attachment coefficient
    * as a function of position, in the current viewing plane. The value at a
    * point is obtained from the sensor (a component transport map where
    * available, otherwise a medium lookup at the local field), so the map
    * matches what the transport classes compute.
    * \param carrier "e" (electrons, default), "h" (holes) or "i" (ions;
    *        velocity only).
    * \param drawopt option string passed to TF2::Draw (e.g. "colz", "cont1z").
    * Requires a medium (for the field-lookup path) or a component transport
    * map. If the view was set up from a bare component, an internal sensor
    * wrapping it is used.
    **/
  void PlotDriftVelocity(const std::string& carrier = "e",
                         const std::string& drawopt = "colz");
  /// Plot the Townsend coefficient (see PlotDriftVelocity).
  void PlotTownsend(const std::string& carrier = "e",
                    const std::string& drawopt = "colz");
  /// Plot the attachment coefficient (see PlotDriftVelocity).
  void PlotAttachment(const std::string& carrier = "e",
                      const std::string& drawopt = "colz");

  /** Make a 1D plot of a transport parameter along a line. See
    * PlotDriftVelocity for the carrier codes and PlotProfile for the
    * geometry and normalisation arguments.
    **/
  void PlotProfileDriftVelocity(const double x0, const double y0,
                                const double z0, const double x1,
                                const double y1, const double z1,
                                const std::string& carrier = "e",
                                const bool normalised = true);
  /// Plot the Townsend coefficient along a line (see PlotProfileDriftVelocity).
  void PlotProfileTownsend(const double x0, const double y0, const double z0,
                           const double x1, const double y1, const double z1,
                           const std::string& carrier = "e",
                           const bool normalised = true);
  /// Plot the attachment coefficient along a line (see
  /// PlotProfileDriftVelocity).
  void PlotProfileAttachment(const double x0, const double y0, const double z0,
                             const double x1, const double y1, const double z1,
                             const std::string& carrier = "e",
                             const bool normalised = true);

  /// Determine the range of the potential/field automatically (true)
  /// or set it explicitly (false).
  /// If \a samplePotential is false (the default), the range of the electric
  /// potential is taken from the component/sensor voltage range, which is the
  /// natural bound (by the maximum principle) and avoids the clamping artefacts
  /// that random sampling of a field with (near-)singularities can produce.
  /// Set it to true to determine the potential range by sampling instead.
  void EnableAutoRange(const bool on = true,
                       const bool samplePotential = false) {
    m_useAutoRange = on;
    m_samplePotential = samplePotential;
  }

  /** Make use (or not) of the status flag returned by the sensor/component.
   * \param on Take status flag into account (true) or ignore it (false).
   * \param v0 Value to be used for regions with status != 0.
   */
  void AcknowledgeStatus(const bool on, const double v0 = 0.) {
    m_useStatus = on;
    m_vBkg = v0;
  }

  /// Draw electric field lines from a set of starting points.
  void PlotFieldLines(const std::vector<double>& x0,
                      const std::vector<double>& y0,
                      const std::vector<double>& z0, const bool electron = true,
                      const bool axis = true, const short col = kOrange - 3);
  /// Generates point along a line, spaced by equal flux intervals.
  bool EqualFluxIntervals(const double x0, const double y0, const double z0,
                          const double x1, const double y1, const double z1,
                          std::vector<double>& xf, std::vector<double>& yf,
                          std::vector<double>& zf,
                          const std::size_t nPoints = 20) const;
  /// Generate points along a line, spaced by a given flux interval.
  bool FixedFluxIntervals(const double x0, const double y0, const double z0,
                          const double x1, const double y1, const double z1,
                          std::vector<double>& xf, std::vector<double>& yf,
                          std::vector<double>& zf,
                          const double interval = 10.) const;

 private:
  enum class Parameter {
    Potential = 0,
    Emag,
    Ex,
    Ey,
    Ez,
    Bmag,
    Bx,
    By,
    Bz,
    ElectronDriftVelocity,
    HoleDriftVelocity,
    IonDriftVelocity,
    ElectronTownsend,
    HoleTownsend,
    ElectronAttachment,
    HoleAttachment,
    Unknown
  };
  /// Is this a transport parameter (resolved via the sensor)?
  static bool IsTransport(const Parameter par) {
    return par >= Parameter::ElectronDriftVelocity &&
           par <= Parameter::HoleAttachment;
  }

  bool m_useAutoRange{true};
  bool m_samplePotential{false};
  bool m_useStatus{false};
  double m_vBkg{0.};

  // Sensor
  Sensor* m_sensor{nullptr};
  Component* m_component{nullptr};
  // Internal sensor wrapping m_component, built on demand for transport plots.
  std::unique_ptr<Sensor> m_localSensor;

  // Function range
  double m_vmin{0.};
  double m_vmax{100.};
  double m_emin{0.};
  double m_emax{10000.};
  double m_wmin{0.};
  double m_wmax{100.};
  double m_bmin{0.};
  double m_bmax{10.};

  // Number of contours
  std::size_t m_nContours{64};
  // Number of points used to draw the functions
  std::size_t m_nSamples1d{1000};
  std::size_t m_nSamples2dX{200};
  std::size_t m_nSamples2dY{200};

  bool SetPlotLimits();
  void Draw2d(const std::string& option, const bool contour, const bool wfield,
              const std::string& electrode, const std::string& drawopt,
              const double t = 0.);
  void DrawProfile(const double x0, const double y0, const double z0,
                   const double x1, const double y1, const double z1,
                   const std::string& option, const bool wfield,
                   const std::string& electrode, const bool normalised);
  Parameter GetPar(const std::string& option, std::string& title,
                   bool& bfield) const;
  double Efield(const double x, const double y, const double z,
                const Parameter par) const;
  double Wfield(const double x, const double y, const double z,
                const Parameter par, const std::string& electrode,
                const double t = 0.) const;
  double Bfield(const double x, const double y, const double z,
                const Parameter par) const;
  double Transport(const double x, const double y, const double z,
                   const Parameter par);
  // Return the sensor to use for transport lookups (the one that was set, or
  // an internal sensor wrapping the component), building it if necessary.
  Sensor* GetTransportSensor();
};
}  // namespace Garfield
#endif
