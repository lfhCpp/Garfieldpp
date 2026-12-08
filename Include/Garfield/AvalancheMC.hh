#ifndef G_AVALANCHE_MC_H
#define G_AVALANCHE_MC_H

#include <array>
#include <atomic>
#include <cstddef>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "Garfield/AvalancheMicroscopicTypes.hh"
#include "Garfield/ParticleTypes.hh"
#include "Garfield/SuperParticle.hh"

namespace Garfield {

class Sensor;
class ViewDrift;
class Medium;
/// Calculate drift lines and avalanches based on macroscopic transport
/// coefficients, using Monte Carlo integration.
class AvalancheMC {
 public:
  /// Default constructor
  AvalancheMC() = default;
  /// Constructor
  explicit AvalancheMC(Sensor* sensor);
  explicit AvalancheMC(std::nullptr_t) = delete;
  /// Destructor
  ~AvalancheMC() = default;

  /// Set the sensor.
  void SetSensor(Sensor* s);

  /** \name Transport
   * The transport functions return `true` if every particle reached a
   * physical end point (left the drift area or the medium, attached,
   * recombined, hit a wire or a plane, fell below the transport cut, ran
   * out of the time window), and `false` if at least one could not be
   * transported: the calculation was abandoned, the step limit was
   * reached, or the starting point was not in a valid drift region.
   * A truncation the user asked for - an avalanche size limit or a
   * time window - is not a failure.
   *
   * Which particles these were is in the results: `TransportFailed`
   * (GarfieldConstants.hh) classifies the status of an end point, and a
   * drift line consisting of a single point was never transported at all.
   */
  ///@{
  /// Simulate the drift line of an electron from a given starting point.
  bool DriftElectron(const double x, const double y, const double z,
                     const double t, const std::size_t w = 1);
  /// Simulate the drift line of a hole from a given starting point.
  bool DriftHole(const double x, const double y, const double z, const double t,
                 const std::size_t w = 1);
  /// Simulate the drift line of an ion from a given starting point.
  bool DriftIon(const double x, const double y, const double z, const double t,
                const std::size_t w = 1);
  /// Simulate the drift line of a negative ion from a given starting point.
  bool DriftNegativeIon(const double x, const double y, const double z,
                        const double t, const std::size_t w = 1);
  /** Simulate an avalanche initiated by an electron at a given starting point.
   * \param x,y,z,t coordinates and time of the initial electron
   * \param hole simulate the hole component of the avalanche or not
   * \param w multiplicity of the initial electron
   */
  bool AvalancheElectron(const double x, const double y, const double z,
                         const double t, const bool hole = false,
                         const std::size_t w = 1);
  /// Simulate an avalanche initiated by a hole at a given starting point.
  bool AvalancheHole(const double x, const double y, const double z,
                     const double t, const bool electron = false,
                     const std::size_t w = 1);
  /// Simulate an avalanche initiated by an electron-hole pair.
  bool AvalancheElectronHole(const double x, const double y, const double z,
                             const double t, const std::size_t w = 1);
  ///@}

  /// Add an electron to the list of particles to be transported.
  void AddElectron(const double x, const double y, const double z,
                   const double t, const std::size_t w = 1);
  /// Add a hole to the list of particles to be transported.
  void AddHole(const double x, const double y, const double z, const double t,
               const std::size_t w = 1);
  /// Add an ion to the list of particles to be transported.
  void AddIon(const double x, const double y, const double z, const double t,
              const std::size_t w = 1);
  /// Add a vector of ions to the list of particles to be transported.
  void AddIon(const std::vector<Ion> ions);
  /// Add an negative ion to the list of particles to be transported.
  void AddNegativeIon(const double x, const double y, const double z,
                      const double t, const std::size_t w = 1);
  /// Resume the simulation from the current set of charge carriers, that
  /// is from the end points that are still alive or were held back by the
  /// time window. If there are none, the results of the previous call are
  /// left alone and a message says so.
  bool ResumeAvalanche(const bool electron = true, const bool hole = true);

  /// Clear the lists of charge carriers and reset the carrier counters.
  void ClearParticles();

  struct Point {
    double x{0.};
    double y{0.};
    double z{0.};
    double t{0.};
    double alpha = 0.;
    double eta = 0.;
  };

  struct EndPoint {
    int status{0};            ///< Status flag.
    std::vector<Point> path;  ///< Drift line.
    std::size_t weight{0};    ///< Multiplicity.
  };

  struct Seed {
    Point pt;          ///< Starting point.
    Particle type;     ///< Particle type.
    std::size_t w{1};  ///< Multiplicity.
  };

  const std::vector<EndPoint>& GetElectrons() const { return m_electrons; }
  const std::vector<EndPoint>& GetHoles() const { return m_holes; }
  const std::vector<EndPoint>& GetIons() const { return m_ions; }
  const std::vector<EndPoint>& GetNegativeIons() const {
    return m_negativeIons;
  }

  /** Return the number of electron trajectories in the last
   * simulated avalanche (including captured electrons). */
  std::size_t GetNumberOfElectronEndpoints() const {
    return m_electrons.size();
  }
  /// Return the number of ion trajectories.
  std::size_t GetNumberOfIonEndpoints() const { return m_ions.size(); }

  /// Set the rule for combining position and velocity when merging
  /// particles into super-particles (default: ConserveEnergy).
  void SetMergeScheme(const MergeScheme scheme) { m_mergeScheme = scheme; }
  /** Coalesce nearby charge carriers into super-particles (and split
   * up overly heavy ones).
   * \param desiredNeighbours target number of carriers within the search radius
   * \param radius density-control radius [cm]: the target weight of a
   *        particle is the number of carriers within this radius
   *        divided by desiredNeighbours. If negative (default),
   *        a radius targeting roughly a tenfold reduction of the
   *        particle count is derived from the swarm, capped by the
   *        sensor's local step-size hint.
   */
  void MergeParticles(int desiredNeighbours = 100, const double radius = -1.);
  /** Return the coordinates and time of start and end point of a given
   * electron drift line.
   * \param i index of the drift line
   * \param x0,y0,z0,t0 coordinates and time of the starting point
   * \param x1,y1,z1,t1 coordinates and time of the end point
   * \param status status code (see GarfieldConstants.hh)
   */
  void GetElectronEndpoint(const std::size_t i, double& x0, double& y0,
                           double& z0, double& t0, double& x1, double& y1,
                           double& z1, double& t1, int& status) const;
  void GetIonEndpoint(const std::size_t i, double& x0, double& y0, double& z0,
                      double& t0, double& x1, double& y1, double& z1,
                      double& t1, int& status) const;
  void GetNegativeIonEndpoint(const std::size_t i, double& x0, double& y0,
                              double& z0, double& t0, double& x1, double& y1,
                              double& z1, double& t1, int& status) const;

  /// Switch on drift line plotting.
  void EnablePlotting(ViewDrift* view);
  /// Switch off drift line plotting.
  void DisablePlotting() { m_viewer = nullptr; }

  /// Switch on storage of drift lines (default: off).
  void EnableDriftLines(const bool on = true) { m_storeDriftLines = on; }

  /// Switch calculation of induced currents on or off (default: enabled).
  void EnableSignalCalculation(const bool on = true) { m_doSignal = on; }
  /// Use the weighting potential (as opposed to the weighting field)
  /// for calculating the induced signal.
  void UseWeightingPotential(const bool on = true) {
    m_useWeightingPotential = on;
  }

  /// Switch on calculation of induced charge (default: disabled).
  void EnableInducedChargeCalculation(const bool on = true) {
    m_doInducedCharge = on;
  }

  /** Set the target accuracy of a step (default: 0.01).
   *
   * Steps are made with a second-order predictor-corrector (Heun)
   * method: the straight-line end point serves as predictor and the
   * step is advanced along the mean of the drift velocities at its two
   * ends. The distance between predictor and corrector estimates the
   * local error; if it exceeds the tolerance the step is retried with a
   * smaller time step.
   *
   * \param eps tolerated local error as a fraction of the step length.
   *            With diffusion switched on, the tolerance is not taken
   *            below a tenth of the diffusion kick over the step;
   *            refining the trajectory far below the random
   *            displacement added on top of it would only cost time. */
  void SetStepAccuracy(const double eps = 0.01);

  /// Switch diffusion on/off (default: enabled).
  void EnableDiffusion(const bool on = true) { m_useDiffusion = on; }
  /** Sample within-step exits through the boundaries of the sensor
   * area from the Brownian bridge between the step endpoints
   * (default: disabled). Without this option, a diffusing carrier is
   * only absorbed at a boundary if a step endpoint falls outside;
   * excursions across the boundary within a step are missed, which
   * makes first-passage observables (e.g. the gain of a surface
   * multiplication layer) depend on the step size. Only the
   * axis-aligned faces of the area are tested; medium boundaries,
   * wires and planes are not. Has no effect if diffusion is off. */
  void EnableBrownianBridge(const bool on = true) { m_useBridge = on; }
  /// Switch attachment on/off (default: enabled).
  void EnableAttachment(const bool on = true) { m_useAttachment = on; }
  /// Switch recombination on/off (default: disabled).
  void EnableRecombination(const bool on = true, double alpha = 0.) {
    m_useRecombination = on;
    m_alphaRecombination = alpha;
  }
  /// Switch multiplication on/off (default: enabled).
  void EnableMultiplication(const bool on = true) { m_useMultiplication = on; }

  /// Retrieve the Townsend coefficient from a component-provided map where the
  /// component advertises one (default: enabled). Otherwise the value is taken
  /// from the medium.
  void EnableTownsendMap(const bool on = true) { m_useTownsendMap = on; }
  /// Retrieve the attachment coefficient from a component-provided map where
  /// available (default: enabled); otherwise from the medium.
  void EnableAttachmentMap(const bool on = true) { m_useAttachmentMap = on; }
  /// Retrieve the (low-field) mobility from a component-provided map where
  /// available (default: enabled); otherwise from the medium.
  void EnableMobilityMap(const bool on = true) { m_useMobilityMap = on; }
  /// Retrieve the drift velocity from a component-provided map where available
  /// (default: enabled); otherwise from the medium.
  void EnableVelocityMap(const bool on = true) { m_useVelocityMap = on; }
  /// Retrieve the densities from the component.
  void EnableDensityMap(const bool on = true) { m_useDensityMap = on; }

  /** Set the max. multiplication (or attachment) probability per
   * substep used when sampling gain and loss along a drift step.
   * Steps are subdivided such that the product of Townsend
   * (or attachment) coefficient and substep length stays below this
   * value (default: 0.01). Smaller values improve the resolution of
   * the sampled creation positions at the expense of speed. */
  void SetGainStepMax(const double eps);

  /** Set the maximum number of steps of a single drift line
   * (default: 1000000). A line exceeding it is abandoned (status
   * code StatusCalculationAbandoned, with a warning). Drift lines
   * that fail to terminate (e.g. a carrier bouncing across a
   * zero-thickness electrode without interface-crossing checks)
   * otherwise loop and grow without bound. */
  void SetMaxDriftSteps(const std::size_t n);

  /** Set a maximum avalanche size (ignore further multiplication
      once this size has been reached). */
  void EnableAvalancheSizeLimit(const std::size_t size) { m_sizeCut = size; }
  /// Do not limit the maximum avalanche size.
  void DisableAvalancheSizeLimit() { m_sizeCut = 0; }
  /// Return the currently set avalanche size limit.
  int GetAvalancheSizeLimit() const { return m_sizeCut; }

  /// Use fixed-time steps (default 20 ps).
  void SetTimeSteps(const double d = 0.02);
  /** Use fixed distance steps. A negative argument (the default model)
    * makes the step automatic: the smaller of the components' hint
    * (the element size of a field map, the solids of a geometry, ...)
    * and the distance over which the field does a few eV of work on
    * the carrier (a hundred times m v^2 for electrons and holes, a
    * hundred times kT for ions); where neither is defined, a hundredth
    * of the smallest dimension of the drift area, and 10 um as the
    * last resort. */
  void SetDistanceSteps(const double d = -1.);
  /// Retrieve the step distance from a user-supplied function.
  void SetStepDistanceFunction(std::function<double(double, double, double)> f);

  /// Define a time interval (only carriers inside the interval are drifted).
  void SetTimeWindow(const double t0, const double t1);
  /// Do not limit the time interval within which carriers are drifted.
  void UnsetTimeWindow() { m_hasTimeWindow = false; }

  /// Set multiplication factor for the signal induced by electrons.
  void SetElectronSignalScalingFactor(const double scale) { m_scaleE = scale; }
  /// Set multiplication factor for the signal induced by holes.
  void SetHoleSignalScalingFactor(const double scale) { m_scaleH = scale; }
  /// Set multiplication factor for the signal induced by ions.
  void SetIonSignalScalingFactor(const double scale) { m_scaleI = scale; }

  /// Return the number of electrons and ions/holes in the avalanche.
  void GetAvalancheSize(std::size_t& ne, std::size_t& ni) const;
  /// Return the number of electrons and ions/holes in the avalanche.
  std::pair<std::size_t, std::size_t> GetAvalancheSize() const;
  /// Enable multithreading for the avalanche calculation.
  /// @param nThreads Number of threads to use (default: 0, which means automatic).
  void EnableMultithreading(const unsigned nThreads = 0);
  /// Switch debugging messages on/off (default: off).
  void EnableDebugging(const bool on = true) { m_debug = on; }

  /// Print the current configuration.
  void Print() const;

  void DisableHoleAmplification() { m_useMultiplicationHole = false; }

 private:
  std::string m_className{"AvalancheMC"};

  Sensor* m_sensor{nullptr};

  enum class StepModel {
    FixedTime,
    FixedDistance,
    Automatic,
    UserDistance
  };
  /// Step size model.
  StepModel m_stepModel{StepModel::Automatic};

  /// Fixed time step
  double m_tMc{0.02};
  /// Fixed distance step
  double m_dMc{0.001};
  /// User function returning the step size
  std::function<double(double, double, double)> m_fStep;

  /// Flag whether a time window should be used.
  bool m_hasTimeWindow{false};
  /// Lower limit of the time window.
  double m_tMin{0.};
  /// Upper limit of the time window.
  double m_tMax{0.};

  /// Max. avalanche size.
  std::size_t m_sizeCut{0};

  /// Max. number of steps of a single drift line.
  std::size_t m_maxDriftSteps{1000000};

  /// Max. gain/loss probability per multiplication substep.
  double m_gainStepMax{0.01};

  /// Numbers of charge carriers in the avalanche. Atomic: the workers update
  /// the electron count live for the avalanche size limit; the main thread
  /// adds the others when a generation is merged.
  std::atomic<std::size_t> m_nElectrons{0};
  std::atomic<std::size_t> m_nHoles{0};
  std::atomic<std::size_t> m_nIons{0};
  std::atomic<std::size_t> m_nNegativeIons{0};

  // Saving the adaptive stepsizes

  /// Start/end points of all electrons in the avalanche
  /// (including captured ones).
  std::vector<EndPoint> m_electrons;
  /// Start/end points of all holes in the avalanche
  /// (including captured ones).
  std::vector<EndPoint> m_holes;
  /// Start/end points of all positive ions in the avalanche.
  std::vector<EndPoint> m_ions;
  /// Start/end points of all negative ions in the avalanche.
  std::vector<EndPoint> m_negativeIons;

  ViewDrift* m_viewer{nullptr};

  bool m_storeDriftLines{false};
  bool m_doSignal{true};
  bool m_useWeightingPotential{true};
  bool m_doInducedCharge{false};
  double m_epsStep{0.01};
  bool m_useDiffusion{true};
  /// Sample within-step exits through the area boundaries.
  bool m_useBridge{false};
  bool m_useAttachment{true};
  bool m_useRecombination{true};
  bool m_useMultiplication{true};
  bool m_useMultiplicationHole{true};
  /// Scaling factor for electron signals.
  double m_scaleE{1.};
  /// Scaling factor for hole signals.
  double m_scaleH{1.};
  /// Scaling factor for ion signals.
  double m_scaleI{1.};

  /// Take Townsend coefficients from a component-provided map if available.
  bool m_useTownsendMap{true};
  /// Take attachment coefficients from a component-provided map if available.
  bool m_useAttachmentMap{true};
  /// Take mobility coefficients from a component-provided map if available.
  bool m_useMobilityMap{true};
  /// Take the drift velocities from a component-provided map if available.
  bool m_useVelocityMap{true};
  /// Take the densities from the component.
  bool m_useDensityMap{false};
  /// Recombination coefficient in cm3/ns.
  double m_alphaRecombination{0.};

  /// Number of threads to use for the avalanche simulation.
  unsigned m_nThreads = 1;

  bool m_debug{false};

  /// Compute a single drift line.
  int DriftLine(Seed& seed, std::vector<Point>& path,
                std::vector<Seed>& secondaries, const bool aval,
                const bool signal) const;
  /// Compute an avalanche.
  bool TransportParticles(std::vector<Seed>& stack, const bool withElectrons,
                          const bool withHoles, const bool aval);
  /// Compute an avalanche using a single thread.
  bool TransportParticlesST(std::vector<Seed>& stack, const bool withElectrons,
                          const bool withHoles, const bool aval);
  /// Compute an avalanche using multiple threads.                        
  bool TransportParticlesMT(std::vector<Seed>& stack, const bool withElectrons,
                          const bool withHoles, const bool aval);

  /// Compute electric and magnetic field at a given position.
  int GetField(const std::array<double, 3>& x, std::array<double, 3>& e,
               std::array<double, 3>& b, Medium*& medium) const;
  /// Retrieve the low-field mobility.
  double GetMobility(const Particle particle, Medium* medium,
                     const std::array<double, 3>& x) const;
  /// Compute the drift velocity.
  bool GetVelocity(const Particle particle, Medium* medium,
                   const std::array<double, 3>& x,
                   const std::array<double, 3>& e,
                   const std::array<double, 3>& b,
                   std::array<double, 3>& v) const;
  /// Compute the diffusion coefficients.
  bool GetDiffusion(const Particle particle, Medium* medium,
                    const std::array<double, 3>& e,
                    const std::array<double, 3>& b, double& dl,
                    double& dt) const;
  /// Compute the attachment coefficient.
  double GetAttachment(const Particle particle, Medium* medium,
                       const std::array<double, 3>& x,
                       const std::array<double, 3>& e,
                       const std::array<double, 3>& b) const;
  /// Compute the ion density.
  double GetIonDensity(const std::array<double, 3>& x) const;
  /// Compute the negative ion density.
  double GetNegativeIonDensity(const std::array<double, 3>& x) const;
  /// Compute the Townsend coefficient.
  double GetTownsend(const Particle particle, Medium* medium,
                     const std::array<double, 3>& x,
                     const std::array<double, 3>& e,
                     const std::array<double, 3>& b) const;
  /// Step length of the automatic model at a point.
  double AutomaticStep(const Particle ptype, const std::array<double, 3>& x,
                       const double vmag, const double emag,
                       const double temperature) const;
  /// Add a diffusion step.
  void AddDiffusion(const double step, const double dl, const double dt,
                    std::array<double, 3>& x,
                    const std::array<double, 3>& v) const;
  /// Check whether the step from (x0, t0) to (x1, t1) has crossed
  /// an interface into a non-active region (using the interface
  /// panels provided by the component). If so, (x1, t1) are moved to
  /// the boundary, status is set and true is returned.
  /// State of one step of a drift line.
  struct DriftStep {
    /// Start point, end point, velocity, fields and medium at the start.
    std::array<double, 3> x0{{0., 0., 0.}};
    std::array<double, 3> x1{{0., 0., 0.}};
    std::array<double, 3> v0{{0., 0., 0.}};
    std::array<double, 3> e0{{0., 0., 0.}};
    std::array<double, 3> b0{{0., 0., 0.}};
    Medium* medium = nullptr;
    /// Mean ("chord") velocity over the step. The drift line is
    /// advanced along it and the gain/loss integrals are taken along
    /// it, so that both describe the same path.
    std::array<double, 3> vChord{{0., 0., 0.}};
    double t0 = 0., t1 = 0., dt = 0.;
    double vmag = 0., emag = 0.;
    /// Diffusion coefficients at the start of the step.
    double difl = 0., dift = 0.;
    /// If the step crosses a discontinuity of the field: the duration
    /// of the part before it and the velocities on either side, so
    /// that the gain/loss integrals are taken along each side
    /// separately, with no quadrature node on the wrong side of the
    /// jump.
    bool split = false;
    double dtNear = 0.;
    std::array<double, 3> vNear{{0., 0., 0.}};
    std::array<double, 3> vFar{{0., 0., 0.}};
    /// Credit the step with the integral along its projected net
    /// displacement (chord end outside the medium, see ApplyDiffusion).
    bool creditDisplacement = false;
    /// Alpha and eta integrated along the step, and along the
    /// diffusion kick at its end, signed by the projection of the kick
    /// on the drift direction.
    double aint = 0., eint = 0., kickA = 0., kickE = 0.;
    /// Diffusion sampled over the step (for the Brownian-bridge tests):
    /// variance scale, coefficients and longitudinal axis.
    double sBridge = 0., diflBridge = 0., diftBridge = 0.;
    std::array<double, 3> vBridge{{0., 0., 0.}};
  };
  /// Time step of a drift step according to the step model.
  int ChooseTimeStep(const Particle ptype, Medium* medium, DriftStep& s) const;
  /// Step without drift (no field or no drift velocity): diffusion only,
  /// with attachment and recombination sampled in drift mode. Returns
  /// the status (non-zero if the line ended).
  int DiffuseOnly(const Particle ptype, const bool aval, Medium* medium,
                  const std::array<double, 3>& e0,
                  const std::array<double, 3>& b0, DriftStep& s,
                  std::vector<Point>& path) const;
  /// Heun predictor-corrector step with the discontinuity chord and the
  /// boundary halvings. Returns the status.
  int PredictCorrect(const Particle ptype, DriftStep& s) const;
  /// Diffusion kick at the end of a step, and the gain/loss integrals
  /// along the kick.
  void ApplyDiffusion(const Particle ptype, const bool aval,
                      DriftStep& s) const;
  /// Attachment and recombination of a group of carriers over a step,
  /// sampled per carrier. Returns true if the line ended.
  bool SampleLosses(const Particle ptype, const bool aval, Seed& seed,
                    DriftStep& s, std::vector<Point>& path,
                    std::vector<Seed>& stack, std::size_t& wEnd,
                    double& carryA, double& carryE, int& status) const;
  /// Termination of a step at a boundary, wire, plane, interface or
  /// through the Brownian bridge. Returns true if the line ended.
  bool TerminateStep(const Particle ptype, const bool aval,
                     const bool checkCrossings, DriftStep& s,
                     std::vector<Point>& path, double& carryA,
                     double& carryE, int& status) const;
  /// Gain/loss integrals along the drift chord over a time dtStep,
  /// split at a field jump.
  void IntegrateStep(const Particle ptype, const DriftStep& s,
                     const double dtStep, double& aint, double& eint) const;
  /// Credit a step that ends early (boundary, attachment) with the
  /// integrals along its net drift displacement, apply the carry, and
  /// store the integrals at the start point of the step.
  void CreditStep(const Particle ptype, const bool aval, DriftStep& s,
                  const double dtStep, double& carryA, double& carryE,
                  std::vector<Point>& path) const;
  /// Drift time equivalent to the displacement from the start of the
  /// step to a point, projected on the drift direction.
  double ProjectedDriftTime(const DriftStep& s,
                            const std::array<double, 3>& xe) const;
  bool CheckStepCrossing(const std::array<double, 3>& x0, const double t0,
                         std::array<double, 3>& x1, double& t1,
                         int& status) const;
  /// Sample a within-step exit through one of the (axis-aligned)
  /// area boundaries from the Brownian bridge between the step
  /// endpoints (both inside). Returns true if the carrier exited;
  /// fExit is the fraction of the step at which the exit occurred
  /// and xExit the exit point on the boundary.
  /// Time and position of the crossing of an area face by a step whose
  /// end point is outside, sampled from the Brownian bridge between
  /// the two end points (diffusion on). Leaves the step untouched if it
  /// did not leave through a face of the area.
  void SampleBridgeCrossing(const std::array<double, 3>& x0,
                            std::array<double, 3>& x1, const double t0,
                            double& t1, const std::array<double, 3>& v,
                            const double difl, const double dift,
                            const double s) const;
  bool SampleBridgeExit(const std::array<double, 3>& x0,
                        const std::array<double, 3>& x1,
                        const std::array<double, 3>& v, const double difl,
                        const double dift, const double s, double& fExit,
                        std::array<double, 3>& xExit,
                        int& axis, double& dFace) const;
  /// Terminate a drift line close to the boundary.
  void Terminate(const std::array<double, 3>& x0, const double t0,
                 std::array<double, 3>& x, double& t) const;
  /// Compute multiplication and losses along the current drift line.
  bool ComputeGainLoss(const Particle ptype, size_t& w,
                       std::vector<Point>& path, int& status,
                       std::vector<Seed>& secondaries,
                       const bool semiconductor = false) const;
  /// Compute the alpha and eta values for a single step.
  /** Locate a discontinuity of the electric field on the segment
    * between two points, by bisection between the fields at its ends.
    * Returns the fraction of the segment on the side of the first point,
    * or a negative value if the field varies smoothly along it. */
  double LocateDiscontinuity(const std::array<double, 3>& xa,
                             const std::array<double, 3>& ea,
                             const std::array<double, 3>& xb,
                             const std::array<double, 3>& eb) const;
  void ComputeAlphaEtaStep(const Particle ptype,
                           const std::array<double, 3>& x0,
                           const std::array<double, 3>& v0, const double dt,
                           double& aint, double& eint) const;
  /// Calculate superpaticles
  MergeScheme m_mergeScheme = MergeScheme::ConserveEnergy;
  /// Compute the induced signal for the current drift line.
  void ComputeSignal(const double q, const std::vector<Point>& path) const;
  /// Compute the induced charge for the current drift line.
  void ComputeInducedCharge(const double q,
                            const std::vector<Point>& path) const;
  void PrintError(const std::string& fcn, const std::string& par,
                  const Particle particle,
                  const std::array<double, 3>& x) const;
};
}  // namespace Garfield

#endif
