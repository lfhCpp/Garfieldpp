#ifndef G_AVALANCHE_MICROSCOPIC_H
#define G_AVALANCHE_MICROSCOPIC_H

#include <array>
#include <cstddef>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "Garfield/AvalancheMicroscopicTypes.hh"
#include "Garfield/Medium.hh"
#include "Garfield/MultiProcessInterface.hh"
#include "Garfield/SuperParticle.hh"

class TH1;

namespace Garfield {

class AvalancheMicroscopicGPU;
class ViewDrift;
class Sensor;

/// Calculate electron drift lines and avalanches using microscopic tracking.

class AvalancheMicroscopic {
 public:
  /// Default constructor
  AvalancheMicroscopic();
  /// Constructor
  explicit AvalancheMicroscopic(Sensor* sensor);
  explicit AvalancheMicroscopic(std::nullptr_t) = delete;
  /// Destructor
  ~AvalancheMicroscopic() = default;

  /// Set the sensor.
  void SetSensor(Sensor* sensor);

  /// Switch on drift line plotting.
  void EnablePlotting(ViewDrift* view, const std::size_t nColl = 100);
  /// Switch off drift line plotting.
  void DisablePlotting() { m_viewer = nullptr; }
  /// Draw a marker at every excitation or not.
  void EnableExcitationMarkers(const bool on = true);
  /// Draw a marker at every ionising collision or not.
  void EnableIonisationMarkers(const bool on = true);
  /// Draw a marker at every attachment or not.
  void EnableAttachmentMarkers(const bool on = true);
  /// Draw a marker at every collision or not.
  void EnableCollisionMarkers(const bool on = true) {
    EnableExcitationMarkers(on);
    EnableIonisationMarkers(on);
    EnableAttachmentMarkers(on);
  }

  /** Take interface panels provided by the component(s) into
   * account when transporting electrons (default: enabled). With the
   * short collision-scale steps, crossings of finite-thickness
   * non-active regions missed by the step end points are rare (at
   * atmospheric pressure), but electrodes of zero thickness can only
   * be detected this way. Disabling the check saves the per-step
   * query if these effects are not relevant. */
  void EnableInterfaceCrossings(const bool on = true) {
    m_useInterfaceCrossings = on;
  }

  /// Switch calculation of induced currents on or off (default: enabled).
  void EnableSignalCalculation(const bool on = true) { m_doSignal = on; }
  /// Use the weighting potential (as opposed to the weighting field)
  /// for calculating the induced current.
  void UseWeightingPotential(const bool on = true) {
    m_useWeightingPotential = on;
  }
  /// Integrate the weighting field over a drift line step when
  /// calculating the induced current (default: off).
  void EnableWeightingFieldIntegration(const bool on = true) {
    m_integrateWeightingField = on;
  }

  /// Switch on calculation of the total induced charge (default: off).
  void UseInducedCharge(const bool on = true) { m_doInducedCharge = on; }

  /// Compute and store the path length of each trajectory (default: off).
  void EnablePathLengthComputation(const bool on = true) {
    m_computePathLength = on;
  }
  /// Fill a histogram with the electron energy distribution.
  void EnableElectronEnergyHistogramming(TH1* histo);
  /// Stop histogramming the electron energy distribution.
  void DisableElectronEnergyHistogramming() { m_histElectronEnergy = nullptr; }
  /// Fill a histogram with the hole energy distribution.
  void EnableHoleEnergyHistogramming(TH1* histo);
  /// Stop histogramming the hole energy distribution.
  void DisableHoleEnergyHistogramming() { m_histHoleEnergy = nullptr; }

  /** Fill histograms of the distance between successive collisions.
   * \param histo
   pointer to the histogram to be filled
   * \param opt
   direction ('x', 'y', 'z', 'r')
   */
  void SetDistanceHistogram(TH1* histo, const char opt = 'r');
  /// Fill distance distribution histograms for a given collision type.
  void EnableDistanceHistogramming(const int type);
  /// Stop filling distance distribution histograms for a given collision type.
  void DisableDistanceHistogramming(const int type);
  /// Stop filling distance distribution histograms.
  void DisableDistanceHistogramming();
  /// Fill histograms of the energy of electrons emitted in ionising collisions.
  void EnableSecondaryEnergyHistogramming(TH1* histo);
  /// Stop histogramming the secondary electron energy distribution.
  void DisableSecondaryEnergyHistogramming() { m_histSecondary = nullptr; }

  /// Switch on storage of drift lines (default: off).
  void EnableDriftLines(const bool on = true) { m_storeDriftLines = on; }

  /** Switch on photon transport.
   * \remark This feature has not been tested thoroughly. */
  void EnablePhotonTransport(const bool on = true) { m_usePhotons = on; }

  /// Switch on stepping according to band structure E(k), for semiconductors.
  void EnableBandStructure(const bool on = true) { m_useBandStructure = on; }

  /** Stop at null collisions too, instead of only at real ones
    * (default: off), so that the trajectory is sampled more finely.
    * \param on switch stepping at null collisions on or off.
    * \param nSteps number of steps per null-collision mean free time.
    *        The fictitious collision rate is scaled up by this factor
    *        and the probability for a step to end in a real collision
    *        down by the same factor, so the collisions that are
    *        sampled do not change; only the step size does.
    */
  void EnableNullCollisionSteps(const bool on = true,
                                const int nSteps = 1) {
    m_useNullCollisionSteps = on;
    m_nullCollScale = (on && nSteps > 1) ? 1. / nSteps : 1.;
  }

  /// Switch on Runge-Kutta-Nystrom stepping (default: off).
  void EnableRKNSteps(const bool on = true) { m_rknSteps = on; }
  /// Set error tolerance and minimum step size on Runge-Kutta-Nystrom method
  /// (default: 1.e-10 and 1.e-5).
  void SetRKNTolerance(const double sTol = 1.e-10,
                       const double sMinStep = 1.e-5) {
    m_rknsteperrortol = sTol;
    m_rknMinh = sMinStep;
  }

  /** Set a (lower) energy threshold for electron transport.
   * This can be useful for simulating delta electrons. */
  void SetElectronTransportCut(const double cut) { m_deltaCut = cut; }
  /// Retrieve the value of the energy threshold.
  double GetElectronTransportCut() const { return m_deltaCut; }

  /// Set an energy threshold for photon transport.
  void SetPhotonTransportCut(const double cut) { m_gammaCut = cut; }
  /// Retrieve the energy threshold for transporting photons.
  double GetPhotonTransportCut() const { return m_gammaCut; }

  /** Set the max. number of photon interactions to be simulated per photon
    * emitted in the avalanche (default: 1000; 0 means no limit).
    * Resonance radiation can be absorbed and re-emitted a very large number
    * of times before it is quenched or escapes ("radiation trapping"),
    * in particular in a pure noble gas where nothing can absorb it.
    * Photons dropped because of this limit are added to the list of photons
    * with status code StatusCalculationAbandoned. */
  void SetPhotonTransportLimit(const std::size_t n) { m_photonLimit = n; }
  /// Retrieve the max. number of photon interactions per primary photon.
  std::size_t GetPhotonTransportLimit() const { return m_photonLimit; }

  /** Set a max. avalanche size (i. e. ignore ionising collisions
   once this size has been reached). */
  void EnableAvalancheSizeLimit(const std::size_t size) { m_sizeCut = size; }
  /// Do not apply a limit on the avalanche size.
  void DisableAvalancheSizeLimit() { m_sizeCut = 0; }
  /// Retrieve the currently set size limit.
  int GetAvalancheSizeLimit() const { return m_sizeCut; }

  /// Switch on/off using the magnetic field in the stepping algorithm.
  void EnableMagneticField(const bool on = true) {
    m_useBfieldAuto = false;
    m_useBfield = on;
  }

  /// Set number of collisions to be skipped for storing drift lines.
  void SetCollisionSteps(const std::size_t n) { m_nCollSkip = n; }

  /// Define a time interval (only carriers inside the interval are simulated).
  void SetTimeWindow(const double t0, const double t1);
  /// Do not restrict the time interval within which carriers are simulated.
  void UnsetTimeWindow() { m_hasTimeWindow = false; }

  /// Return the number of electrons and ions in the avalanche.
  void GetAvalancheSize(int& ne, int& ni) const {
    ne = m_nElectrons;
    ni = m_nIons;
  }
  /// Return the number of electrons and ions in the avalanche.
  std::pair<int, int> GetAvalancheSize() const {
    return std::make_pair(m_nElectrons, m_nIons);
  }
  void GetAvalancheSize(int& ne, int& nh, int& ni) const {
    ne = m_nElectrons;
    nh = m_nHoles;
    ni = m_nIons;
  }
  /// Return the number of electrons and ions in the avalanche.
  /// Simplified Penning transfers sampled by the latest CUDA transport.
  unsigned int GetNumberOfPenningTransfersGPU() const { return m_nPenningGPU; }
  void GetAvalancheSizeGPU(int& ne, int& ni) const {
    ne = m_nElectronsGPU;
    ni = m_nIonsGPU;
  }

  const std::vector<Electron>& GetElectrons() const { return m_electrons; }
  const std::vector<Electron>& GetHoles() const { return m_holes; }
  const std::vector<Ion>& GetIons() const { return m_ions; }
  const std::vector<Ion>& GetNegativeIons() const { return m_negativeIons; }
  /** Return the number of electron trajectories in the last
   * simulated avalanche (including captured electrons). */
  std::size_t GetNumberOfElectronEndpoints() const {
    return m_electrons.size();
  }
  std::size_t GetNumberOfElectronEndpointsGPU() const {
    return m_electrons_gpu.size();
  }
  /** Return the coordinates and time of start and end point of a given
   * electron drift line.
   * \param i index of the drift line
   * \param x0,y0,z0,t0 coordinates and time of the starting point
   * \param x1,y1,z1,t1 coordinates and time of the end point
   * \param e0,e1 initial and final energy
   * \param status status code (see GarfieldConstants.hh)
   */
  void GetElectronEndpoint(const std::size_t i, double& x0, double& y0,
                           double& z0, double& t0, double& e0, double& x1,
                           double& y1, double& z1, double& t1, double& e1,
                           int& status) const;
  void GetElectronEndpointGPU(const std::size_t i, double& x0, double& y0,
                              double& z0, double& t0, double& e0, double& x1,
                              double& y1, double& z1, double& t1, double& e1,
                              int& status) const;
  std::size_t GetNumberOfElectronDriftLinePoints(const std::size_t i = 0) const;
  void GetElectronDriftLinePoint(double& x, double& y, double& z, double& t,
                                 const std::size_t ip,
                                 const std::size_t ie = 0) const;

  std::size_t GetNumberOfPhotons() const { return m_photons.size(); }
  /** Retrieve a photon that was tracked in the last simulated avalanche.
    * \param i index of the photon
    * \param e energy of the photon
    * \param x0,y0,z0,t0 point and time of emission
    * \param x1,y1,z1,t1 point and time of absorption (or of leaving the
    *        medium)
    * \param status status code:
    *   - StatusPhotonAbsorbed (-4): absorbed in the gas,
    *   - StatusLeftDriftMedium (-5): left the drift medium, or could not be
    *     absorbed anywhere in the gas (in which case the end point is the
    *     same as the starting point),
    *   - StatusCalculationAbandoned (-3): dropped because the limit set
    *     using SetPhotonTransportLimit was reached. */
  void GetPhoton(const std::size_t i, double& e, double& x0, double& y0,
                 double& z0, double& t0, double& x1, double& y1, double& z1,
                 double& t1, int& status) const;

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
   * A seed that cannot be transported is reported and recorded, not
   * thrown: the other seeds of the same event are transported as usual.
   */
  ///@{
  /** Calculate an electron drift line.
   * \param x,y,z,t starting point of the electron
   * \param e initial energy of the electron
   * \param dx,dy,dz initial direction vector of the electron
   * If the initial direction is not specified, it is sampled randomly.
   * \param w weight (multiplicity) of the electron
   * Secondary electrons are not transported. */
  bool DriftElectron(const double x, const double y, const double z,
                     const double t, const double e, const double dx = 0.,
                     const double dy = 0., const double dz = 0.,
                     const std::size_t w = 1);

  /// Calculate an avalanche initiated by a given electron.
  bool AvalancheElectron(const double x, const double y, const double z,
                         const double t, const double e, const double dx = 0.,
                         const double dy = 0., const double dz = 0.,
                         const std::size_t w = 1);
  /// Add an electron to the list of particles to be transported.
  void AddElectron(const double x, const double y, const double z,
                   const double t, const double e, const double dx = 0.,
                   const double dy = 0., const double dz = 0.,
                   const std::size_t w = 1);
  /// Continue the avalanche simulation from the current set of electrons,
  /// that is from the end points that are still alive or were held back
  /// by the time window. If there are none, the results of the previous
  /// call are left alone and a message says so.
  bool ResumeAvalanche();
  bool ResumeDrifting();
  ///@}

  /// Clear the lists of charge carriers (and photons) and
  /// reset the carrier counters.
  void ClearParticles();

  /** @name User handles
    * Callback functions, called on a step-by-step or collision-by-collision
    * basis. They can be any callable object (function, functor, lambda);
    * a lambda can capture, so there is no need for global variables.
    *
    * \remark If multithreading is switched on (see EnableMultithreading),
    * the handles are called concurrently from several worker threads.
    * They must not modify shared state without synchronisation.
    */
  ///@{
  /// Set a callback function to be called at every step.
  void SetUserHandleStep(
      std::function<void(double x, double y, double z, double t, double e,
                         double dx, double dy, double dz, bool hole, int band)> f);
  /// Deactivate the user handle called at every step.
  void UnsetUserHandleStep() { m_userHandleStep = nullptr; }
  /// Set a callback function to be called at every (real) collision.
  void SetUserHandleCollision(
      std::function<void(double x, double y, double z, double t, int type,
                         int level, Medium* m, double e0, double e1, double dx0,
                         double dy0, double dz0, double dx1, double dy1,
                         double dz1)>
          f);
  /// Deactivate the user handle called at every collision.
  void UnsetUserHandleCollision() { m_userHandleCollision = nullptr; }
  /// Set a user handling procedure, to be called at every attachment.
  void SetUserHandleAttachment(
      std::function<void(double x, double y, double z, double t, int type,
                         int level, Medium* m)>
          f);
  /// Deactivate the user handle called at every attachment.
  void UnsetUserHandleAttachment() { m_userHandleAttachment = nullptr; }
  /// Set a user handling procedure, to be called at every inelastic collision.
  void SetUserHandleInelastic(
      std::function<void(double x, double y, double z, double t, int type,
                         int level, Medium* m)>
          f);
  /// Deactivate the user handle called at every inelastic collision.
  void UnsetUserHandleInelastic() { m_userHandleInelastic = nullptr; }
  /// Set a user handling procedure, to be called at every ionising collision
  /// or excitation followed by Penning transfer.
  void SetUserHandleIonisation(
      std::function<void(double x, double y, double z, double t, int type,
                         int level, Medium* m)>
          f);
  /// Deactivate the user handle called at every ionisation.
  void UnsetUserHandleIonisation() { m_userHandleIonisation = nullptr; }

  /** Set a user handling procedure, to be called at every photon collision
    * (only relevant if photon transport is switched on).
    * \param x,y,z,t point and time of the collision
    * \param e energy of the photon
    * \param type collision type (see GarfieldConstants.hh); note that
    *        PhotonCollisionType::Excitation means absorption by a discrete
    *        excitation line
    * \param level index of the cross-section term or, for absorption by a
    *        discrete line, of the excitation level
    * \param m medium in which the collision took place
    * \param w weight (multiplicity) of the photon */
  void SetUserHandlePhoton(
      std::function<void(double x, double y, double z, double t, double e,
                         int type, int level, Medium* m, std::size_t w)>
          f);
  /// Deactivate the user handle called at every photon collision.
  void UnsetUserHandlePhoton() { m_userHandlePhoton = nullptr; }

  /** Set a user handling procedure, to be called when a particle leaves the
    * drift medium or the drift area, or hits a plane.
    * \param p type of the particle
    * \param x,y,z,t point and time at which the particle stopped
    * \param e energy of the particle
    * \param dx,dy,dz direction of the particle
    * \param w weight (multiplicity) of the particle
    * \param status status code (StatusLeftDriftMedium, StatusLeftDriftArea
    *        or StatusHitPlane, see GarfieldConstants.hh)
    *
    * \remark The handle is not called for particles that stop for other
    * reasons (attachment, transport cuts, time window).
    * \remark Photons for which the gas has no absorption cross-section at
    * all (typically those emitted in a transition between two excited
    * states, well below the photoionisation threshold) leave the medium
    * without being tracked: they are recorded as StatusLeftDriftMedium at
    * their point of emission and do not trigger this handle. */
  void SetUserHandleBoundaryCrossing(
      std::function<void(Particle p, double x, double y, double z, double t,
                         double e, double dx, double dy, double dz,
                         std::size_t w, int status)>
          f);
  /// Deactivate the user handle called at boundary crossings.
  void UnsetUserHandleBoundaryCrossing() {
    m_userHandleBoundaryCrossing = nullptr;
  }

  /** Set a user handling procedure to be called at every excitation, to be
    * used for simulating the de-excitation of the excited state with a
    * model of one's own (as an alternative to, or on top of, the one built
    * into the medium).
    * \param x,y,z,t location and time of the excitation
    * \param level index of the cross-section term
    * \param m medium in which the excitation took place
    * \param e excitation energy
    * \param secondaries particles produced in the de-excitation. On input,
    *        the list holds the products of the de-excitation model of the
    *        medium (empty if there is none); the handle can extend it,
    *        modify it, or clear it and provide its own.
    *
    * Only electrons and photons in the list are used. Electrons are
    * assumed to stem from an ionisation, so an ion is created together with
    * each of them, at a distance given by the "distance" member and after
    * the time given by the "time" member. Photons are only tracked if
    * photon transport is switched on (EnablePhotonTransport). */
  void SetUserHandleDeexcitation(
      std::function<void(double x, double y, double z, double t, int level,
                         Medium* m, double e,
                         std::vector<Medium::Secondary>& secondaries)>
          f);
  /// Deactivate the user handle called at every excitation.
  void UnsetUserHandleDeexcitation() { m_userHandleDeexcitation = nullptr; }

  /** Set a user handling procedure to be called when the flight of a photon
    * is stopped by a boundary, that is when the photon leaves the drift
    * medium or the drift area, hits a plane or a wire, or crosses an
    * interface. The status code and the coordinates tell which boundary was
    * hit and where, so the handle can decide what the photon ran into. It
    * can be used, for instance, for simulating photoelectric emission from
    * an electrode.
    * \param x,y,z,t point and time at which the photon was stopped
    * \param e energy of the photon
    * \param dx,dy,dz direction of the photon
    * \param status status code (see GarfieldConstants.hh)
    * \param secondaries particles released at this point (the list is
    *        empty on input).
    *
    * Only electrons in the list are used. They are added to the avalanche
    * at the point where the photon was stopped (which is still inside the
    * drift medium) and after the time given by the "time" member. Note that
    * no ion is created along with them.
    *
    * \remark This handle is not called when the photon is absorbed in the
    * gas; use SetUserHandlePhoton for that. */
  void SetUserHandlePhotonBoundaryCrossing(
      std::function<void(double x, double y, double z, double t, double e,
                         double dx, double dy, double dz, int status,
                         std::vector<Medium::Secondary>& secondaries)>
          f);
  /// Deactivate the user handle called when a photon is stopped by a
  /// boundary.
  void UnsetUserHandlePhotonBoundaryCrossing() {
    m_userHandlePhotonBoundaryCrossing = nullptr;
  }
  ///@}

  /// Print the current configuration.
  void Print() const;

  /// Switch on debugging messages.
  void EnableDebugging() { m_debug = true; }
  void DisableDebugging() { m_debug = false; }

  // class to store CPU/GPU benchmark comparisons
  struct Statistics {
    std::vector<double> gpu_stack_process_time;
    std::vector<double> cpu_stack_process_time;
    std::vector<double> gpu_stack_transport_time;
    std::vector<double> cpu_stack_transport_time;

    std::vector<std::size_t> stack_old_size;
    std::vector<std::size_t> stack_new_size;
  };

  Statistics GetStatistics() { return m_stats; }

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
  void SetRunModeOptions(MPRunMode mode, int device = -1);
  void SetMaxNumShowerLoops(int max_loops) { m_maxNumShowerLoops = max_loops; }
  void SetShowProgress(bool show_progress) { m_showProgress = show_progress; }
  void SetDebugShowerIterationAndElectronID(int iter_num, int elec_id) {
    m_debugShowerLoopNum = iter_num;
    m_debugElectronID = elec_id;
  }

  /// Enable multithreading for the avalanche calculation.
  /// @param nThreads Number of threads to use (default: 0, which means
  /// automatic).
  /// @param printProgress Whether to print a progress bar to the console (default: true).
  void EnableMultithreading(const unsigned nThreads = 0, const bool printProgress = true);

 private:
  std::string m_className = "AvalancheMicroscopic";

  MPRunMode m_runMode{MPRunMode::Normal};
  int m_cudaDevice{-1};
  int m_maxNumShowerLoops{-1};
  int m_debugElectronID{-1};
  int m_debugShowerLoopNum{-1};
  bool m_showProgress{false};
  AvalancheMicroscopicGPU* m_gpuInterface{nullptr};

  Statistics m_stats;

  Sensor* m_sensor{nullptr};

  std::vector<Electron> m_electrons;
  std::vector<Electron> m_electrons_gpu;
  std::vector<Electron> m_holes;
  std::vector<Ion> m_ions;
  std::vector<Ion> m_negativeIons;

  std::vector<Seed> m_stackStoreCPU;
  std::vector<Electron> m_stackStoreGPU;

  struct Photon {
    int status{0};      ///< Status
    double energy{0.};  ///< Energy
    double x0{0.};
    double y0{0.};
    double z0{0.};
    double t0{0.};  ///< Starting point and time.
    double x1{0.};
    double y1{0.};
    double z1{0.};
    double t1{0.};  ///< End point and time.
  };
  std::vector<Photon> m_photons;

  /// Number of electrons produced
  int m_nElectrons{0};
  /// Number of holes produced
  int m_nHoles{0};
  /// Number of ions produced
  int m_nIons{0};
  int m_nNegativeIons{0};

  /// Number of electrons produced
  unsigned int m_nPenningGPU{0};
  int m_nElectronsGPU{0};
  /// Number of holes produced
  int m_nHolesGPU{0};
  /// Number of ions produced
  int m_nIonsGPU{0};

  ViewDrift* m_viewer{nullptr};
  bool m_plotExcitations{false};
  bool m_plotIonisations{false};
  bool m_plotAttachments{false};

  TH1* m_histElectronEnergy{nullptr};
  TH1* m_histHoleEnergy{nullptr};
  TH1* m_histDistance{nullptr};
  char m_distanceOption{'r'};
  std::vector<int> m_distanceHistogramType;

  TH1* m_histSecondary{nullptr};

  bool m_useInterfaceCrossings = true;
  bool m_doSignal{true};
  bool m_useWeightingPotential{true};
  bool m_integrateWeightingField{false};
  bool m_doInducedCharge{false};

  bool m_computePathLength{false};
  bool m_storeDriftLines{false};
  bool m_usePhotons{false};
  bool m_useBandStructure{true};
  bool m_useNullCollisionSteps{false};
  bool m_useBfieldAuto{true};
  bool m_useBfield{false};

  bool m_rknSteps{false};
  double m_rknsteperrortol{1.e-10};
  double m_rknMinh{1.e-5};
  // Factor by which the time between (fictitious) collisions is reduced
  // when stepping at null collisions; 1 / nSteps, see
  // EnableNullCollisionSteps. It is applied when the time is calculated
  // from the rate, not per step: applying it per step would shrink the
  // step geometrically and the transport would grind to a halt.
  double m_nullCollScale{1.};

  // Transport cuts
  double m_deltaCut{0.};
  double m_gammaCut{0.};

  // Max. number of photon interactions per primary photon.
  std::size_t m_photonLimit{1000};

  // Max. avalanche size
  std::size_t m_sizeCut{0};

  std::size_t m_nCollSkip{100};
  std::size_t m_nCollPlot{100};

  bool m_hasTimeWindow{false};
  double m_tMin{0.};
  double m_tMax{0.};

  // User procedures
  std::function<void(double x, double y, double z, double t, double e,
                     double dx, double dy, double dz, bool hole, int band)>
      m_userHandleStep;
  std::function<void(double x, double y, double z, double t, int type,
                     int level, Medium* m, double e0, double e1, double dx0,
                     double dy0, double dz0, double dx1, double dy1,
                     double dz1)>
      m_userHandleCollision;
  std::function<void(double x, double y, double z, double t, int type,
                     int level, Medium* m)>
      m_userHandleAttachment;
  std::function<void(double x, double y, double z, double t, int type,
                     int level, Medium* m)>
      m_userHandleInelastic;
  std::function<void(double x, double y, double z, double t, int type,
                     int level, Medium* m)>
      m_userHandleIonisation;
  std::function<void(double x, double y, double z, double t, double e, int type,
                     int level, Medium* m, std::size_t w)>
      m_userHandlePhoton;
  std::function<void(Particle p, double x, double y, double z, double t,
                     double e, double dx, double dy, double dz, std::size_t w,
                     int status)>
      m_userHandleBoundaryCrossing;
  std::function<void(double x, double y, double z, double t, int level,
                     Medium* m, double e,
                     std::vector<Medium::Secondary>& secondaries)>
      m_userHandleDeexcitation;
  std::function<void(double x, double y, double z, double t, double e,
                     double dx, double dy, double dz, int status,
                     std::vector<Medium::Secondary>& secondaries)>
      m_userHandlePhotonBoundaryCrossing;

  /// Number of threads to use for the avalanche simulation.
  unsigned m_nThreads = 1;
  // Whether to print a progress bar to the console during the avalanche simulation.
  bool m_printProgressThread = true;

  // Switch on/off debugging messages
  bool m_debug{false};

  bool TransportElectrons(std::vector<Seed>& stack, const bool aval);
  int TransportElectron(const Seed& seed, const bool signal,
                        std::vector<double>& ts,
                        std::vector<std::array<double, 3> >& xs,
                        std::vector<Point>& path, std::vector<Seed>& stack,
                        std::vector<Photon>& photons);
  int TransportElectronBfield(const Seed& seed, const bool signal,
                              std::vector<double>& ts,
                              std::vector<std::array<double, 3> >& xs,
                              std::vector<Point>& path,
                              std::vector<Seed>& stack,
                              std::vector<Photon>& photons);
  int TransportElectronSc(const Seed& seed, const bool signal,
                          std::vector<double>& ts,
                          std::vector<std::array<double, 3> >& xs,
                          std::vector<Point>& path, std::vector<Seed>& stack,
                          std::vector<Photon>& photons);
  /** Transport a photon and the photons emitted in its wake.
    * The photons that were tracked are appended to the list passed as
    * last argument (as opposed to being added to m_photons directly): this
    * function can be called from several threads at a time. */
  void TransportPhoton(const double x, const double y, const double z,
                       const double t, const double e, const std::size_t w,
                       std::vector<Seed>& stack,
                       std::vector<Photon>& photons);
  /// Add photons tracked by a worker to the list of photons and, if
  /// requested, to the viewer. Not thread-safe: to be called by the
  /// main thread only.
  void StorePhotons(std::vector<Photon>& photons);

  /// Transport a stack of particles, either in normal mode (single-threaded)
  /// or in multithreaded mode, depending on the settings of the class.
  /// @param aval Allow the avalanche to grow (i.e. allow ionising collisions) or not.
  /// @param stack The stack of particles to be transported.
  /// @param newParticles The stack of newly created particles during the transport.
  /// @param signal Whether to calculate the induced signal or not.
  /// @param useBfield Whether to use the magnetic field in the transport.
  /// @param sc Whether to use the scattering model in the transport.
  /// @param useMT Whether to share the stack out over worker threads. Decided
  ///        once per event by TransportElectrons, not here: the generation
  ///        loop calls this function many times.
  /// @return True if the transport was successful, false otherwise.
  bool transportParticleStack(const bool aval, std::vector<Seed>& stack,
                              std::vector<Seed>& newParticles,
                              const bool signal, const bool useBfield,
                              const bool sc, const bool useMT);
  // Single-threaded version of the particle stack transport.
   bool transportParticleStackST(const bool aval, std::vector<Seed>& stack,
                              std::vector<Seed>& newParticles,
                              const bool signal, const bool useBfield,
                              const bool sc);
  // Multithreaded version of the particle stack transport.
  bool transportParticleStackMT(const bool aval, std::vector<Seed>& stack,
                              std::vector<Seed>& newParticles,
                              const bool signal, const bool useBfield,
                              const bool sc);
  void Terminate(double x0, double y0, double z0, double t0, double& x1,
                 double& y1, double& z1, double& t1) const;

  void CreatePenningElectron(const double x, const double y, const double z,
                             const double t, const std::size_t w,
                             const double ds, const double dt, const double ep,
                             const int level, std::vector<Seed>& stack) const;
  /// Hand a batch of finished drift lines to the viewer. Called on the main
  /// thread, so that the order in the plot does not depend on which worker
  /// finished first, and it truncates the paths that are not to be kept.
  void PlotDriftLines(const Particle particle, std::vector<Electron>& lines);
  void CallUserHandles(const int cstype, const double x, const double y,
                       const double z, const double t, const int level,
                       Medium* medium, const double en1, const double en,
                       const double kx, const double ky, const double kz,
                       const double kx1, const double ky1,
                       const double kz1) const;
  void FillDistanceHistogram(const int cstype, const double x, const double y,
                             const double z, double& xLast, double& yLast,
                             double& zLast) const;
  /// Calculate superpaticles
  MergeScheme m_mergeScheme = MergeScheme::ConserveEnergy;

 public:
  std::vector<Seed> GetStackOld() { return m_stackStoreCPU; }
  std::vector<Electron> GetStackOldGPU() { return m_stackStoreGPU; }

  friend class AvalancheMicroscopicGPU;
};
}  // namespace Garfield

#endif
