#ifndef G_SENSOR_H
#define G_SENSOR_H

#include <array>
#include <atomic>
#include <cstddef>
#include <functional>
#include <mutex>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

class TPad;

namespace Garfield {

class SensorGPU;
class Shaper;
class Component;
class Medium;

/// Sensor
class Sensor {
 public:
  /// Default constructor.
  Sensor() = default;
  /// Destructor.
  ~Sensor() = default;

  /// Constructor from a single component.
  explicit Sensor(Component* comp);
  explicit Sensor(std::nullptr_t) = delete;

  /// Add a component.
  void AddComponent(Component* comp);
  /// Get the number of components attached to the sensor.
  std::size_t GetNumberOfComponents() const { return m_components.size(); }
  /// Retrieve the pointer to a given component.
  Component* GetComponent(const std::size_t i) const;
  /// Activate/deactivate a given component.
  void EnableComponent(const std::size_t i, const bool on);
  /// Activate/deactivate use of the magnetic field of a given component.
  void EnableMagneticField(const std::size_t i, const bool on);
  /// Does the sensor have a non-zero magnetic field?
  bool HasMagneticField() const;

  /// Add an electrode.
  void AddElectrode(Component* comp, const std::string& label);
  /// Add all electrodes from a component.
  void AddElectrodes(Component* comp);
  /// Get the number of electrodes attached to the sensor.
  std::size_t GetNumberOfElectrodes() const { return m_electrodes.size(); }
  /// Remove all electrodes.
  void ClearElectrodes();
  /// Remove all components, electrodes and reset the sensor.
  void Clear();

  /** Keep track of the signals induced by electrons and by ions (or holes)
   * separately, in addition to the total signal (default: on).
   * Switching this off saves the time needed for accumulating and for
   * processing the individual contributions, which are otherwise treated
   * in the same way as the total signal by IntegrateSignal,
   * ConvoluteSignal and DelayAndSubtractFraction.
   */
  void EnableChargeCarrierSignals(const bool on = true) {
    m_storeCarrierSignals = on;
  }
  /// Are the signals induced by the individual charge carriers available?
  bool HasChargeCarrierSignals() const { return m_storeCarrierSignals; }

  /// Get the drift field and potential at (x, y, z).
  void ElectricField(const double x, const double y, const double z, double& ex,
                     double& ey, double& ez, double& v, Medium*& medium,
                     int& status);
  /// Get the drift field at (x, y, z).
  void ElectricField(const double x, const double y, const double z, double& ex,
                     double& ey, double& ez, Medium*& medium, int& status);

  /// Get the magnetic field at (x, y, z).
  void MagneticField(const double x, const double y, const double z, double& bx,
                     double& by, double& bz, int& status);

  /// Get the weighting field at (x, y, z).
  void WeightingField(const double x, const double y, const double z,
                      double& wx, double& wy, double& wz,
                      const std::string& label);
  /// Get the weighting potential at (x, y, z).
  /// Returns NaN if the point is outside the region where the weighting
  /// potential of this electrode is defined (see
  /// Component::WeightingPotential); the components are summed, so this
  /// is the case as soon as one of them cannot answer.
  double WeightingPotential(const double x, const double y, const double z,
                            const std::string& label);

  /// Get the delayed weighting potential at (x, y, z).
  double DelayedWeightingPotential(const double x, const double y,
                                   const double z, const double t,
                                   const std::string& label);

  /// Get the medium at (x, y, z).
  Medium* GetMedium(const double x, const double y, const double z);

  /** @name Transport parameters
   * Retrieve the drift velocity, Townsend or attachment coefficient at a
   * point. The value is taken from a component-provided map where available
   * (and if EnableTransportMaps is set), otherwise it is looked up in the
   * medium at the local electric (and magnetic) field.
   * The overloads that take the field and medium as arguments do not 
   * evaluate the field (use them in inner loops where E, B
   * and the medium are already known); the short overloads evaluate the field
   * once internally. 
   */
  ///@{
  /// Get the electron drift velocity at (x, y, z).
  bool ElectronVelocity(const double x, const double y, const double z,
                        double& vx, double& vy, double& vz);
  bool ElectronVelocity(const double x, const double y, const double z,
                        const double ex, const double ey, const double ez,
                        const double bx, const double by, const double bz,
                        Medium* medium, const bool useMaps, double& vx,
                        double& vy, double& vz);
  /// Get the hole drift velocity at (x, y, z).
  bool HoleVelocity(const double x, const double y, const double z, double& vx,
                    double& vy, double& vz);
  bool HoleVelocity(const double x, const double y, const double z,
                    const double ex, const double ey, const double ez,
                    const double bx, const double by, const double bz,
                    Medium* medium, const bool useMaps, double& vx, double& vy,
                    double& vz);
  /// Get the ion drift velocity at (x, y, z).
  bool IonVelocity(const double x, const double y, const double z, double& vx,
                   double& vy, double& vz);
  bool IonVelocity(const double x, const double y, const double z,
                   const double ex, const double ey, const double ez,
                   const double bx, const double by, const double bz,
                   Medium* medium, double& vx, double& vy, double& vz);
  /// Get the negative ion drift velocity at (x, y, z).
  bool NegativeIonVelocity(const double x, const double y, const double z,
                           double& vx, double& vy, double& vz);
  bool NegativeIonVelocity(const double x, const double y, const double z,
                           const double ex, const double ey, const double ez,
                           const double bx, const double by, const double bz,
                           Medium* medium, double& vx, double& vy, double& vz);
  /// Get the electron Townsend coefficient at (x, y, z).
  bool ElectronTownsend(const double x, const double y, const double z,
                        double& alpha);
  bool ElectronTownsend(const double x, const double y, const double z,
                        const double ex, const double ey, const double ez,
                        const double bx, const double by, const double bz,
                        Medium* medium, const bool useMaps, double& alpha);
  /// Get the hole Townsend coefficient at (x, y, z).
  bool HoleTownsend(const double x, const double y, const double z,
                    double& alpha);
  bool HoleTownsend(const double x, const double y, const double z,
                    const double ex, const double ey, const double ez,
                    const double bx, const double by, const double bz,
                    Medium* medium, const bool useMaps, double& alpha);
  /// Get the electron attachment coefficient at (x, y, z).
  bool ElectronAttachment(const double x, const double y, const double z,
                          double& eta);
  bool ElectronAttachment(const double x, const double y, const double z,
                          const double ex, const double ey, const double ez,
                          const double bx, const double by, const double bz,
                          Medium* medium, const bool useMaps, double& eta);
  /// Get the hole attachment coefficient at (x, y, z).
  bool HoleAttachment(const double x, const double y, const double z,
                      double& eta);
  bool HoleAttachment(const double x, const double y, const double z,
                      const double ex, const double ey, const double ez,
                      const double bx, const double by, const double bz,
                      Medium* medium, const bool useMaps, double& eta);
  /// Prefer component-provided transport maps (velocity, Townsend, attachment)
  /// where a component advertises them. Applies to the short overloads that
  /// evaluate the field internally; the overloads that take the field as
  /// arguments receive the preference explicitly (useMaps). Enabled by default.
  void EnableTransportMaps(const bool on = true) { m_useTransportMaps = on; }
  ///@}

  /// Switch debugging messages on/off.
  void EnableDebugging(const bool on = true) { m_debug = on; }

  /// Set the user area to the default.
  bool SetArea(const bool verbose = false);
  /// Set the user area explicitly.
  bool SetArea(const double xmin, const double ymin, const double zmin,
               const double xmax, const double ymax, const double zmax);
  /// Return the current user area.
  bool GetArea(double& xmin, double& ymin, double& zmin, double& xmax,
               double& ymax, double& zmax);
  /// Check if a point is inside the user area.
  bool IsInArea(const double x, const double y, const double z);

  /// Check if a point is inside an active medium and inside the user area.
  bool IsInside(const double x, const double y, const double z);

  /// Return the voltage range.
  bool GetVoltageRange(double& vmin, double& vmax);

  /// Start a new event, when computing the average signal over multiple events.
  void NewSignal() { m_nEvents.fetch_add(1, std::memory_order_relaxed); }
  /// Number of events the signals are averaged over.
  std::size_t GetNumberOfEvents() const { return m_nEvents; }
  /// Reset signals and induced charges of all electrodes.
  void ClearSignal();

  /** Set the time window and binning for the signal calculation.
   * \param tstart start time [ns]
   * \param tstep bin width [ns]
   * \param nsteps number of bins
   */
  void SetTimeWindow(const double tstart, const double tstep,
                     const std::size_t nsteps);
  /// Retrieve the time window and binning.
  void GetTimeWindow(double& tstart, double& tstep, std::size_t& nsteps) const {
    tstart = m_tStart;
    tstep = m_tStep;
    nsteps = m_nTimeBins;
  }

  /// Compute the component of the signal due to the delayed weighting field.
  void EnableDelayedSignal(const bool on = true) { m_delayedSignal = on; }
  /// Set the number of points to be used when averaging the delayed
  /// signal vector over a time bin (default: 0).
  /// The averaging is done with a \f$2\times navg + 1\f$ point
  /// Simpson integration.
  void SetDelayedSignalAveragingOrder(const std::size_t navg) {
    m_nAvgDelayedSignal = navg;
  }

  /// Set/override the signal in a given time bin explicitly.
  void SetSignal(const std::string& label, const std::size_t bin,
                 const double signal);
  /// Set/override the signal.
  void SetSignal(const std::string& label, const std::vector<double>& ts,
                 const std::vector<double>& is);
  /// Retrieve the total signal for a given electrode and time bin.
  double GetSignal(const std::string& label, const std::size_t bin);
  /// Retrieve the electron signal for a given electrode and time bin.
  double GetSignal(const std::string& label, const std::size_t bin,
                   const int comp);
  /// Retrieve the prompt signal for a given electrode and time bin.
  double GetPromptSignal(const std::string& label, const std::size_t bin);
  /// Retrieve the delayed signal for a given electrode and time bin.
  double GetDelayedSignal(const std::string& label, const std::size_t bin);
  /// Retrieve the electron signal for a given electrode and time bin.
  double GetElectronSignal(const std::string& label, const std::size_t bin);
  /// Retrieve the ion or hole signal for a given electrode and time bin.
  double GetIonSignal(const std::string& label, const std::size_t bin);
  /// Retrieve the delayed electron signal for a given electrode and time bin.
  double GetDelayedElectronSignal(const std::string& label,
                                  const std::size_t bin);
  /// Retrieve the delayed ion/hole signal for a given electrode and time bin.
  double GetDelayedIonSignal(const std::string& label, const std::size_t bin);
  /// Calculated using the weighting potentials at the start and end points.
  double GetInducedCharge(const std::string& label);

  /** Retrieve the total signal for a given electrode, for all time bins.
    * Same normalisation as the per-bin getter; the values line up with the
    * bin centres returned by GetTimes.
    */
  std::vector<double> GetSignal(const std::string& label);
  /// Retrieve the prompt signal for a given electrode, for all time bins.
  std::vector<double> GetPromptSignal(const std::string& label);
  /// Retrieve the delayed signal for a given electrode, for all time bins.
  std::vector<double> GetDelayedSignal(const std::string& label);
  /// Retrieve the electron signal for a given electrode, for all time bins.
  std::vector<double> GetElectronSignal(const std::string& label);
  /// Retrieve the ion/hole signal for a given electrode, for all time bins.
  std::vector<double> GetIonSignal(const std::string& label);
  /// Retrieve the delayed electron signal, for all time bins.
  std::vector<double> GetDelayedElectronSignal(const std::string& label);
  /// Retrieve the delayed ion/hole signal, for all time bins.
  std::vector<double> GetDelayedIonSignal(const std::string& label);
  /// Centre of each time bin of the signal window [ns].
  std::vector<double> GetTimes() const;

  /// Set the function to be used for evaluating the transfer function.
  void SetTransferFunction(std::function<double(double)>);
  /// Set the points to be used for interpolating the transfer function.
  void SetTransferFunction(const std::vector<double>& times,
                           const std::vector<double>& values);
  /// Set the transfer function using a Shaper object.
  void SetTransferFunction(Shaper& shaper);
  /// Evaluate the transfer function at a given time.
  double GetTransferFunction(const double t);
  /** Integral of the transfer function squared, normalised such that the
   * peak amplitude of the transfer function is unity. Determines the
   * amplitude of the white noise for a given ENC.
   */
  double TransferFunctionSq();
  /** Integral of the derivative of the transfer function squared, with the
   * same normalisation. Determines the amplitude of the series noise for a
   * given ENC. Evaluated using the same discretisation as the convolution,
   * so the value depends (weakly) on the width of the time bins.
   */
  double TransferFunctionDerivativeSq();
  /// Print some information about the presently set transfer function.
  void PrintTransferFunction();
  /// Plot the presently set transfer function.
  void PlotTransferFunction();
  /// Cache integral and FFT of the transfer function
  /// instead of recomputing it at every call (default: on).
  void EnableTransferFunctionCache(const bool on = true) {
    m_cacheTransferFunction = on;
  }
  /// Convolute the induced current on a given electrode
  /// with the transfer function.
  bool ConvoluteSignal(const std::string& label, const bool fft = false);
  /// Convolute all induced currents with the transfer function.
  bool ConvoluteSignals(const bool fft = false);
  /// Replace the signal on a given electrode by its integral.
  bool IntegrateSignal(const std::string& label);
  /// Replace the signals on all electrodes curve by their integrals.
  bool IntegrateSignals();
  /// Return whether the signal has been integrated/convoluted.
  bool IsIntegrated(const std::string& label) const;

  /// Delay the signal and subtract an attenuated copy
  /// (modelling a constant fraction discriminator).
  /// \f[
  ///   v_{out} = v_{in}\left(t - t_d\right) - f v_{in}.
  /// \f]
  bool DelayAndSubtractFraction(const double td, const double f);
  /** Add white noise to the induced signal, given a desired output ENC.
   * \param label name of the electrode
   * \param enc Equivalent Noise Charge, in electrons.
   * \param poisson flag to sample the number of noise pulses from a
   *                Poisson distribution. Otherwise the noise charge in each
   *                bin is sampled from a Gaussian distribution.
   * \param q0      amplitude of the noise delta pulses (in electrons).
   */
  void AddWhiteNoise(const std::string& label, const double enc,
                     const bool poisson = true, const double q0 = 1.);
  /// Add white noise to the induced signals on all electrodes.
  void AddWhiteNoise(const double enc, const bool poisson = true,
                     const double q0 = 1.);

  /** Add series (voltage) noise to the induced signal, given a desired
   * output ENC.
   * \param label name of the electrode
   * \param enc Equivalent Noise Charge, in electrons.
   *
   * Series noise is white at the source but is differentiated on its way
   * to the output, such that the noise power spectrum at the output is
   * proportional to \f$\omega^2\left|F\left(\omega\right)\right|^2\f$
   * instead of \f$\left|F\left(\omega\right)\right|^2\f$, where
   * \f$F\f$ is the Fourier transform of the transfer function \f$f\f$.
   * Like AddWhiteNoise, this function is to be called before convoluting
   * the induced current with the transfer function.
   */
  void AddSeriesNoise(const std::string& label, const double enc);
  /// Add series noise to the induced signals on all electrodes.
  void AddSeriesNoise(const double enc);

  /// Spectral shape of the noise added by AddNoise.
  enum class NoiseType {
    Parallel,  ///< noise current at the input (white)
    Series,    ///< noise voltage at the input (white)
    Flicker    ///< noise voltage at the input, with a 1/f power spectrum
  };
  /** Add noise with a given spectrum to the convoluted signal.
   * \param label name of the electrode
   * \param enc Equivalent Noise Charge, in electrons.
   * \param type spectral shape of the noise at the input.
   *
   * In contrast to AddWhiteNoise and AddSeriesNoise, which add a noise
   * current that is subsequently processed by the transfer function, this
   * function is to be called \b after convoluting the signal. The noise is
   * generated in the frequency domain, so it is stationary over the entire
   * time window (the other two need a few peaking times to build up).
   *
   * A noise voltage at the input is converted to a noise current by the
   * detector capacitance, which introduces a factor \f$\omega\f$. The power
   * spectrum of the noise current is therefore constant for \c Parallel,
   * proportional to \f$\omega^2\f$ for \c Series, and proportional to
   * \f$\omega\f$ for \c Flicker.
   */
  void AddNoise(const std::string& label, const double enc,
                const NoiseType type);
  /// Add noise with a given spectrum to the convoluted signals on all
  /// electrodes.
  void AddNoise(const double enc, const NoiseType type = NoiseType::Parallel);
  /** Add noise with a user-defined spectrum to the convoluted signal.
   * \param label name of the electrode
   * \param enc Equivalent Noise Charge, in electrons.
   * \param psd power spectral density of the noise current at the input,
   *            as a function of the angular frequency in rad/ns. Only the
   *            shape matters; the normalisation is set by the ENC.
   */
  void AddNoise(const std::string& label, const double enc,
                std::function<double(double)> psd);
  /// Add noise with a user-defined spectrum to the convoluted signals on
  /// all electrodes.
  void AddNoise(const double enc, std::function<double(double)> psd);
  /** Add noise with a given spectrum to the convoluted signal.
   * \param label name of the electrode
   * \param enc Equivalent Noise Charge, in electrons.
   * \param type "parallel" (or, equivalently, "white"), "series", or
   *             "flicker" (or "1/f"). Not case sensitive.
   */
  void AddNoise(const std::string& label, const double enc,
                const std::string& type);
  /// Add noise with a given spectrum to the convoluted signals on all
  /// electrodes.
  void AddNoise(const double enc, const std::string& type);

  /** Determine the threshold crossings of the current signal curve.
   * \param thr threshold value
   * \param label electrode for which to compute the threshold crossings
   * \param n number of threshold crossings
   */
  bool ComputeThresholdCrossings(const double thr, const std::string& label,
                                 int& n);
  /// Get the number of threshold crossings
  /// (after having called ComputeThresholdCrossings).
  std::size_t GetNumberOfThresholdCrossings() const {
    return m_thresholdCrossings.size();
  }
  /** Retrieve the time and type of a given threshold crossing (after having
   * called ComputeThresholdCrossings.
   * \param i index
   * \param time threshold crossing time [ns]
   * \param level threshold (should correspond to the value requested).
   * \param rise flag whether the crossing is on a rising or falling slope.
   */
  bool GetThresholdCrossing(const std::size_t i, double& time, double& level,
                            bool& rise) const;

  /// Calculate the signal from a drift line using the
  /// weighting potential method.
  void AddSignalWeightingPotential(
      const double q, const std::vector<double>& ts,
      const std::vector<std::array<double, 3> >& xs);
  /// Calculate the signal from an avalanche using the
  /// weighting potential method.
  void AddSignalWeightingPotential(
      const double q, const std::vector<double>& ts,
      const std::vector<std::array<double, 3> >& xs,
      const std::vector<double>& qs);
  /// Calculate the signal from a drift line using the
  /// weighting field method.
  void AddSignalWeightingField(const double q, const std::vector<double>& ts,
                               const std::vector<std::array<double, 3> >& xs,
                               const bool integrateWeightingField);
  /// Calculate the signal from a drift line using the
  /// weighting field method, given the drift velocities at each
  /// drift line point.
  void AddSignalWeightingField(const double q, const std::vector<double>& ts,
                               const std::vector<std::array<double, 3> >& xs,
                               const std::vector<std::array<double, 3> >& vs,
                               const std::vector<double>& ns, const int navg);

  /// Plot the induced signal.
  void PlotSignal(const std::string& label, TPad* pad,
                  const std::string optTotal = "t",
                  const std::string optPrompt = "",
                  const std::string optDelayed = "");
  /// Exporting induced signal to a csv file.
  void ExportSignal(const std::string& label, const std::string& filename,
                    const bool chargeCariers = false) const;

  /// Add the induced charge from a charge carrier drift between two points.
  void AddInducedCharge(const double q, const double x0, const double y0,
                        const double z0, const double x1, const double y1,
                        const double z1);

  /// Determine whether a line between two points crosses a wire,
  /// calls Component::CrossedWire.
  bool CrossedWire(const double x0, const double y0, const double z0,
                   const double x1, const double y1, const double z1,
                   double& xc, double& yc, double& zc, const bool centre,
                   double& rc);
  /// Determine whether a point is in the trap radius of a wire.
  bool InTrapRadius(const double q0, const double x0, const double y0,
                    const double z0, double& xw, double& yw, double& rw);
  /// Determine whether a line between two points crosses a plane,
  /// calls Component::CrossedPlane.
  bool CrossedPlane(const double x0, const double y0, const double z0,
                    const double x1, const double y1, const double z1,
                    double& xc, double& yc, double& zc);
  /// Determine whether a line between two points crosses an interface
  /// between an active and a non-active region,
  /// calls Component::CrossedInterface.
  bool CrossedInterface(const double x0, const double y0, const double z0,
                        const double x1, const double y1, const double z1,
                        double& xc, double& yc, double& zc);
  /// Do any of the components support interface-crossing checks?
  bool HasInterfaceCrossings() const;

  /// Integrate the electric field flux through a line from
  /// (x0,y0,z0) to (x1,y1,z1) along a direction (xp,yp,zp).
  double IntegrateFluxLine(const double x0, const double y0, const double z0,
                           const double x1, const double y1, const double z1,
                           const double xp, const double yp, const double zp,
                           const std::size_t nI, const int isign = 0);
  // TODO!
  double GetTotalInducedCharge(const std::string& label);

  double StepSizeHint();
  double StepSizeHint(const double x, const double y, const double z);

  // Return the labels of electrodes/readouts defined for a given label.
  std::vector<std::string> GetElectrodeLabels() const;

  /// Create and initialise GPU Transfer class
  double CreateGPUTransferObject(SensorGPU*& sensor_gpu);
#if USEGPU
  /// Transfer the electrode signals from the GPU to the CPU
  void TransferGPUElectrodeSignals(SensorGPU*& sensor_gpu);
#endif

 private:
  std::string m_className{"Sensor"};
  /// Mutex.
  std::mutex m_mutex;

  /// Components
  std::vector<std::tuple<Component*, bool, bool> > m_components;

  /// Which of the signal arrays of an electrode a getter asks for.
  enum class SignalType {
    Total,
    Prompt,
    Delayed,
    Electron,
    Ion,
    DelayedElectron,
    DelayedIon
  };
  /// Sum one of the signal arrays over the electrodes with a given label.
  std::vector<double> AccumulateSignal(const std::string& label,
                                       const SignalType type);

  struct Electrode {
    Component* comp;
    std::string label;
    std::vector<double> signal;
    std::vector<double> delayedSignal;
    std::vector<double> electronSignal;
    std::vector<double> ionSignal;
    std::vector<double> delayedElectronSignal;
    std::vector<double> delayedIonSignal;
    double charge;
    bool integrated;
  };
  /// Electrodes
  std::vector<Electrode> m_electrodes;

  // Time window for signals
  double m_tStart{0.};
  double m_tStep{10.};
  std::size_t m_nTimeBins{200};
  // Number of events the signals are normalised by. Incremented by
  // NewSignal and read by every signal getter; the functions adding a signal
  // count a single event if the user did not - and they are called from the
  // worker threads of the transport classes. Hence atomic.
  std::atomic<std::size_t> m_nEvents{0};
  /// Count one event if none has been started yet.
  void CountOneEvent() {
    std::size_t expected = 0;
    m_nEvents.compare_exchange_strong(expected, 1);
  }

  // Keep track of the contributions of the individual charge carriers?
  bool m_storeCarrierSignals{true};

  bool m_delayedSignal{false};
  std::size_t m_nAvgDelayedSignal{0};

  // Transfer function
  std::function<double(double)> m_fTransfer;
  Shaper* m_shaper{nullptr};
  std::vector<std::pair<double, double> > m_fTransferTab;
  bool m_cacheTransferFunction{true};
  // Integral of the transfer function squared.
  double m_fTransferSq{-1.};
  // Integral of the derivative of the transfer function squared.
  double m_fTransferDerivativeSq{-1.};
  // FFT of the transfer function.
  std::vector<double> m_fTransferFFT;

  std::vector<std::pair<double, bool> > m_thresholdCrossings;
  double m_thresholdLevel{0.};

  // User bounding box
  double m_xMinUser{0.};
  double m_yMinUser{0.};
  double m_zMinUser{0.};
  double m_xMaxUser{0.};
  double m_yMaxUser{0.};
  double m_zMaxUser{0.};
  // Computed on demand by GetArea/IsInArea, which the transport classes
  // call from their worker threads; hence atomic, and guarded by a mutex of
  // its own (both SetArea overloads take m_mutex themselves).
  std::atomic<bool> m_hasUserArea{false};
  std::mutex m_areaMutex;

  // Prefer component-provided transport maps over the medium lookup.
  bool m_useTransportMaps{true};

  // Switch on/off debugging messages
  bool m_debug{false};

  // Return the current sensor size
  bool GetBoundingBox(double& xmin, double& ymin, double& zmin, double& xmax,
                      double& ymax, double& zmax);

  void FillSignal(Electrode& electrode, const double q,
                  const std::vector<double>& ts, const std::vector<double>& is,
                  const int navg, const bool delayed = false);
  void FillBin(Electrode& electrode, const std::size_t bin, const double signal,
               const bool electron, const bool delayed);
  /// Add the contributions of a drift line to a range of consecutive bins,
  /// taking the lock once instead of once per bin.
  void FillBins(Electrode& electrode, const std::size_t bin0,
                const std::vector<double>& signal, const bool electron,
                const bool delayed);
  /// The signal arrays of an electrode that are to be processed together
  /// (the total signal, and the individual contributions if they are kept).
  std::vector<std::vector<double>*> SignalArrays(Electrode& electrode);

  void AddWhiteNoise(Electrode& electrode, const double enc,
                     const bool poisson, const double q0, const double f2);
  void AddSeriesNoise(Electrode& electrode, const double enc,
                      const double f2d);
  bool AddNoise(Electrode& electrode, const double enc,
                const std::function<double(double)>& psd);
  /// Power spectral density corresponding to a given noise type.
  static std::function<double(double)> NoiseSpectrum(const NoiseType type);
  /// Convert the name of a noise spectrum to the corresponding enumeration.
  bool ToNoiseType(const std::string& type, NoiseType& noiseType) const;

  void IntegrateSignal(Electrode& electrode);
  void ConvoluteSignal(Electrode& electrode, const std::vector<double>& tab);
  bool ConvoluteSignalFFT();
  bool ConvoluteSignalFFT(const std::string& label);
  void ConvoluteSignalFFT(Electrode& electrode, const std::vector<double>& tab,
                          const std::size_t nn);
  double InterpolateTransferFunctionTable(const double t) const;
  void MakeTransferFunctionTable(std::vector<double>& tab);
  void FFT(std::vector<double>& data, const bool inverse, const int nn);
};

}  // namespace Garfield
#endif
