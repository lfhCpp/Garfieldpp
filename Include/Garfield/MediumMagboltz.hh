#ifndef G_MEDIUM_MAGBOLTZ_H
#define G_MEDIUM_MAGBOLTZ_H

#include <atomic>
#include <array>
#include <memory>
#include <shared_mutex>
#include <string>

#include "Garfield/MagboltzInterface.hh"
#include "Garfield/MediumGas.hh"

class TPad;

namespace Garfield {

/// Interface to %Magboltz (version 11).
///  - http://magboltz.web.cern.ch/magboltz/

class MediumMagboltz : public MediumGas {
  friend class MicroscopicBatch;
  friend class MicroscopicCascade;
 public:
  /// Default constructor.
  MediumMagboltz();
  /// Constructor.
  MediumMagboltz(const std::string& gas1, const double f1 = 1.,
                 const std::string& gas2 = "", const double f2 = 0.,
                 const std::string& gas3 = "", const double f3 = 0.,
                 const std::string& gas4 = "", const double f4 = 0.,
                 const std::string& gas5 = "", const double f5 = 0.,
                 const std::string& gas6 = "", const double f6 = 0.);
  /// Destructor
  virtual ~MediumMagboltz() = default;

  /// Set the highest electron energy to be included
  /// in the table of scattering rates.
  /** The table of collision rates is built for the density of the gas, so
    * changing the temperature or the pressure invalidates it. */
  void SetTemperature(const double t) override {
    MediumGas::SetTemperature(t);
    m_collisionTableDirty.store(true, std::memory_order_release);
  }
  void SetPressure(const double p) override {
    MediumGas::SetPressure(p);
    m_collisionTableDirty.store(true, std::memory_order_release);
  }

  bool SetMaxElectronEnergy(const double e);
  /// Get the highest electron energy in the table of scattering rates.
  double GetMaxElectronEnergy() const { return m_eMax; }

  /// Set the highest photon energy to be included
  /// in the table of scattering rates.
  bool SetMaxPhotonEnergy(const double e);
  /// Get the highest photon energy in the table of scattering rates.
  double GetMaxPhotonEnergy() const { return m_eFinalGamma; }

  /// Switch on/off anisotropic scattering (enabled by default)
  void EnableAnisotropicScattering(const bool on = true) {
    m_useAnisotropic = on;
    m_isChanged = true;
  }

  /// Sample the secondary electron energy according to the Opal-Beaty model.
  void SetSplittingFunctionOpalBeaty();
  /// Sample the secondary electron energy according to the Green-Sawada model.
  void SetSplittingFunctionGreenSawada();
  /// Sample the secondary electron energy from a flat distribution.
  void SetSplittingFunctionFlat();

  /// Switch on (microscopic) de-excitation handling.
  void EnableDeexcitation();
  /// Switch off (microscopic) de-excitation handling.
  void DisableDeexcitation() { m_useDeexcitation = false; }
  /// Switch on discrete photoabsorption levels.
  void EnableRadiationTrapping();
  /// Switch off discrete photoabsorption levels.
  void DisableRadiationTrapping() { m_useRadTrap = false; }
  /// Set the number of emission line widths within which to apply
  /// absorption by discrete lines.
  void SetLineWidth(const double n) { m_nAbsWidths = n; }

  /** Impose an upper limit on the cross-section for photon absorption by
    * the discrete excitation lines (default: no limit).
    *
    * At the centre of a resonance line the absorption cross-section exceeds
    * the continuum photoabsorption cross-section by four orders of
    * magnitude or more, and a resonance photon is re-absorbed and re-emitted
    * a large number of times before it escapes. Capping the cross-section
    * makes the photons escape more easily and cuts down the number of
    * re-absorptions to be simulated.
    * \param cs upper limit [cm2] on the cross-section per atom of the gas
    *        the line belongs to. The limit applies to the total (continuum
    *        plus lines) collision rate.
    *
    * \remark This is a crude approximation and it is switched off by
    * default. A cap that is constant in terms of cross-section corresponds
    * to a collision rate proportional to the gas density, which the
    * absorption at the centre of a resonance line is not, so the shape of
    * the line and the dependence of the absorption on the pressure are
    * both distorted. The value used in earlier versions of this class
    * (applied unconditionally) was the gas-kinetic cross-section of Ar,
    * pi * (71 pm)^2 = 1.58e-16 cm2. */
  void SetMaxLineAbsorptionCrossSection(const double cs);
  /// Do not impose a limit on the discrete line absorption cross-section.
  void UnsetMaxLineAbsorptionCrossSection() { m_csLineMax = -1.; }
  /// Retrieve the limit on the discrete line absorption cross-section
  /// (negative if no limit is applied).
  double GetMaxLineAbsorptionCrossSection() const { return m_csLineMax; }

  bool EnablePenningTransfer() override;
  bool EnablePenningTransfer(const double r, const double lambda) override;
  bool EnablePenningTransfer(const double r, const double lambda,
                             std::string gasname) override;
  void DisablePenningTransfer() override;
  bool DisablePenningTransfer(std::string gasname) override;

  /// Write the gas cross-section table to a file during the initialisation.
  void EnableCrossSectionOutput(const bool on = true) { m_useCsOutput = on; }

  /// Multiply all excitation cross-sections by a uniform scaling factor.
  void SetExcitationScaling(const double r, std::string gasname);

  /// Initialise the table of scattering rates (called internally when a
  /// collision rate is requested and the gas mixture or other parameters
  /// have changed).
  bool Initialise(const bool verbose = false) override;

  void PrintGas() override;

  double GetElectronNullCollisionRate(const int band) override;
  /// Get the (real) collision rate [ns-1] at a given electron energy e [eV].
  double GetElectronCollisionRate(const double e, const int band) override;
  /// Get the collision rate [ns-1] for a specific level.
  double GetElectronCollisionRate(const double e, const std::size_t level,
                                  const int band);
  /// Sample the collision type.
  bool ElectronCollision(const double e, int& type, int& level, double& e1,
                         double& dx, double& dy, double& dz,
                         std::vector<Secondary>& secondaries,
                         int& band) override;
  void ComputeDeexcitation(int iLevel, int& fLevel,
                           std::vector<Secondary>& secondaries);

  double GetPhotonCollisionRate(const double e) override;
  bool PhotonCollision(const double e, int& type, int& level, double& e1,
                       double& ctheta,
                       std::vector<Secondary>& secondaries) override;

  /// Reset the collision counters.
  void ResetCollisionCounters();
  /// Get the total number of electron collisions.
  std::size_t GetNumberOfElectronCollisions() const;
  /// Get the number of collisions broken down by cross-section type.
  std::size_t GetNumberOfElectronCollisions(std::size_t& nElastic,
                                            std::size_t& nIonising,
                                            std::size_t& nAttachment,
                                            std::size_t& nInelastic,
                                            std::size_t& nExcitation,
                                            std::size_t& nSuperelastic) const;
  /// Get the number of cross-section terms.
  std::size_t GetNumberOfLevels();
  /// Get detailed information about a given cross-section term i.
  bool GetLevel(const std::size_t i, int& ngas, int& type, std::string& descr,
                double& e);
  /// Get the Penning transfer probability and distance of a specific level.
  bool GetPenningTransfer(const std::size_t i, double& r, double& lambda);
  // Do not hide the getter that takes the name of a component.
  using MediumGas::GetPenningTransfer;

  /// Get the number of collisions for a specific cross-section term.
  std::size_t GetNumberOfElectronCollisions(const std::size_t level) const;

  /// Get the number of Penning transfers that occured since the last reset.
  std::size_t GetNumberOfPenningTransfers() const;

  /// Get the total number of photon collisions.
  std::size_t GetNumberOfPhotonCollisions() const;
  /** Get number of photon collisions by collision type.
    * \remark This overload does not report absorption by a discrete
    * excitation line; use the four-argument version instead. */
  std::size_t GetNumberOfPhotonCollisions(std::size_t& nElastic,
                                          std::size_t& nIonising,
                                          std::size_t& nInelastic) const;
  /// Get number of photon collisions by collision type, including
  /// absorption by discrete excitation lines (radiation trapping).
  std::size_t GetNumberOfPhotonCollisions(std::size_t& nElastic,
                                          std::size_t& nIonising,
                                          std::size_t& nInelastic,
                                          std::size_t& nExcitation) const;

  /// Take the thermal motion of the gas at the selected temperature
  /// into account in the calculations done by Magboltz.
  /// By the default, this feature is off (static gas at 0 K).
  void EnableThermalMotion(const bool on = true) { m_useGasMotion = on; }
  /// Let Magboltz determine the upper energy limit (this is the default)
  /// or use the energy limit specified using SetMaxElectronEnergy).
  void EnableAutoEnergyLimit(const bool on = true) { m_autoEnergyLimit = on; }

  /** Run Magboltz for a given electric field, magnetic field and angle.
    * \param[in] e electric field
    * \param[in] b magnetic field
    * \param[in] btheta angle between electric and magnetic field
    * \param[in] ncoll number of collisions (in multiples of 10<sup>7</sup>)
                 to be simulated
    * \param[in] verbose verbosity flag
    * \param[out] vx,vy,vz drift velocity vector
    * \param[out] wv, wr flux and bulk drift velocity
    * \param[out] dl,dt diffusion cofficients
    * \param[out] alpha Townsend cofficient
    * \param[out] eta attachment cofficient
    * \param[out] riontof TOF ionisation rate
    * \param[out] ratttof TOF attachment rate
    * \param[out] lor Lorentz angle
    * \param[out] vxerr,vyerr,vzerr errors on drift velocity
    * \param[out] wverr, wrerr errors on TOF drifts
    * \param[out] dlerr,dterr errors on diffusion coefficients
    * \param[out] alphaerr,etaerr errors on Townsend/attachment coefficients
    * \param[out] riontoferr, ratttoferr errors on TOF rates
    * \param[out] lorerr error on Lorentz angle
    * \param[out] alphatof effective Townsend coefficient \f$(\alpha - \eta)\f$
    *             calculated using time-of-flight method
    * \param[out] difftens components of the diffusion tensor (zz, xx, yy, xz,
    yz, xy)
    */
  void RunMagboltz(const double e, const double b, const double btheta,
                   const int ncoll, bool verbose, double& vx, double& vy,
                   double& vz, double& wv, double& wr, double& dl, double& dt,
                   double& alpha, double& eta, double& riontof, double& ratttof,
                   double& lor, double& vxerr, double& vyerr, double& vzerr,
                   double& wverr, double& wrerr, double& dlerr, double& dterr,
                   double& alphaerr, double& etaerr, double& riontoferr,
                   double& ratttoferr, double& lorerr, double& alphatof,
                   std::array<double, 6>& difftens);

  /// Generate a new gas table (can later be saved to file) by running
  /// Magboltz for all electric fields, magnetic fields, and
  /// angles in the currently set grid.
  void GenerateGasTable(const int numCollisions = 10,
                        const bool verbose = true);

  void PlotElectronCrossSections(const std::size_t i, TPad* pad);
  void PlotElectronCollisionRates(TPad* pad);
  void PlotElectronInverseMeanFreePath(TPad* pad);

  static int GetGasNumberMagboltz(const std::string& input);
  double CreateGPUTransferObject(MediumGPU*& med_gpu) override;

 private:
  static constexpr int nEnergyStepsLog{1000};
  static constexpr int nEnergyStepsGamma{5000};
  static constexpr int nEnergyStepsGammaLog{1000};
  static constexpr int nCsTypes{7};

  static constexpr int nCsTypesGamma{4};

  static const int DxcTypeRad;
  static const int DxcTypeCollIon;
  static const int DxcTypeCollNonIon;

  /// True while collision/photon tables need rebuilding.
  std::atomic<bool> m_collisionTableDirty{true};

  /// Shared mutex for thread-safe access (read/write lock).
  mutable std::shared_mutex m_mutex;

  /// Simulate thermal motion of the gas or not (when running Magboltz).
  bool m_useGasMotion{false};
  /// Automatic calculation of the energy limit by Magboltz or not.
  bool m_autoEnergyLimit{true};

  /// Max. electron energy in the collision rate tables.
  double m_eMax{0.};
  /// Energy spacing in the linear part of the collision rate tables.
  double m_eStep{0.};
  /// Inverse energy spacing.
  double m_eStepInv{0.};
  double m_eHigh{0.};
  double m_eHighLog{0.};
  double m_lnStep{0.};

  /// Flag enabling/disabling output of cross-section table to file
  bool m_useCsOutput{false};
  /// Number of different cross-section types in the current gas mixture
  std::size_t m_nTerms{0};

  /// Mass
  std::array<double, m_nMaxGases> m_mgas;
  /// Recoil energy parameter
  std::array<double, m_nMaxGases> m_rgas;
  std::array<double, m_nMaxGases> m_s2;
  /// Opal-Beaty-Peterson splitting parameter [eV]
  std::array<double, Magboltz::nMaxLevels> m_wOpalBeaty;
  /// Green-Sawada splitting parameters [eV]
  /// (&Gamma;s, &Gamma;b, Ts, Ta, Tb).
  std::array<std::array<double, 5>, m_nMaxGases> m_parGreenSawada;
  std::array<bool, m_nMaxGases> m_hasGreenSawada;
  /// Sample secondary electron energies using Opal-Beaty parameterisation
  bool m_useOpalBeaty{true};
  /// Sample secondary electron energies using Green-Sawada parameterisation
  bool m_useGreenSawada{false};

  /// Energy loss
  std::array<double, Magboltz::nMaxLevels> m_energyLoss;
  /// Cross-section type
  std::array<int, Magboltz::nMaxLevels> m_csType;

  /// Fluorescence yield
  std::array<double, Magboltz::nMaxLevels> m_yFluorescence;
  /// Number of Auger electrons produced in a collision
  std::array<std::size_t, Magboltz::nMaxLevels> m_nAuger1;
  std::array<std::size_t, Magboltz::nMaxLevels> m_nAuger2;
  /// Energy imparted to Auger electrons
  std::array<double, Magboltz::nMaxLevels> m_eAuger1;
  std::array<double, Magboltz::nMaxLevels> m_eAuger2;
  std::array<std::size_t, Magboltz::nMaxLevels> m_nFluorescence;
  std::array<double, Magboltz::nMaxLevels> m_eFluorescence;

  // Parameters for calculation of scattering angles
  std::vector<std::vector<double> > m_scatPar;
  std::vector<std::vector<double> > m_scatCut;
  std::vector<std::vector<double> > m_scatParLog;
  std::vector<std::vector<double> > m_scatCutLog;
  std::array<int, Magboltz::nMaxLevels> m_scatModel;

  /// Level description
  std::vector<std::string> m_description;

  // Total collision frequency
  std::vector<double> m_cfTot;
  std::vector<double> m_cfTotLog;
  // Collision frequencies
  std::vector<std::vector<double> > m_cf;
  std::vector<std::vector<double> > m_cfLog;

  bool m_useAnisotropic{true};
  /// Null-collision frequency
  double m_cfNull{0.};

  /// Collision counters, one shard per hardware thread, threads
  /// beyond m_nShards share a shard. Always 2^n for easy masking.
  std::size_t m_nShards{1};
  struct alignas(64) CounterShard {
    /// 0: elastic, 1: ionisation, 2: attachment, 3: inelastic,
    /// 4: excitation, 5: super-elastic
    std::array<std::atomic<std::size_t>, nCsTypes> collisions;
    std::atomic<std::size_t> penning;
    /// 0: elastic, 1: ionisation, 2: inelastic, 3: excitation
    std::array<std::atomic<std::size_t>, nCsTypesGamma> photon;
  };
  std::unique_ptr<CounterShard[]> m_counters;
  /// Number of collisions for each cross-section term, one row of
  /// m_counterStride entries per shard.
  std::vector<std::atomic<std::size_t>> m_nCollisionsDetailed;
  static constexpr std::size_t nCounterPad{64 / sizeof(std::size_t)};
  std::size_t m_counterStride{0};

  // Penning transfer
  /// Penning transfer probability (by level)
  std::array<double, Magboltz::nMaxLevels> m_rPenning;
  /// Mean distance of Penning ionisation (by level)
  std::array<double, Magboltz::nMaxLevels> m_lambdaPenning;

  // Deexcitation
  /// Flag enabling/disabling detailed simulation of de-excitation process
  bool m_useDeexcitation{false};
  /// Flag enabling/disable radiation trapping
  /// (absorption of photons discrete excitation lines)
  bool m_useRadTrap{true};

  struct Deexcitation {
    // Gas component
    int gas{0};
    // Associated cross-section term
    int level{0};
    // Level description
    std::string label;
    // Energy
    double energy{0.};
    // Branching ratios
    std::vector<double> p;
    // Final levels
    std::vector<int> final;
    // Type of transition
    std::vector<int> type;
    // Oscillator strength
    double osc{0.};
    // Total decay rate
    double rate{0.};
    // Doppler broadening
    double sDoppler{0.};
    // Pressure broadening
    double gPressure{0.};
    // Effective width
    double width{0.};
    // Integrated absorption collision rate
    double cf{0.};
  };
  std::vector<Deexcitation> m_deexcitations;
  // Mapping between deexcitations and cross-section terms.
  std::array<int, Magboltz::nMaxLevels> m_iDeexcitation;
  /** Number of line widths within which to consider absorption by a
    * discrete line. The same window is used when sampling the energy of a
    * photon emitted in a radiative de-excitation: outside of it the photon
    * would not be absorbed by the line anyway, and the Lorentzian tails of
    * the Voigt profile are unbounded. */
  double m_nAbsWidths{1000.};
  /// Optional upper limit [cm2] on the discrete line absorption
  /// cross-section (negative: no limit).
  double m_csLineMax{-1.};

  /// Ionisation potentials of each component
  std::array<double, m_nMaxGases> m_ionPot;
  /// Minimum ionisation potential
  double m_minIonPot{-1.};

  // Scaling factor for excitation cross-sections
  std::array<double, m_nMaxGases> m_scaleExc;

  // Energy grid of the photon collision rates table: linear up to
  // min(m_eFinalGamma, m_eHighGamma), logarithmic above. Same structure as
  // the electron table, and for the same reason - see ExtendedRange in
  // MediumMagboltz.cc.
  double m_eFinalGamma{0.};
  // Upper end of the linear part (declared before the step sizes, which
  // are derived from it in the constructor).
  double m_eHighGamma{100.};
  // Energy spacing of the linear part.
  double m_eStepGamma{0.};
  // Logarithm of the growth factor of the logarithmic part.
  double m_lnStepGamma{0.};
  // Number of photon collision cross-section terms
  std::size_t m_nPhotonTerms{0};
  // Total photon collision frequencies
  std::vector<double> m_cfTotGamma;
  // Photon collision frequencies
  std::vector<std::vector<double> > m_cfGamma;
  std::vector<int> csTypeGamma;

  bool Update(const bool verbose = false);
  bool Mixer(const bool verbose = false);
  void SetupGreenSawada();

  void GetExcitationIonisationLevels();

  /// Set up the de-excitation channels. Returns false if the table could not
  /// be set up; in that case it must not be used (the branching ratios are
  /// only normalised on success).
  bool ComputeDeexcitationTable(const bool verbose);
  void AddPenningDeexcitation(Deexcitation& dxc, const double rate,
                              const double pPenning) {
    dxc.p.push_back(rate * (1. - pPenning));
    dxc.type.push_back(DxcTypeCollNonIon);
    dxc.final.push_back(-1);
    if (pPenning > 0.) {
      dxc.p.push_back(rate * pPenning);
      dxc.type.push_back(DxcTypeCollIon);
      dxc.final.push_back(-1);
    }
  }
  double RateConstantWK(const double energy, const double osc,
                        const double pacs, const int igas1,
                        const int igas2) const;
  double RateConstantHardSphere(const double r1, const double r2,
                                const int igas1, const int igas2) const;
  void ComputeDeexcitationInternal(int iLevel, int& fLevel,
                                   std::vector<Secondary>& secondaries);
  /// Collision rate [ns-1] for absorption of a photon of energy e by a
  /// discrete line, taking the optional cross-section limit into account.
  /// \param cfOth collision rate accumulated so far (continuum and the
  ///        lines already considered), to which the limit also applies.
  double LineCollisionRate(const Deexcitation& dxc, const double e,
                           const double cfOth) const;
  /// Sample the photon collision type. To be called with the tables up to
  /// date and the (shared) lock held.
  bool SampleFinalStateGamma(const double e, int& type, int& level, double& e1,
                             double& ctheta,
                             std::vector<Secondary>& secondaries);
  bool ComputePhotonCollisionTable(const bool verbose);
  /// Number of bins of the photon collision rates table.
  int NumberOfPhotonBins() const;
  /// Index of the bin a photon energy falls in.
  int PhotonBin(const double e) const;
  /// Energy at which the rates of a bin are tabulated (its centre).
  double PhotonBinEnergy(const int j) const;
};
}  // namespace Garfield
#endif
