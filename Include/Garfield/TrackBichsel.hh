#ifndef G_TRACK_BICHSEL_H
#define G_TRACK_BICHSEL_H

#include <array>
#include <cstddef>
#include <vector>

#include "Garfield/Track.hh"

namespace Garfield {

class Sensor;
/// Generate tracks using differential cross-sections for silicon computed by
/// Hans Bichsel. References:
///   - H. Bichsel, Rev. Mod. Phys. 60 (1988), 663-699
///   - https://faculty.washington.edu/hbichsel/

class TrackBichsel : public Track {
 public:
  /// Electron ejected in an ionising collision, or emitted in the subsequent
  /// relaxation of the resulting hole. The energy is a kinetic energy [eV].
  /// The members mirror those of TrackHeed::Electron, so that the secondaries
  /// can be passed to TrackHeed::TransportDeltaElectron without repacking.
  struct Electron {
    double x{0.}, y{0.}, z{0.}, t{0.};
    double e{0.};
    double dx{0.}, dy{0.}, dz{0.};
  };

  /// Fluorescence photon emitted in the relaxation of an inner-shell hole.
  /// Mirrors TrackHeed::Photon, for use with TrackHeed::TransportPhoton.
  struct Photon {
    double x{0.}, y{0.}, z{0.}, t{0.};
    double e{0.};
    double dx{0.}, dy{0.}, dz{0.};
  };

  struct Cluster {
    double x, y, z, t;
    /// Energy transferred by the projectile [eV].
    double energy;
    /// Index of the subshell that was ionised (see the table in the
    /// implementation); negative if no subshell could be assigned.
    int shell{-1};
    /// Ejected and Auger electrons.
    std::vector<Electron> electrons;
    /// Fluorescence photons.
    std::vector<Photon> photons;
  };

  /// Default constructor
  TrackBichsel();
  /// Constructor
  explicit TrackBichsel(Sensor* sensor);
  explicit TrackBichsel(std::nullptr_t) = delete;
  /// Destructor
  virtual ~TrackBichsel() = default;

  bool NewTrack(const double x0, const double y0, const double z0,
                const double t0, const double dx0, const double dy0,
                const double dz0) override;
  const std::vector<Cluster>& GetClusters() const { return m_clusters; }

  double GetClusterDensity() override;
  double GetStoppingPower() override;

  /// Generate the electrons and photons of an ionising collision (default).
  /// Switching this off saves the sampling of the subshell and of the
  /// relaxation cascade if only the energy deposit is of interest.
  void EnableSecondaries(const bool on = true) { m_useSecondaries = on; }

  bool Initialise();
  bool ComputeCrossSection();

 private:
  constexpr static std::size_t NEnergyBins{1250};
  std::array<double, NEnergyBins + 1> m_E;

  /// Optical oscillator strength density.
  std::array<double, NEnergyBins> m_dfdE;
  /// Real part of the dielectric function.
  std::array<double, NEnergyBins> m_eps1;
  /// Imaginary part of the dielectric function.
  std::array<double, NEnergyBins> m_eps2;
  /// Integral over the generalised oscillator strength density.
  std::array<double, NEnergyBins> m_int;
  /// Lower limit of the integral over the GOS.
  std::array<double, NEnergyBins> m_k1;

  /// Normalised cumulative distribution of the energy transfer, tabulated on
  /// the energy grid m_E (entry j corresponds to m_E[j], as in Bichsel's own
  /// tables). Inverted at sampling time rather than pre-inverted on a grid of
  /// equal probability steps: the latter cannot resolve the high-energy tail,
  /// where a single step spans more than a decade in energy.
  std::vector<double> m_cdf;

  /// Maximum energy transfer [eV].
  double m_emax{0.};
  /// Square of the particle velocity, in units of c.
  double m_betaSq{0.};

  /// Sample an energy transfer [eV] from the cumulative distribution.
  double SampleEnergyTransfer() const;
  /// Sample the subshell ionised by an energy transfer of e [eV].
  /// Returns -1 if the transfer is below the lowest ionisation threshold.
  int SampleShell(const double e) const;
  /// Sample the polar angle [rad] of an electron ejected with kinetic
  /// energy e [eV], relative to the direction of the projectile.
  double SampleAngle(const double e) const;
  /// Fill in the products of the relaxation of a hole in the given subshell.
  void Relax(const int shell, std::vector<Electron>& electrons,
             std::vector<Photon>& photons) const;

  /// Whether to generate the secondaries of an ionising collision.
  bool m_useSecondaries{true};

  /// Density of silicon.
  double m_density{0.};
  /// Conversion from optical loss function to oscillator strength density.
  double m_conv{0.0092456};

  bool m_initialised{false};

  /// Inverse mean free path [cm-1].
  double m_imfp{0.};
  /// Stopping power [eV/cm].
  double m_dEdx{0.};

  /// Particle speed
  double m_speed{0.};

  std::vector<Cluster> m_clusters;
};
}  // namespace Garfield

#endif
