
#ifndef G_GARFIELD_CONSTANTS_H
#define G_GARFIELD_CONSTANTS_H

namespace Garfield {

/// Type of a collision of an electron with the medium.
enum class ElectronCollisionType : int {
  Elastic = 0,
  Ionisation = 1,
  Attachment = 2,
  Inelastic = 3,
  Excitation = 4,
  Superelastic = 5,
  Virtual = 6,
  // Semiconductors.
  AcousticPhonon = 10,
  OpticalPhonon = 11,
  IntervalleyG = 12,
  IntervalleyF = 13,
  InterbandXL = 14,
  InterbandXG = 15,
  InterbandLG = 16,
  Impurity = 17
};

/// Type of a collision of a photon with the medium.
enum class PhotonCollisionType : int {
  Elastic = 0,
  Ionisation = 1,
  Inelastic = 2,
  Excitation = 3
};

/// Status of a drift line or of a particle that is no longer being
/// transported.
enum class DriftStatus : int {
  Alive = 0,
  LeftDriftArea = -1,
  TooManySteps = -2,
  CalculationAbandoned = -3,
  /// Photon absorbed in the gas.
  PhotonAbsorbed = -4,
  LeftDriftMedium = -5,
  Attached = -7,
  SharpKink = -8,
  Recombined = -9,
  HitPlane = -11,
  BelowTransportCut = -16,
  OutsideTimeWindow = -17
};

/// Numerical value of a collision type or status code.
/// Note that the numerical values are part of the interface: they are
/// passed to and from the user through `int` arguments.
///
/// \remark Do not use this in CUDA device code (`__device__` or
/// `__global__` functions), not even where a constant expression is
/// required, such as a case label: nvcc refuses to call a constexpr
/// `__host__` function from device code unless it is built with
/// `--expt-relaxed-constexpr`. Write `static_cast<int>(...)` there.
template <typename T>
constexpr int ToInt(const T value) {
  return static_cast<int>(value);
}

// Collision types.
// These are kept for backwards compatibility and are defined in terms of
// the enumerations above, so that there is only one place where the
// numerical values are set.
inline constexpr int ElectronCollisionTypeElastic =
    ToInt(ElectronCollisionType::Elastic);
inline constexpr int ElectronCollisionTypeIonisation =
    ToInt(ElectronCollisionType::Ionisation);
inline constexpr int ElectronCollisionTypeAttachment =
    ToInt(ElectronCollisionType::Attachment);
inline constexpr int ElectronCollisionTypeInelastic =
    ToInt(ElectronCollisionType::Inelastic);
inline constexpr int ElectronCollisionTypeExcitation =
    ToInt(ElectronCollisionType::Excitation);
inline constexpr int ElectronCollisionTypeSuperelastic =
    ToInt(ElectronCollisionType::Superelastic);
inline constexpr int ElectronCollisionTypeVirtual =
    ToInt(ElectronCollisionType::Virtual);

// The semiconductor collision types and the photon collision types have no
// int equivalents: unlike the ones above they do not appear in user code,
// so use the enumerations directly.

// Status codes for drift lines.
inline constexpr int StatusAlive = ToInt(DriftStatus::Alive);
inline constexpr int StatusLeftDriftArea = ToInt(DriftStatus::LeftDriftArea);
inline constexpr int StatusTooManySteps = ToInt(DriftStatus::TooManySteps);
inline constexpr int StatusCalculationAbandoned =
    ToInt(DriftStatus::CalculationAbandoned);
/// Status code of a photon absorbed in the gas.
inline constexpr int StatusPhotonAbsorbed = ToInt(DriftStatus::PhotonAbsorbed);
inline constexpr int StatusLeftDriftMedium =
    ToInt(DriftStatus::LeftDriftMedium);
inline constexpr int StatusAttached = ToInt(DriftStatus::Attached);
inline constexpr int StatusRecombined = ToInt(DriftStatus::Recombined);
inline constexpr int StatusSharpKink = ToInt(DriftStatus::SharpKink);
inline constexpr int StatusHitPlane = ToInt(DriftStatus::HitPlane);
inline constexpr int StatusBelowTransportCut =
    ToInt(DriftStatus::BelowTransportCut);
inline constexpr int StatusOutsideTimeWindow =
    ToInt(DriftStatus::OutsideTimeWindow);

/// Did the transport of a particle fail, as opposed to ending at a
/// physical end point (left the drift area or the medium, attached,
/// recombined, hit a wire or a plane, fell below the transport cut, ran
/// out of the time window)? A truncation the user asked for - an
/// avalanche size limit or a time window - is not a failure.
/// Note that a drift line consisting of a single point was never
/// transported at all (its starting point was not in a valid drift
/// region); its status says where that point is, not that it failed.
constexpr bool TransportFailed(const int status) {
  return status == StatusCalculationAbandoned ||
         status == StatusTooManySteps;
}

inline constexpr double Small = 1.e-20;

inline constexpr double BoundaryDistance = 1.e-8;

// Conversion from Tesla to internal magnetic field units
// compatible with cm and ns.
inline constexpr double Tesla2Internal = 1.e5;
}  // namespace Garfield

#endif
