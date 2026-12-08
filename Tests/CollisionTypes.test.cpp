/// Pin the numerical values of the collision types and status codes.
///
/// The values are part of the interface: they are passed to and from the
/// user through `int` arguments, and user code compares against the
/// literals — Examples/Electroluminescence/userHandle.C and the user guide
/// both contain `if (type != 4) return;`. Reordering an enumerator would
/// therefore silently change the meaning of existing user code.
///
/// Each value is checked against its literal and not against the
/// enumeration it is derived from, which would be tautological.
/// Everything here is a compile-time check; the program only has to build.

#include <cstddef>
#include <type_traits>

#include "Assert.hh"
#include "Garfield/GarfieldConstants.hh"

using namespace Garfield;

// --- Electron collision types, gas phase --------------------------------
static_assert(ElectronCollisionTypeElastic == 0, "");
static_assert(ElectronCollisionTypeIonisation == 1, "");
static_assert(ElectronCollisionTypeAttachment == 2, "");
static_assert(ElectronCollisionTypeInelastic == 3, "");
static_assert(ElectronCollisionTypeExcitation == 4, "");
static_assert(ElectronCollisionTypeSuperelastic == 5, "");
static_assert(ElectronCollisionTypeVirtual == 6, "");

// --- Electron collision types, semiconductors ---------------------------
// No int equivalents; the values still matter because MediumSilicon stores
// them in Band::scatType.
static_assert(ToInt(ElectronCollisionType::AcousticPhonon) == 10, "");
static_assert(ToInt(ElectronCollisionType::OpticalPhonon) == 11, "");
static_assert(ToInt(ElectronCollisionType::IntervalleyG) == 12, "");
static_assert(ToInt(ElectronCollisionType::IntervalleyF) == 13, "");
static_assert(ToInt(ElectronCollisionType::InterbandXL) == 14, "");
static_assert(ToInt(ElectronCollisionType::InterbandXG) == 15, "");
static_assert(ToInt(ElectronCollisionType::InterbandLG) == 16, "");
static_assert(ToInt(ElectronCollisionType::Impurity) == 17, "");

// --- Photon collision types ---------------------------------------------
// No int equivalents either, but the values are used as indices into
// MediumMagboltz::m_nPhotonCollisions and are packed into csTypeGamma.
static_assert(ToInt(PhotonCollisionType::Elastic) == 0, "");
static_assert(ToInt(PhotonCollisionType::Ionisation) == 1, "");
static_assert(ToInt(PhotonCollisionType::Inelastic) == 2, "");
static_assert(ToInt(PhotonCollisionType::Excitation) == 3, "");

// --- Status codes -------------------------------------------------------
static_assert(StatusAlive == 0, "");
static_assert(StatusLeftDriftArea == -1, "");
static_assert(StatusTooManySteps == -2, "");
static_assert(StatusCalculationAbandoned == -3, "");
static_assert(StatusPhotonAbsorbed == -4, "");
static_assert(StatusLeftDriftMedium == -5, "");
static_assert(StatusAttached == -7, "");
static_assert(StatusSharpKink == -8, "");
static_assert(StatusRecombined == -9, "");
static_assert(StatusHitPlane == -11, "");
static_assert(StatusBelowTransportCut == -16, "");
static_assert(StatusOutsideTimeWindow == -17, "");

// --- Status codes must be distinct --------------------------------------
// A photon absorbed in the gas used to be reported as -2, which is
// StatusTooManySteps.
constexpr int kStatus[] = {StatusAlive,
                           StatusLeftDriftArea,
                           StatusTooManySteps,
                           StatusCalculationAbandoned,
                           StatusPhotonAbsorbed,
                           StatusLeftDriftMedium,
                           StatusAttached,
                           StatusSharpKink,
                           StatusRecombined,
                           StatusHitPlane,
                           StatusBelowTransportCut,
                           StatusOutsideTimeWindow};

constexpr bool AllDistinct(const int* v, const std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      if (v[i] == v[j]) return false;
    }
  }
  return true;
}
static_assert(AllDistinct(kStatus, sizeof(kStatus) / sizeof(kStatus[0])), "");

// --- The three vocabularies are distinct types --------------------------
// Note that the numbers do overlap: PhotonCollisionType::Excitation is 3
// while ElectronCollisionType::Excitation is 4, so mixing them up used to be
// a silent error.
static_assert(!std::is_same<ElectronCollisionType, PhotonCollisionType>::value,
              "");
static_assert(!std::is_same<ElectronCollisionType, DriftStatus>::value, "");
static_assert(!std::is_same<PhotonCollisionType, DriftStatus>::value, "");
static_assert(!std::is_convertible<ElectronCollisionType, int>::value,
              "the enumerations must be scoped");
static_assert(!std::is_convertible<PhotonCollisionType, int>::value, "");
static_assert(!std::is_convertible<DriftStatus, int>::value, "");

// --- Gas-phase types must fit the per-gas packing -----------------------
// MediumMagboltz packs the gas index and the collision type into a single
// int as igas * nCsTypes + type, with nCsTypes = 7; the semiconductor types
// would corrupt the gas index if they were ever used there.
static_assert(ElectronCollisionTypeVirtual < 7,
              "gas-phase collision types must fit in nCsTypes");
static_assert(ToInt(ElectronCollisionType::AcousticPhonon) >= 7,
              "semiconductor collision types must not overlap the gas-phase "
              "ones");
// Same for the photon types, packed as igas * nCsTypesGamma + type with
// nCsTypesGamma = 4.
static_assert(ToInt(PhotonCollisionType::Excitation) < 4,
              "photon collision types must fit in nCsTypesGamma");

int main() {
  // Everything of interest is checked at compile time.
  return TEST_SUMMARY("CollisionTypes.test");
}
