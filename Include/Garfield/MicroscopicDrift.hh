#pragma once
#include <memory>

#include "Garfield/MicroscopicBatch.hh"

namespace Garfield {
class ComponentComsol;
class MediumMagboltz;
namespace BatchDetail {
class DeviceDrift;
}

/// Independent primary electrons in one gas and a COMSOL field map.
/// The map and gas must outlive this object. Recreate it after remeshing,
/// changing the gas or changing periodicity. Bias and charge can change
/// between batches. Units are cm, eV and ns.
class MicroscopicDrift {
 public:
  using Electron = MicroscopicBatch::Electron;
  using Vec = MicroscopicBatch::Vec;
  MicroscopicDrift(MediumMagboltz& gas, ComponentComsol& field);
  ~MicroscopicDrift();
  /// CPU by default. CUDA requires a tet2 mesh and a CUDA-enabled library.
  void SetUseCuda(bool on = true);
  /// Seed independent streams starting at firstStream. The same stream IDs
  /// allow reproducible comparisons between two field configurations.
  std::vector<Electron> DriftElectrons(std::size_t count, Vec start,
                                       double energy, double end,
                                       std::uint64_t firstStream = 0);
  /// Drift user-supplied seeds in place up to the absolute time end.
  void DriftElectrons(std::vector<Electron>& electrons, double end);

 private:
  MediumMagboltz& m_gas;
  ComponentComsol& m_field;
  MicroscopicBatch m_tables;
  std::unique_ptr<BatchDetail::DeviceDrift> m_device;
};
}  // namespace Garfield
