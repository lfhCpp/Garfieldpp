#include "Garfield/MicroscopicDrift.hh"

#include <stdexcept>

#include "DeviceDrift.hh"
#include "Garfield/ComponentComsol.hh"
#include "Garfield/MediumMagboltz.hh"

namespace Garfield {
MicroscopicDrift::MicroscopicDrift(MediumMagboltz& gas, ComponentComsol& field)
    : m_gas(gas), m_field(field), m_tables(gas) {
  if (!field.IsReady())
    throw std::invalid_argument("Initialise the field before drift");
}
MicroscopicDrift::~MicroscopicDrift() = default;
void MicroscopicDrift::SetUseCuda(bool on) {
  if (!on) {
    m_device.reset();
    return;
  }
#ifdef USEGPU
  if (!m_device)
    m_device = BatchDetail::MakeDeviceDrift(m_gas, m_field, m_tables);
#else
  throw std::runtime_error("Garfield++ was built without CUDA");
#endif
}
std::vector<MicroscopicDrift::Electron> MicroscopicDrift::DriftElectrons(
    std::size_t count, Vec start, double energy, double end,
    std::uint64_t firstStream) {
  std::vector<Electron> electrons;
  electrons.reserve(count);
  for (std::size_t i = 0; i < count; ++i)
    electrons.push_back(MicroscopicBatch::Seed(start, energy, firstStream + i));
  DriftElectrons(electrons, end);
  return electrons;
}
void MicroscopicDrift::DriftElectrons(std::vector<Electron>& electrons,
                                      double end) {
  if (!std::isfinite(end)) throw std::invalid_argument("Invalid end time");
  if (m_device) return m_device->Run(electrons, end);
  auto field = [this](Vec p, int&, Vec& e) {
    int status;
    Medium* medium = nullptr;
    m_field.ElectricField(p.x, p.y, p.z, e.x, e.y, e.z, medium, status);
    if (status == -6 || status == -5) return 0;
    return !status && medium == &m_gas ? 1 : -1;
  };
  m_tables.DriftElectronsBatch(electrons, field, end);
}
}  // namespace Garfield
