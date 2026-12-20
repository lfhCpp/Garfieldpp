#include <climits>
#include <utility>

#include "Garfield/DeviceMemory.hh"
#include "SharedDriftView.hh"

namespace Garfield {
#ifndef USEGPU
bool GetDeviceMemory(size_t&, size_t&) { return false; }
#endif
namespace {
using View = BatchDetail::FrozenView;
View host(const MirrorMesh& m, const std::vector<double>& bias,
          const std::vector<double>& delta) {
  return {m.nodes.data(),      m.tet.data(),       m.tree.data(),
          m.map.data(),        bias.data(),        delta.data(),
          int(m.nodes.size()), int(m.tree.size()), int(m.tet.size()),
          m.geometry};
}
void check(bool ok) {
  if (!ok) throw std::invalid_argument("Invalid mirror mesh or field");
}
void validate(const MirrorGeometry& g) {
  check(g.columns > 0 && (g.layers == 1 || g.layers == 2) && g.pitch > 0. &&
        g.zMin < g.zMax && std::isfinite(g.xMax) &&
        std::abs(g.xMax - g.columns * g.pitch) < 1.e-10 * g.pitch &&
        g.seamInset >= 0. && 2 * g.seamInset < g.pitch &&
        g.surfaceTolerance >= 0. && g.wireTolerance >= 0.);
  check(
      g.wireRadius >= 0. &&
      (g.wireRadius == 0. ||
       (g.wirePitch > 2 * g.wireRadius && g.xMax / g.wirePitch < INT_MAX - 1 &&
        std::abs(g.xMax / g.wirePitch - std::round(g.xMax / g.wirePitch)) <
            1.e-8)));
}
}  // namespace
SharedCellDrift::SharedCellDrift(MediumMagboltz& gas, MirrorMesh mesh,
                                 Mode mode)
    : m_mesh(std::move(mesh)) {
  const auto& m = m_mesh;
  const auto& g = m.geometry;
  validate(g);
  check(!m.nodes.empty() && !m.tree.empty() && !m.tet.empty() &&
        m.tree.size() <= INT_MAX && m.tet.size() <= INT_MAX &&
        m.map.size() <= INT_MAX && m.nodes.size() <= INT_MAX &&
        m.map.size() == m.nodes.size() * g.columns * g.layers);
  for (int id : m.map) {
    check(id >= -1);
    if (id >= 0) m_size = std::max(m_size, size_t(id) + 1);
  }
  for (const auto& t : m.tet) {
    for (int id : t.node) check(id >= 0 && size_t(id) < m.nodes.size());
    for (int id : t.nb)
      check(id == -1 || (id >= 0 && size_t(id) < m.tet.size()));
  }
  for (size_t i = 0; i < m.tree.size(); ++i) {
    const auto& b = m.tree[i];
    check(b.skip > int(i) && size_t(b.skip) <= m.tree.size() &&
          (b.element == -1 ||
           (b.element >= 0 && size_t(b.element) < m.tet.size())));
  }
  if (mode == Mode::Cascade)
    m_cascade = std::make_unique<MicroscopicCascade>(gas);
  else
    m_primary = std::make_unique<MicroscopicBatch>(gas);
}
SharedCellDrift::~SharedCellDrift() = default;
void SharedCellDrift::SetUseCuda(bool on) {
  if (!on) {
    m_gpu.reset();
    return;
  }
#ifdef USEGPU
  if (m_gpu) return;
  auto gpu =
      BatchDetail::MakeSharedDevice(m_mesh, m_primary.get(), m_cascade.get());
  if (m_ready) gpu->UpdateField(m_bias, m_delta);
  m_gpu = std::move(gpu);
#else
  throw std::runtime_error("Garfield++ was built without CUDA");
#endif
}
void SharedCellDrift::UpdateField(const std::vector<double>& b,
                                  const std::vector<double>& d) {
  check(b.size() == m_mesh.nodes.size() && d.size() == m_size);
  m_ready = false;
  m_bias = b;
  m_delta = d;
  if (m_gpu) m_gpu->UpdateField(b, d);
  m_ready = true;
}
void SharedCellDrift::CheckReady() const {
  if (!m_ready) throw std::logic_error("Call UpdateField before transport");
}
void SharedCellDrift::DriftElectrons(std::vector<Electron>& v, double end,
                                     unsigned steps) {
  CheckReady();
  if (!m_primary) throw std::logic_error("Primary drift requires primary mode");
  if (m_gpu) return m_gpu->DriftElectrons(v, end, steps);
  m_primary->DriftElectronsBatch(v, host(m_mesh, m_bias, m_delta), end);
}
SharedCellDrift::Tracks SharedCellDrift::Transport(const Tracks& seeds,
                                                   CascadeOptions opt) {
  CheckReady();
  if (!m_cascade) throw std::logic_error("Transport requires cascade mode");
  if (m_gpu) return m_gpu->Transport(seeds, opt);
  return m_cascade->Transport(seeds, host(m_mesh, m_bias, m_delta), opt);
}
void SharedCellDrift::ElectricFields(std::vector<Vec>& points) {
  CheckReady();
  if (points.empty()) return;
  check(points.size() <= INT_MAX - 128);
  if (m_gpu) return m_gpu->ElectricFields(points);
  auto view = host(m_mesh, m_bias, m_delta);
  int last = -1;
  for (auto& p : points) {
    Vec e{};
    p = view(p, last, e) == 1 ? e : Vec{NAN, NAN, NAN};
  }
}
bool SharedCellDrift::InWire(const MirrorGeometry& g, double x, double z) {
  validate(g);
  View v{};
  v.geometry = g;
  return v.wire(x, z);
}
double SharedCellDrift::Distance(const MirrorGeometry& g, Vec p,
                                 Vec direction) {
  validate(g);
  View v{};
  v.geometry = g;
  return v.distance(p, direction);
}
}  // namespace Garfield
