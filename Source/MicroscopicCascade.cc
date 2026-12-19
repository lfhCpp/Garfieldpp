#include "Garfield/MicroscopicCascade.hh"

#include <TMath.h>

#include "Garfield/MediumMagboltz.hh"
namespace Garfield {
namespace {
MediumMagboltz& prepareCascade(MediumMagboltz& m, bool trap) {
  m.EnableDeexcitation();
  if (trap)
    m.EnableRadiationTrapping();
  else
    m.DisableRadiationTrapping();
  return m;
}
}  // namespace
MicroscopicCascade::MicroscopicCascade(MediumMagboltz& m, bool trap)
    : gas(prepareCascade(m, trap), true) {
  if (m.m_deexcitations.empty() || !m.m_nPhotonTerms || m.m_cfGamma.empty())
    throw std::invalid_argument(
        "Missing Ar deexcitation or photon data. Check GARFIELD_INSTALL.");
  table.nStates = int(m.m_deexcitations.size());
  table.terms = int(m.m_nPhotonTerms);
  table.linear = m.nEnergyStepsGamma;
  table.bins = int(m.m_cfGamma.size());
  table.step = m.m_eStepGamma;
  table.logStep = m.m_lnStepGamma;
  table.maximum = m.m_eFinalGamma;
  table.split = m.m_eHighGamma;
  for (size_t i = 0; i < m.m_nTerms; ++i) {
    Shell s{};
    s.state = m.m_iDeexcitation[i];
    if (m.m_csType[i] % m.nCsTypes == ElectronCollisionTypeIonisation) {
      s.yield = m.m_yFluorescence[i];
      s.n[0] = m.m_nAuger1[i];
      s.n[1] = m.m_nAuger2[i];
      s.n[2] = m.m_nFluorescence[i];
      if (s.n[0]) s.energy[0] = m.m_eAuger1[i];
      if (s.n[1]) s.energy[1] = m.m_eAuger2[i];
      if (s.n[2]) s.energy[2] = m.m_eFluorescence[i];
    }
    shells.push_back(s);
  }
  for (auto& row : m.m_cfGamma) {
    if (int(row.size()) != table.terms)
      throw std::runtime_error("Invalid photon table");
    cdf.insert(cdf.end(), row.begin(), row.end());
  }
  for (int type : m.csTypeGamma)
    ion.push_back(type % m.nCsTypesGamma ==
                          ToInt(PhotonCollisionType::Ionisation)
                      ? m.m_ionPot[type / m.nCsTypesGamma]
                      : -1.);
  for (const auto& d : m.m_deexcitations) {
    State s{d.energy,
            d.rate,
            d.sDoppler,
            d.gPressure,
            d.width * m.m_nAbsWidths,
            d.width,
            m.m_csLineMax > 0. ? m.m_csLineMax * m.GetNumberDensity() *
                                     m.m_fraction[d.gas] * SpeedOfLight
                               : INFINITY,
            int(channels.size()),
            int(d.p.size()),
            -1};
    for (size_t j = 0; j < d.p.size(); ++j) {
      int dest = d.final.at(j), type = d.type.at(j);
      if (dest >= table.nStates || type < -1 || type > 1)
        throw std::runtime_error("Invalid transition");
      channels.push_back({d.p[j], dest, type});
    }
    if (trap && d.cf > 0. && s.window > 0.) {
      s.profile = int(profiles.size());
      for (int j = 0; j <= intervals; ++j) {
        double x = s.scale *
                   std::expm1(std::log1p(s.window / s.scale) * j / intervals);
        profiles.push_back(d.cf * TMath::Voigt(x, s.sigma, 2. * s.gamma));
      }
    }
    states.push_back(s);
  }
}
MicroscopicCascade::Table MicroscopicCascade::View() const {
  auto t = table;
  t.electrons = gas.View();
  t.states = states.data();
  t.channels = channels.data();
  t.shells = shells.data();
  t.profiles = profiles.data();
  t.cdf = cdf.data();
  t.ion = ion.data();
  return t;
}
void MicroscopicCascade::Check(const Tracks& seeds, CascadeOptions opt) {
  if (!std::isfinite(opt.end) || seeds.size() > opt.capacity || !opt.capacity ||
      opt.capacity > 100000000 || !opt.steps || opt.steps > 4096 ||
      !opt.maxTransitions)
    throw std::invalid_argument("Invalid cascade limits");
  for (auto& t : seeds) {
    auto& p = t.p;
    if (p.status || p.t > opt.end ||
        !std::isfinite(p.t + p.pos.x + p.pos.y + p.pos.z + p.energy) ||
        !(std::abs(p.dir.dot(p.dir) - 1.) < 1.e-7) || !(p.energy > 0.))
      throw std::invalid_argument("Invalid particle seed");
  }
}
void MicroscopicCascade::CheckError(unsigned c) {
  if (c == 1)
    throw std::overflow_error(
        "Cascade capacity exceeded; increase capacity or split primaries");
  if (c == 2) throw std::runtime_error("Cascade transition limit exceeded");
  if (c == 3)
    throw std::runtime_error("Photon outside energy table or invalid geometry");
  if (c)
    throw std::runtime_error(
        "Electron transport failed; check field, energy range and collision "
        "limit");
}
}  // namespace Garfield
