#include "Garfield/MicroscopicBatch.hh"

#include <stdexcept>

#include "Garfield/MediumMagboltz.hh"
namespace Garfield {
MicroscopicBatch::MicroscopicBatch(MediumMagboltz& m)
    : MicroscopicBatch(m, false) {}
MicroscopicBatch::MicroscopicBatch(MediumMagboltz& m, bool detailed) {
  if (!m.Initialise(false) || m.m_useDeexcitation != detailed ||
      m.m_useGreenSawada || m.m_eMax > m.m_eHigh || !(m.m_cfNull > 0.) ||
      !m.m_nTerms)
    throw std::invalid_argument(
        "Use a linear Magboltz energy table (<=400 eV), Opal or uniform "
        "splitting and matching deexcitation mode");
  invStep = m.m_eStepInv;
  maximum = m.m_eMax;
  limit = m.m_cfNull;
  threshold = m.m_minIonPot;
  rates = m.m_cfTot;
  for (size_t j = 0; j < m.m_nTerms; ++j) {
    const int type = m.m_csType[j] % m.nCsTypes, g = m.m_csType[j] / m.nCsTypes;
    bool pen =
        !detailed && m.m_usePenning && type == ElectronCollisionTypeExcitation;
    levels.push_back(
        {type, m.m_useAnisotropic ? m.m_scatModel[j] : 0, m.m_energyLoss[j],
         m.m_rgas[g], m.m_s2[g],
         m.m_useOpalBeaty && type == ElectronCollisionTypeIonisation
             ? m.m_wOpalBeaty[j]
             : 0.,
         pen ? m.m_rPenning[j] : 0., pen ? m.m_lambdaPenning[j] : 0.});
  }
  auto flatten = [&](auto& to, const auto& from) {
    to.reserve(rates.size() * levels.size());
    for (size_t i = 0; i < rates.size(); ++i) {
      const auto& row = from.at(i);
      if (row.size() < levels.size())
        throw std::runtime_error("short gas table");
      to.insert(to.end(), row.begin(), row.begin() + levels.size());
    }
  };
  flatten(cdf, m.m_cf);
  flatten(cut, m.m_scatCut);
  flatten(par, m.m_scatPar);
}
}  // namespace Garfield
