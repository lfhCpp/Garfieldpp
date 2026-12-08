#include "Garfield/GeometryRoot.hh"

#include <TGeoBBox.h>
#include <TGeoNavigator.h>
#include <TGeoNode.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <thread>

#include "Garfield/Exceptions.hh"
#include "Garfield/Medium.hh"

namespace Garfield {

GeometryRoot::GeometryRoot() : Geometry("GeometryRoot") {}

void GeometryRoot::SetGeometry(TGeoManager* geoman) {
  if (!geoman) throw Exception("geoman can't be null");
  m_geoManager = geoman;
  m_materials.clear();
  // Navigation from multiple threads (e.g. the multi-threaded
  // avalanche transport) requires per-thread navigators.
  if (!m_geoManager->IsMultiThread()) {
    const unsigned int nHw = std::thread::hardware_concurrency();
    m_geoManager->SetMaxThreads(std::max(16u, 2 * nHw));
  }
}

void GeometryRoot::SetMedium(const std::size_t imat, Medium* medium) {
  if (!m_geoManager)
    throw Exception(
        (m_className + std::string("::SetMedium: ROOT geometry is not "
                                   "defined. Call SetGeometry first."))
            .c_str());
  if (!medium) throw Exception("medium can't be nullptr");
  TGeoMaterial* mat = m_geoManager->GetMaterial(imat);
  if (!mat)
    throw Exception("ROOT material " + std::to_string(imat) +
                    " does not exist");

  std::string name(mat->GetName());

  // Check if this material has already been associated with a medium.
  if (m_materials.count(name) > 0) {
    std::cout << m_className << "::SetMedium:\n"
              << "    Replacing existing association of material " << name
              << " with medium " << medium->GetName() << ".\n";
  }
  m_materials[name] = medium;

  // Check if material properties match
  const double rho1 = mat->GetDensity();
  const double rho2 = medium->GetMassDensity();
  std::cout << m_className << "::SetMedium:\n"
            << "    ROOT material: " << name << "\n"
            << "      Density: " << rho1 << " g / cm3\n"
            << "    Medium: " << medium->GetName() << "\n"
            << "      Density: " << rho2 << " g / cm3\n";
  if (rho1 > 0 && fabs(rho1 - rho2) / rho1 > 0.01) {
    std::cout << "    WARNING: Densities differ by > 1%.\n";
  }
}

void GeometryRoot::SetMedium(const std::string& name, Medium* medium) {
  if (!m_geoManager)
    throw Exception(
        (m_className + std::string("::SetMedium: ROOT geometry is not "
                                   "defined. Call SetGeometry first."))
            .c_str());
  if (!medium) throw Exception("medium can't be nullptr");

  const int imat = m_geoManager->GetMaterialIndex(name.c_str());
  if (imat < 0) throw Exception("ROOT material " + name + " does not exist");
  SetMedium(imat, medium);
}

TGeoNavigator* GeometryRoot::Navigator() const {
  TGeoNavigator* nav = m_geoManager->GetCurrentNavigator();
  if (!nav) nav = m_geoManager->AddNavigator();
  return nav;
}

Medium* GeometryRoot::CurrentMedium(TGeoNavigator* nav) const {
  if (nav->IsOutside()) return nullptr;
  TGeoNode* cnode = nav->GetCurrentNode();
  if (!cnode) return nullptr;
  const std::string name = cnode->GetMedium()->GetMaterial()->GetName();
  const auto it = m_materials.find(name);
  if (it == m_materials.end()) return nullptr;
  return it->second;
}

Medium* GeometryRoot::GetMedium(const double x, const double y, const double z,
                                const bool /*tesselated*/) const {
  if (!m_geoManager) return nullptr;
  TGeoNavigator* nav = Navigator();
  if (!nav) return nullptr;
  nav->FindNode(x, y, z);
  return CurrentMedium(nav);
}

std::size_t GeometryRoot::GetNumberOfMaterials() {
  if (!m_geoManager)
    throw Exception("ROOT geometry is not defined. Call SetGeometry first");
  return m_geoManager->GetListOfMaterials()->GetEntries();
}

TGeoMaterial* GeometryRoot::GetMaterial(const std::size_t i) {
  if (!m_geoManager)
    throw Exception("ROOT geometry is not defined. Call SetGeometry first");
  return m_geoManager->GetMaterial(i);
}

TGeoMaterial* GeometryRoot::GetMaterial(const char* name) {
  if (!m_geoManager)
    throw Exception("ROOT geometry is not defined. Call SetGeometry first");
  return m_geoManager->GetMaterial(name);
}

bool GeometryRoot::IsInside(const double x, const double y, const double z,
                            const bool /*tesselated*/) const {
  if (!m_geoManager)
    throw Exception("ROOT geometry is not defined. Call SetGeometry first");
  TGeoNavigator* nav = Navigator();
  if (!nav) return false;
  nav->FindNode(x, y, z);
  return !nav->IsOutside();
}

bool GeometryRoot::EnableInterfaceCrossings(const bool on) {
  if (on && !m_geoManager) {
    std::cerr << m_className << "::EnableInterfaceCrossings:\n"
              << "    ROOT geometry is not defined. "
              << "Call SetGeometry first.\n";
    return false;
  }
  m_useInterfaceCrossings = on;
  return true;
}

bool GeometryRoot::CrossedInterface(const double x0, const double y0,
                                    const double z0, const double x1,
                                    const double y1, const double z1,
                                    double& xc, double& yc,
                                    double& zc) const {
  if (!HasInterfaceCrossings()) return false;
  const double dx = x1 - x0, dy = y1 - y0, dz = z1 - z0;
  const double len = std::sqrt(dx * dx + dy * dy + dz * dz);
  if (!(len > 0.)) return false;
  TGeoNavigator* nav = Navigator();
  if (!nav) return false;
  // Propagate along the step from volume boundary to volume boundary
  // and stop at the first boundary where the ability to transport
  // charge carriers changes. Boundaries between volumes that are
  // both active (or both non-active) are skipped.
  nav->InitTrack(x0, y0, z0, dx / len, dy / len, dz / len);
  // Accept a small overshoot beyond the end point, so that a
  // boundary cannot fall in the gap between the acceptance windows
  // of two subsequent steps.
  const double lmax = len * (1. + 1.e-6);
  double s = 0.;
  constexpr std::size_t maxIter = 1000;
  for (std::size_t iter = 0; iter < maxIter; ++iter) {
    nav->FindNextBoundaryAndStep(lmax - s);
    s += nav->GetStep();
    if (!nav->IsOnBoundary() || s > lmax) return false;
    Medium* medium = CurrentMedium(nav);
    if (!medium || !medium->IsDriftable()) {
      const double t = std::min(s / len, 1.);
      xc = x0 + t * dx;
      yc = y0 + t * dy;
      zc = z0 + t * dz;
      return true;
    }
  }
  return false;
}

bool GeometryRoot::GetBoundingBox(double& xmin, double& ymin, double& zmin,
                                  double& xmax, double& ymax, double& zmax) {
  if (!m_geoManager)
    throw Exception("ROOT geometry is not defined. Call SetGeometry first");
  auto top = m_geoManager->GetTopVolume();
  if (!top) return false;
  if (!top->GetShape()) return false;
  TGeoBBox* box = (TGeoBBox*)m_geoManager->GetTopVolume()->GetShape();
  if (!box) return false;
  const double dx = box->GetDX();
  const double dy = box->GetDY();
  const double dz = box->GetDZ();
  const double ox = box->GetOrigin()[0];
  const double oy = box->GetOrigin()[1];
  const double oz = box->GetOrigin()[2];
  xmin = ox - dx;
  xmax = ox + dx;
  ymin = oy - dy;
  ymax = oy + dy;
  zmin = oz - dz;
  zmax = oz + dz;
  return true;
}

}  // namespace Garfield
