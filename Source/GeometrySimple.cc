#include "Garfield/GeometrySimple.hh"

#include <algorithm>
#include <cmath>
#include <iostream>

#include "Garfield/Exceptions.hh"
#include "Garfield/Medium.hh"
#include "Garfield/Solid.hh"

namespace Garfield {

GeometrySimple::GeometrySimple() : Geometry("GeometrySimple") {}

void GeometrySimple::SetMedium(Medium* medium) {
  if (!medium) throw Exception("medium can't be nullptr");
  m_medium = medium;
}

void GeometrySimple::AddSolid(Solid* solid, Medium* medium) {
  // Make sure the solid and the medium are defined.
  if (!solid || !medium) throw Exception("Solid* or Medium* is nullptr");

  // Update the bounding box ranges
  double xmin, ymin, zmin;
  double xmax, ymax, zmax;
  if (!solid->GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax))
    throw Exception("Solid has no bounding box");

  if (m_hasBoundingBox) {
    m_bbMin[0] = std::min(m_bbMin[0], xmin);
    m_bbMin[1] = std::min(m_bbMin[1], ymin);
    m_bbMin[2] = std::min(m_bbMin[2], zmin);
    m_bbMax[0] = std::max(m_bbMax[0], xmax);
    m_bbMax[1] = std::max(m_bbMax[1], ymax);
    m_bbMax[2] = std::max(m_bbMax[2], zmax);
  } else {
    m_bbMin[0] = xmin;
    m_bbMin[1] = ymin;
    m_bbMin[2] = zmin;
    m_bbMax[0] = xmax;
    m_bbMax[1] = ymax;
    m_bbMax[2] = zmax;
    m_hasBoundingBox = true;
  }

  // Add the new solid to the list.
  m_solids.emplace_back(std::make_pair(solid, medium));
}

Solid* GeometrySimple::GetSolid(const double x, const double y, const double z,
                                const bool tesselated) const {
  for (const auto& solid : m_solids) {
    if (solid.first->IsInside(x, y, z, tesselated)) return solid.first;
  }
  return nullptr;
}

Medium* GeometrySimple::GetMedium(const double x, const double y,
                                  const double z, const bool tesselated) const {
  for (const auto& solid : m_solids) {
    if (solid.first->IsInside(x, y, z, tesselated)) {
      return solid.second;
    }
  }
  return m_medium;
}

Solid* GeometrySimple::GetSolid(const double x, const double y,
                                const double z, Medium*& medium,
                                const bool tesselated) const {
  for (const auto& solid : m_solids) {
    if (solid.first->IsInside(x, y, z, tesselated)) {
      medium = solid.second;
      return solid.first;
    }
  }
  // Not inside a solid: the medium is the one filling the rest of the
  // geometry, as GetMedium reports it.
  medium = m_medium;
  return nullptr;
}

Solid* GeometrySimple::GetSolid(const size_t i) const {
  if (i >= m_solids.size()) throw Exception("Index out of range");
  return m_solids[i].first;
}

Solid* GeometrySimple::GetSolid(const size_t i, Medium*& medium) const {
  if (i >= m_solids.size()) throw Exception("Index out of range");
  medium = m_solids[i].second;
  return m_solids[i].first;
}

void GeometrySimple::Clear() {
  m_solids.clear();
  m_medium = nullptr;
}

void GeometrySimple::PrintSolids() {
  std::cout << m_className << "::PrintSolids:\n";
  const auto nSolids = m_solids.size();
  if (nSolids == 1) {
    std::cout << "    1 solid\n";
  } else {
    std::cout << "    " << nSolids << " solids\n";
  }
  if (m_solids.empty()) return;
  std::cout << "      Index      Type    Medium\n";
  for (size_t i = 0; i < nSolids; ++i) {
    std::cout << "        " << i << "         ";
    if (m_solids[i].first->IsBox()) {
      std::cout << "box       ";
    } else if (m_solids[i].first->IsTube()) {
      std::cout << "tube      ";
    } else if (m_solids[i].first->IsSphere()) {
      std::cout << "sphere    ";
    } else if (m_solids[i].first->IsHole()) {
      std::cout << "hole      ";
    } else if (m_solids[i].first->IsRidge()) {
      std::cout << "ridge     ";
    } else if (m_solids[i].first->IsExtrusion()) {
      std::cout << "extrusion ";
    } else if (m_solids[i].first->IsWire()) {
      std::cout << "wire      ";
    } else {
      std::cout << "unknown  ";
    }
    if (m_solids[i].second) {
      std::cout << m_solids[i].second->GetName() << "\n";
    } else {
      std::cout << " ---\n";
    }
  }
}

bool GeometrySimple::IsInside(const double x, const double y, const double z,
                              const bool tesselated) const {
  if (!IsInBoundingBox(x, y, z)) return false;

  for (const auto& solid : m_solids) {
    if (solid.first->IsInside(x, y, z, tesselated)) return true;
  }
  return false;
}

bool GeometrySimple::IsInBoundingBox(const double x, const double y,
                                     const double z) const {
  if (!m_hasBoundingBox) {
    if (m_debug) {
      std::cerr << m_className << "::IsInBoundingBox:\n"
                << "    Bounding box is not defined.\n";
    }
    return true;
  }

  if (x >= m_bbMin[0] && x <= m_bbMax[0] && y >= m_bbMin[1] &&
      y <= m_bbMax[1] && z >= m_bbMin[2] && z <= m_bbMax[2])
    return true;
  return false;
}

bool GeometrySimple::EnableInterfaceCrossings(const bool on) {
  if (!on) {
    m_useInterfaceCrossings = false;
    return true;
  }
  m_interfacePanels.Clear();
  if (m_solids.empty()) {
    std::cerr << m_className << "::EnableInterfaceCrossings:\n"
              << "    Geometry is empty.\n";
    return false;
  }
  // Probe distance for classifying the two sides of a panel.
  double diag = 0.;
  for (std::size_t k = 0; k < 3; ++k) {
    diag += (m_bbMax[k] - m_bbMin[k]) * (m_bbMax[k] - m_bbMin[k]);
  }
  const double eps = std::max(1.e-7, 1.e-6 * sqrt(diag));
  // Classify against the tesselated shapes, consistent with the
  // panels (for curved solids, the analytic surface does not
  // coincide with the facets).
  auto driftable = [this](const double x, const double y, const double z) {
    Medium* medium = GetMedium(x, y, z, true);
    return medium && medium->IsDriftable();
  };
  // Collect the panels of all solids and triangulate them.
  InterfacePanels all;
  for (const auto& solid : m_solids) {
    std::vector<Panel> panels;
    if (!solid.first->SolidPanels(panels)) continue;
    for (const auto& panel : panels) {
      all.AddPolygon(panel.xv, panel.yv, panel.zv);
    }
  }
  // Keep the panels that separate an active from a non-active region
  // (probing the medium on either side of the centroid takes account
  // of overlapping solids).
  const std::size_t nAll = all.GetNumberOfPanels();
  for (std::size_t i = 0; i < nAll; ++i) {
    const auto& tri = all.GetPanel(i);
    std::array<double, 3> xm, e1, e2, nrm;
    for (std::size_t k = 0; k < 3; ++k) {
      xm[k] = (tri[0][k] + tri[1][k] + tri[2][k]) / 3.;
      e1[k] = tri[1][k] - tri[0][k];
      e2[k] = tri[2][k] - tri[0][k];
    }
    nrm[0] = e1[1] * e2[2] - e1[2] * e2[1];
    nrm[1] = e1[2] * e2[0] - e1[0] * e2[2];
    nrm[2] = e1[0] * e2[1] - e1[1] * e2[0];
    const double nmag = sqrt(nrm[0] * nrm[0] + nrm[1] * nrm[1] +
                             nrm[2] * nrm[2]);
    if (!(nmag > 0.)) continue;
    for (std::size_t k = 0; k < 3; ++k) nrm[k] *= eps / nmag;
    const bool drift0 = driftable(xm[0] + nrm[0], xm[1] + nrm[1],
                                  xm[2] + nrm[2]);
    const bool drift1 = driftable(xm[0] - nrm[0], xm[1] - nrm[1],
                                  xm[2] - nrm[2]);
    if (drift0 != drift1) m_interfacePanels.AddTriangle(tri);
  }
  const std::size_t nTri = m_interfacePanels.GetNumberOfPanels();
  std::cout << m_className << "::EnableInterfaceCrossings:\n    Found "
            << nTri << " interface panels.\n";
  m_useInterfaceCrossings = true;
  if (nTri == 0) return true;
  return m_interfacePanels.Initialise();
}

bool GeometrySimple::CrossedInterface(const double x0, const double y0,
                                      const double z0, const double x1,
                                      const double y1, const double z1,
                                      double& xc, double& yc,
                                      double& zc) const {
  if (!HasInterfaceCrossings()) return false;
  double tc = 0.;
  if (!m_interfacePanels.Crossed({x0, y0, z0}, {x1, y1, z1}, tc)) {
    return false;
  }
  xc = x0 + tc * (x1 - x0);
  yc = y0 + tc * (y1 - y0);
  zc = z0 + tc * (z1 - z0);
  return true;
}

}  // namespace Garfield
