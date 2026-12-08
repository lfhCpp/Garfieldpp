#include "Garfield/ViewFEMesh.hh"

#include <TGeoManager.h>
#include <TGeoShape.h>
#include <TGeoTessellated.h>
#include <TGeoVolume.h>
#include <TGraph.h>
#include <TH1F.h>
#include <TPolyLine.h>
#include <TPolyLine3D.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <vector>

#include "Garfield/Component.hh"
#include "Garfield/ComponentCST.hh"
#include "Garfield/Exceptions.hh"
#include "Garfield/ParticleTypes.hh"
#include "Garfield/Random.hh"
#include "Garfield/TGeoTet.hh"
#include "Garfield/ViewDrift.hh"

namespace {

std::vector<std::vector<size_t> > GetFacets(const std::vector<size_t>& nodes,
                                            const bool cst) {
  std::vector<std::vector<size_t> > facets;
  if (cst) {
    facets = {{{0, 1, 3, 2},
               {0, 1, 5, 4},
               {0, 2, 6, 4},
               {1, 3, 7, 5},
               {2, 3, 7, 6},
               {4, 5, 7, 6}}};
    for (auto& f : facets) {
      for (size_t j = 0; j < 4; ++j) f[j] = nodes[f[j]];
    }
  } else {
    // Tetrahedron.
    for (size_t j = 0; j < nodes.size(); ++j) {
      std::vector<size_t> f;
      for (size_t k = 0; k < nodes.size(); ++k) {
        if (k == j) continue;
        f.push_back(nodes[k]);
      }
      facets.push_back(std::move(f));
    }
  }
  for (auto& f : facets) {
    if (f.size() < 3) continue;
    // Start with the lowest node index.
    auto minNode = *std::min_element(std::begin(f), std::end(f));
    while (f[0] != minNode) {
      std::next_permutation(f.begin(), f.end());
    }
    if (f[1] > f.back()) {
      std::reverse(f.begin(), f.end());
      while (f[0] != minNode) {
        std::next_permutation(f.begin(), f.end());
      }
    }
  }
  return facets;
}

}  // namespace

namespace Garfield {

ViewFEMesh::ViewFEMesh() : ViewBase("ViewFEMesh") {}

ViewFEMesh::ViewFEMesh(Component* cmp) : ViewFEMesh() {
  if (!cmp) throw Exception("component can't be null");
  m_cmp = cmp;
}

ViewFEMesh::~ViewFEMesh() { Reset(); }

void ViewFEMesh::Reset() {
  // The TGeoManager and all the shapes, volumes, materials and media created
  // for the 3D display are owned and deleted by ROOT (they register themselves
  // on construction).
  m_volumes.clear();
  m_media.clear();
  m_geoManager = nullptr;
}

void ViewFEMesh::SetComponent(Component* cmp) {
  if (!cmp) throw Exception("Component* is nullptr");
  m_cmp = cmp;
}

// The plotting functionality here is ported from Garfield
//  with some inclusion of code from ViewCell.cc
bool ViewFEMesh::Plot(const bool twod, const bool outline, const bool ogl) {
  if (!m_cmp) throw Exception("Component is not defined");
  double pmin = 0., pmax = 0.;
  if (!m_cmp->GetVoltageRange(pmin, pmax)) {
    std::cerr << m_className << "::Plot: Component is not ready.\n";
    return false;
  }

  auto pad = GetCanvas();
  pad->cd();

  if (!twod) {
    if (!m_cmp->Is3d()) {
      std::cerr << m_className << "::Plot:\n"
                << "    Cannot plot 2D mesh elements in 3D.\n";
      return false;
    }
    // Determine the bounding box before establishing the view.
    if (!SetPlotLimits3d()) {
      std::cerr << m_className << "::Plot:\n"
                << "    Cannot determine the map boundaries.\n";
      return false;
    }
    // The TGeo geometry (built below) and the view are in display units.
    ChooseLengthUnit(std::max({fabs(m_xMaxBox - m_xMinBox),
                               fabs(m_yMaxBox - m_yMinBox),
                               fabs(m_zMaxBox - m_zMinBox)}));
    // Establish a 3D view (reused by any overlay) so that overlaid content
    // lines up and a wireframe renders at the right scale.
    SetupView3d(m_xMinBox, m_yMinBox, m_zMinBox, m_xMaxBox, m_yMaxBox,
                m_zMaxBox, true);
    // When re-plotting, drop the volume a previous call appended to the pad;
    // the geometry it belongs to is rebuilt below.
    if (m_geoManager && m_geoManager->GetTopVolume()) {
      pad->GetListOfPrimitives()->Remove(m_geoManager->GetTopVolume());
    }
    if (outline) {
      DrawBorders3d();
    } else {
      DrawElements3d();
    }
    // Overlay the associated drift lines on our pad (reusing the view set up
    // above). Plot3d detects the existing view and does not open a new viewer.
    if (m_viewDrift) {
      m_viewDrift->SetCanvas(pad);
      m_viewDrift->Plot3d(false, false, false);
    }
    StyleAxes3d(pad);
    // Open an interactive GL viewer (in addition to the canvas), once the
    // current plotting sequence (including any subsequent overlays) is done.
    if (ogl) AttachGLViewer(pad);
    return true;
  }

  // When overlaying onto an existing frame, adopt its configuration
  // (viewing plane, plot limits, display unit), unless set explicitly.
  AdoptViewConfig(pad);
  if (!GetPlotLimits()) return false;

  // Establish or reuse the frame. When overlaying (an existing frame is
  // present) this reuses it instead of clobbering the range - which the old
  // unconditional DrawFrame did even for overlays.
  ChooseLengthUnit(std::max(fabs(m_xMaxPlot - m_xMinPlot),
                            fabs(m_yMaxPlot - m_yMinPlot)));
  SetupFrame(m_xMinPlot, m_yMinPlot, m_xMaxPlot, m_yMaxPlot, m_drawAxes, false,
             m_xaxisTitle, m_yaxisTitle);

  // Plot the mesh elements.
  auto cst = dynamic_cast<ComponentCST*>(m_cmp);
  if (cst) {
    std::cout << m_className << "::Plot: CST component. Calling DrawCST.\n";
    DrawCST(cst);
  } else {
    if (outline) {
      DrawBorders2d();
    } else {
      DrawElements2d();
    }
  }

  DrawDriftLines2d();

  if (m_drawViewRegion && !m_viewRegionX.empty()) {
    TPolyLine poly;
    poly.SetLineColor(kSpring + 4);
    poly.SetLineWidth(3);
    // The view region is stored in cm (plane coordinates); convert a copy to
    // display units for drawing.
    std::vector<double> xv, yv;
    for (const double v : m_viewRegionX) xv.push_back(ToDisplay(v));
    for (const double v : m_viewRegionY) yv.push_back(ToDisplay(v));
    // Close the polygon.
    xv.push_back(ToDisplay(m_viewRegionX[0]));
    yv.push_back(ToDisplay(m_viewRegionY[0]));
    poly.DrawPolyLine(xv.size(), xv.data(), yv.data(), "same");
  }
  gPad->Update();
  // Draw axes again so they are on top
  gPad->RedrawAxis("g");
  return true;
}

bool ViewFEMesh::GetPlotLimits() {
  if (m_userPlotLimits) {
    std::vector<double> xp = {m_xMinPlot, m_xMinPlot, m_xMaxPlot, m_xMaxPlot};
    std::vector<double> yp = {m_yMinPlot, m_yMaxPlot, m_yMaxPlot, m_yMinPlot};
    std::vector<double> xg(4, 0.);
    std::vector<double> yg(4, 0.);
    std::vector<double> zg(4, 0.);
    for (size_t i = 0; i < 4; ++i) {
      xg[i] = m_proj[0][0] * xp[i] + m_proj[1][0] * yp[i] + m_proj[2][0];
      yg[i] = m_proj[0][1] * xp[i] + m_proj[1][1] * yp[i] + m_proj[2][1];
      zg[i] = m_proj[0][2] * xp[i] + m_proj[1][2] * yp[i] + m_proj[2][2];
    }
    m_xMinBox = *std::min_element(xg.begin(), xg.end());
    m_xMaxBox = *std::max_element(xg.begin(), xg.end());
    m_yMinBox = *std::min_element(yg.begin(), yg.end());
    m_yMaxBox = *std::max_element(yg.begin(), yg.end());
    m_zMinBox = *std::min_element(zg.begin(), zg.end());
    m_zMaxBox = *std::max_element(zg.begin(), zg.end());
    m_viewRegionX = xp;
    m_viewRegionY = yp;
    return true;
  }
  if (m_userBox) {
    // Restart from the user values (a previous plot may have re-derived
    // m_*Box, e.g. extended it to a full period).
    RestoreUserBox();
  } else {
    // If not set by the user, get the bounding box of the component.
    if (!m_cmp) return false;
    if (!m_cmp->GetBoundingBox(m_xMinBox, m_yMinBox, m_zMinBox, m_xMaxBox,
                               m_yMaxBox, m_zMaxBox)) {
      std::cerr << m_className << "::GetPlotLimits:\n"
                << "    Bounding box of the component is not defined.\n"
                << "    Please set the limits explicitly (SetArea).\n";
      return false;
    }
    if (std::isinf(m_xMinBox) || std::isinf(m_xMaxBox) ||
        std::isinf(m_yMinBox) || std::isinf(m_yMaxBox) ||
        std::isinf(m_zMinBox) || std::isinf(m_zMaxBox)) {
      double x0 = 0., y0 = 0., z0 = 0.;
      double x1 = 0., y1 = 0., z1 = 0.;
      if (!m_cmp->GetElementaryCell(x0, y0, z0, x1, y1, z1)) {
        std::cerr << m_className << "::GetPlotLimits:\n"
                  << "    Cell boundaries are not defined.\n"
                  << "    Please set the limits explicitly (SetArea).\n";
      }
      if (std::isinf(m_xMinBox) || std::isinf(m_xMaxBox)) {
        m_xMinBox = x0;
        m_xMaxBox = x1;
      }
      if (std::isinf(m_yMinBox) || std::isinf(m_yMaxBox)) {
        m_yMinBox = y0;
        m_yMaxBox = y1;
      }
      if (std::isinf(m_zMinBox) || std::isinf(m_zMaxBox)) {
        m_zMinBox = z0;
        m_zMaxBox = z1;
      }
    }
  }
  // Determine the intersection of the viewing plane and the box.
  double xmin = 0., xmax = 0., ymin = 0., ymax = 0.;
  IntersectPlaneArea(xmin, ymin, xmax, ymax);
  if (m_viewRegionX.empty()) {
    std::cerr << m_className << "::GetPlotLimits: Empty view.\n"
              << "    Make sure the viewing plane (SetPlane)\n"
              << "    intersects with the bounding box.\n";
    return false;
  }
  m_xMinPlot = xmin;
  m_xMaxPlot = xmax;
  m_yMinPlot = ymin;
  m_yMaxPlot = ymax;
  return true;
}

bool ViewFEMesh::SetPlotLimits3d() {
  // Get the map boundaries from the component.
  double mapxmin = 0., mapymin = 0., mapzmin = 0.;
  double mapxmax = 0., mapymax = 0., mapzmax = 0.;
  if (!m_cmp->GetElementaryCell(mapxmin, mapymin, mapzmin, mapxmax, mapymax,
                                mapzmax)) {
    return false;
  }
  if (m_userBox) {
    // Restart from the user values (a previous plot may have re-derived
    // m_*Box) and replace unset (infinite) limits by the map boundaries.
    RestoreUserBox();
    if (std::isinf(m_xMinBox)) m_xMinBox = mapxmin;
    if (std::isinf(m_yMinBox)) m_yMinBox = mapymin;
    if (std::isinf(m_zMinBox)) m_zMinBox = mapzmin;
    if (std::isinf(m_xMaxBox)) m_xMaxBox = mapxmax;
    if (std::isinf(m_yMaxBox)) m_yMaxBox = mapymax;
    if (std::isinf(m_zMaxBox)) m_zMaxBox = mapzmax;
  } else {
    m_xMinBox = mapxmin;
    m_yMinBox = mapymin;
    m_zMinBox = mapzmin;
    m_xMaxBox = mapxmax;
    m_yMaxBox = mapymax;
    m_zMaxBox = mapzmax;
    // In case of mirror periodicity, the elementary cell is only half a
    // period; the mirror copy occupies [2 min - max, min]. Extend the box to
    // one full period, so that (for the usual case of a cell starting at the
    // mirror plane) the plot is symmetric around it.
    bool perxm = false, perym = false, perzm = false;
    m_cmp->IsMirrorPeriodic(perxm, perym, perzm);
    if (perxm) m_xMinBox = 2 * mapxmin - mapxmax;
    if (perym) m_yMinBox = 2 * mapymin - mapymax;
    if (perzm) m_zMinBox = 2 * mapzmin - mapzmax;
  }
  return true;
}

bool ViewFEMesh::GetPeriodicity(PeriodicityInfo& per) const {
  // Get the map boundaries from the component.
  if (!m_cmp->GetElementaryCell(per.xmin, per.ymin, per.zmin, per.xmax,
                                per.ymax, per.zmax)) {
    return false;
  }
  per.sx = per.xmax - per.xmin;
  per.sy = per.ymax - per.ymin;
  per.sz = per.zmax - per.zmin;
  // Check for simple periodicity.
  bool perxs = false, perys = false, perzs = false;
  m_cmp->IsPeriodic(perxs, perys, perzs);
  // Check for mirror periodicity.
  m_cmp->IsMirrorPeriodic(per.mirrorx, per.mirrory, per.mirrorz);
  // Determine the periodic copies needed to cover the bounding box: copy n
  // spans [map min + n s, map min + (n + 1) s); keep those that intersect
  // the box (copies fully outside would spill over the plot's extent). The
  // box can be degenerate in a direction (e.g. a plane slice at a cell
  // boundary): the copy containing the (degenerate) box is kept.
  constexpr double tol = 1.e-9;
  auto nCopies = [](const double bmin, const double bmax, const double cmin,
                    const double s, int& nmin, int& nmax) {
    nmin = int(std::floor((bmin - cmin) / s + tol));
    nmax = std::max(nmin, int(std::floor((bmax - cmin) / s - tol)));
  };
  if (perxs || per.mirrorx) {
    nCopies(m_xMinBox, m_xMaxBox, per.xmin, per.sx, per.nMinX, per.nMaxX);
  }
  if (perys || per.mirrory) {
    nCopies(m_yMinBox, m_yMaxBox, per.ymin, per.sy, per.nMinY, per.nMaxY);
  }
  if (perzs || per.mirrorz) {
    nCopies(m_zMinBox, m_zMaxBox, per.zmin, per.sz, per.nMinZ, per.nMaxZ);
  }
  return true;
}

void ViewFEMesh::SetPlane(const double fx, const double fy, const double fz,
                          const double x0, const double y0, const double z0) {
  if (fy * fy + fz * fz > 0) {
    SetPlane(fx, fy, fz, x0, y0, z0, 1, 0, 0);
  } else {
    SetPlane(fx, fy, fz, x0, y0, z0, 0, 1, 0);
  }
}

void ViewFEMesh::SetPlane(const double fx, const double fy, const double fz,
                          const double x0, const double y0, const double z0,
                          const double hx, const double hy, const double hz) {
  ViewBase::SetPlane(fx, fy, fz, x0, y0, z0, hx, hy, hz);
}

// Use ROOT plotting functions to draw the mesh elements on the canvas.
// General methodology ported from Garfield
void ViewFEMesh::DrawElements2d() {
  // Get the plane information.
  const double fx = m_plane[0];
  const double fy = m_plane[1];
  const double fz = m_plane[2];
  const double dist = m_plane[3];

  // Construct single-column matrix for use as coordinate vector.
  std::array<double, 3> xMat;

  // Get the elementary cell, periodicities, and periodic copies to be drawn.
  PeriodicityInfo per;
  if (!GetPeriodicity(per)) return;
  const double mapxmin = per.xmin, mapymin = per.ymin, mapzmin = per.zmin;
  const double mapxmax = per.xmax, mapymax = per.ymax, mapzmax = per.zmax;
  const double sx = per.sx, sy = per.sy, sz = per.sz;
  const bool perxm = per.mirrorx, perym = per.mirrory, perzm = per.mirrorz;
  const int nMinX = per.nMinX, nMaxX = per.nMaxX;
  const int nMinY = per.nMinY, nMaxY = per.nMaxY;
  const int nMinZ = per.nMinZ, nMaxZ = per.nMaxZ;

  bool cst = false;
  if (dynamic_cast<ComponentCST*>(m_cmp)) cst = true;
  // Loop over all elements.
  const auto nElements = m_cmp->GetNumberOfElements();
  for (size_t i = 0; i < nElements; ++i) {
    size_t mat = 0;
    bool driftmedium = false;
    if (!m_cmp->GetElementRegion(i, mat, driftmedium)) continue;
    // Do not plot the drift medium.
    if (driftmedium && !m_plotMeshBorders) continue;
    // Do not create polygons for disabled materials.
    if (m_disabledMaterial.count(mat) > 0 && m_disabledMaterial[mat]) {
      continue;
    }
    TGraph gr;
    const short col = m_colorMap.count(mat) != 0 ? m_colorMap[mat] : 1;
    gr.SetLineColor(col);
    if (m_colorMap_fill.count(mat) != 0) {
      gr.SetFillColor(m_colorMap_fill[mat]);
    } else {
      gr.SetFillColor(col);
    }
    gr.SetLineWidth(3);
    std::string opt = "";
    if (m_plotMeshBorders || !m_fillMesh) opt += "l";
    if (m_fillMesh) opt += "f";
    opt += "same";
    // Get the indices of the element vertices.
    std::vector<size_t> nodes;
    if (!m_cmp->GetElementNodes(i, nodes, false)) continue;
    // Get the vertex coordinates in the basic cell.
    std::vector<double> vx0;
    std::vector<double> vy0;
    std::vector<double> vz0;
    const size_t nNodes = nodes.size();
    for (size_t j = 0; j < nNodes; ++j) {
      double xn = 0., yn = 0., zn = 0.;
      if (!m_cmp->GetNode(nodes[j], xn, yn, zn)) continue;
      vx0.push_back(xn);
      vy0.push_back(yn);
      vz0.push_back(zn);
    }
    if (vx0.size() != nNodes) {
      std::cerr << m_className << "::DrawElements2d:\n"
                << "    Error retrieving nodes of element " << i << ".\n";
      continue;
    }
    // Coordinates of vertices
    std::vector<double> vx(nNodes, 0.);
    std::vector<double> vy(nNodes, 0.);
    std::vector<double> vz(nNodes, 0.);
    // Loop over the periodicities in x.
    for (int nx = nMinX; nx <= nMaxX; nx++) {
      const double dx = sx * nx;
      // Determine the x-coordinates of the vertices.
      if (perxm && nx != 2 * (nx / 2)) {
        for (size_t j = 0; j < nNodes; ++j) {
          vx[j] = mapxmin + (mapxmax - vx0[j]) + dx;
        }
      } else {
        for (size_t j = 0; j < nNodes; ++j) {
          vx[j] = vx0[j] + dx;
        }
      }

      // Loop over the periodicities in y.
      for (int ny = nMinY; ny <= nMaxY; ny++) {
        const double dy = sy * ny;
        // Determine the y-coordinates of the vertices.
        if (perym && ny != 2 * (ny / 2)) {
          for (size_t j = 0; j < nNodes; ++j) {
            vy[j] = mapymin + (mapymax - vy0[j]) + dy;
          }
        } else {
          for (size_t j = 0; j < nNodes; ++j) {
            vy[j] = vy0[j] + dy;
          }
        }

        // Loop over the periodicities in z.
        for (int nz = nMinZ; nz <= nMaxZ; nz++) {
          const double dz = sz * nz;
          // Determine the z-coordinates of the vertices.
          if (perzm && nz != 2 * (nz / 2)) {
            for (size_t j = 0; j < nNodes; ++j) {
              vz[j] = mapzmin + (mapzmax - vz0[j]) + dz;
            }
          } else {
            for (size_t j = 0; j < nNodes; ++j) {
              vz[j] = vz0[j] + dz;
            }
          }

          // Store the x and y coordinates of the relevant mesh vertices.
          std::vector<double> vX;
          std::vector<double> vY;

          // Value used to determine whether a vertex is in the plane.
          const double pcf = std::max(
              {std::abs(vx[0]), std::abs(vy[0]), std::abs(vz[0]), std::abs(fx),
               std::abs(fy), std::abs(fz), std::abs(dist)});
          const double tol = 1.e-4 * pcf;
          // First isolate the vertices that are in the viewing plane.
          std::vector<bool> in(nNodes, false);
          int cnt = 0;
          for (size_t j = 0; j < nNodes; ++j) {
            const double d = fx * vx[j] + fy * vy[j] + fz * vz[j] - dist;
            if (std::abs(d) < tol) {
              // Point is in the plane.
              in[j] = true;
              // Calculate the planar coordinates.
              double xp = 0., yp = 0.;
              ToPlane(vx[j], vy[j], vz[j], xp, yp);
              vX.push_back(xp);
              vY.push_back(yp);
            } else {
              if (d > 0.) {
                cnt += 1;
              } else {
                cnt -= 1;
              }
            }
          }
          // Stop if all points are on the same side of the plane.
          if (std::abs(cnt) == (int)nNodes) continue;
          // Cut the sides that are not in the plane.
          if (cst) {
            const std::array<std::array<std::size_t, 3>, 8> neighbours = {
                {{1, 2, 4},
                 {0, 3, 5},
                 {0, 3, 6},
                 {1, 2, 7},
                 {0, 5, 6},
                 {1, 4, 7},
                 {2, 4, 7},
                 {3, 5, 6}}};
            for (size_t j = 0; j < nNodes; ++j) {
              for (std::size_t k : neighbours[j]) {
                if (in[j] || in[k]) continue;
                if (PlaneCut(vx[j], vy[j], vz[j], vx[k], vy[k], vz[k], xMat)) {
                  vX.push_back(xMat[0]);
                  vY.push_back(xMat[1]);
                }
              }
            }
          } else {
            // Tetrahedron.
            for (size_t j = 0; j < nNodes; ++j) {
              for (size_t k = j + 1; k < nNodes; ++k) {
                if (in[j] || in[k]) continue;
                if (PlaneCut(vx[j], vy[j], vz[j], vx[k], vy[k], vz[k], xMat)) {
                  vX.push_back(xMat[0]);
                  vY.push_back(xMat[1]);
                }
              }
            }
          }
          if (vX.size() < 3) continue;

          // Eliminate crossings of the polygon lines
          // (known as "butterflies" in Garfield).
          RemoveCrossings(vX, vY);

          // Create vectors to store the clipped polygon.
          std::vector<double> cX;
          std::vector<double> cY;

          // Clip the polygon to the view area.
          ClipToView(vX, vY, cX, cY);

          // If we have more than 2 vertices, add the polygon.
          if (cX.size() <= 2) continue;
          // Again eliminate crossings of the polygon lines.
          RemoveCrossings(cX, cY);

          // Draw the polygon (converting the plane coordinates, which are in cm
          // and have been clipped in cm, to display units).
          std::vector<float> xgr, ygr;
          xgr.reserve(cX.size());
          ygr.reserve(cY.size());
          for (const double v : cX) xgr.push_back(ToDisplay(v));
          for (const double v : cY) ygr.push_back(ToDisplay(v));
          gr.DrawGraph(xgr.size(), xgr.data(), ygr.data(), opt.c_str());
        }  // end z-periodicity loop
      }  // end y-periodicity loop
    }  // end x-periodicity loop
  }  // end loop over elements
}

void ViewFEMesh::DrawBorders2d() {
  // Get the plane information.
  const double fx = m_plane[0];
  const double fy = m_plane[1];
  const double fz = m_plane[2];
  const double dist = m_plane[3];

  // Construct single-column matrix for use as coordinate vector.
  std::array<double, 3> xMat;

  // Get the elementary cell, periodicities, and periodic copies to be drawn.
  PeriodicityInfo per;
  if (!GetPeriodicity(per)) return;
  const double mapxmin = per.xmin, mapymin = per.ymin, mapzmin = per.zmin;
  const double mapxmax = per.xmax, mapymax = per.ymax, mapzmax = per.zmax;
  const double sx = per.sx, sy = per.sy, sz = per.sz;
  const bool perxm = per.mirrorx, perym = per.mirrory, perzm = per.mirrorz;
  const int nMinX = per.nMinX, nMaxX = per.nMaxX;
  const int nMinY = per.nMinY, nMaxY = per.nMaxY;
  const int nMinZ = per.nMinZ, nMaxZ = per.nMaxZ;

  bool cst = false;
  if (dynamic_cast<ComponentCST*>(m_cmp)) cst = true;
  std::map<Facet, std::vector<size_t> > facetRegions;
  // Loop over all elements.
  const auto nElements = m_cmp->GetNumberOfElements();
  for (size_t i = 0; i < nElements; ++i) {
    size_t mat = 0;
    bool driftmedium = false;
    if (!m_cmp->GetElementRegion(i, mat, driftmedium)) continue;
    // Do not plot the drift medium.
    if (driftmedium) continue;
    // Do not create polygons for disabled materials.
    if (m_disabledMaterial.count(mat) > 0 && m_disabledMaterial[mat]) {
      continue;
    }
    // Get the indices of the element vertices.
    std::vector<size_t> nodes;
    if (!m_cmp->GetElementNodes(i, nodes, false)) continue;
    // Get the faces of the element.
    std::vector<Facet> facets = GetFacets(nodes, cst);
    for (auto& f : facets) {
      if (facetRegions.count(f) != 0) {
        facetRegions[f].push_back(mat);
      } else {
        facetRegions[f] = {mat};
      }
    }
  }
  for (const auto& f : facetRegions) {
    if (f.second.empty() || f.second.size() > 2) continue;
    if (f.second.size() == 2) {
      // Same region/material on both sides of the facet.
      if (f.second[0] == f.second[1]) continue;
    }
    short col = 1;
    bool disabled = true;
    for (auto mat : f.second) {
      if (m_disabledMaterial.count(mat) > 0 && m_disabledMaterial[mat]) {
        continue;
      }
      disabled = false;
      if (m_colorMap.count(mat) != 0) col = m_colorMap[mat];
    }
    if (disabled) continue;
    TGraph gr;
    gr.SetLineColor(col);

    // Get the vertex coordinates in the basic cell.
    std::vector<double> vx0;
    std::vector<double> vy0;
    std::vector<double> vz0;
    for (auto j : f.first) {
      double xn = 0., yn = 0., zn = 0.;
      if (!m_cmp->GetNode(j, xn, yn, zn)) continue;
      vx0.push_back(xn);
      vy0.push_back(yn);
      vz0.push_back(zn);
    }
    const auto nNodes = f.first.size();
    if (vx0.size() != nNodes) {
      std::cerr << m_className << "::DrawBorders2d:\n"
                << "    Error retrieving node coordinates.\n";
      continue;
    }
    // Coordinates of vertices
    std::vector<double> vx(nNodes, 0.);
    std::vector<double> vy(nNodes, 0.);
    std::vector<double> vz(nNodes, 0.);
    // Loop over the periodicities in x.
    for (int nx = nMinX; nx <= nMaxX; nx++) {
      const double dx = sx * nx;
      // Determine the x-coordinates of the vertices.
      if (perxm && nx != 2 * (nx / 2)) {
        for (size_t j = 0; j < nNodes; ++j) {
          vx[j] = mapxmin + (mapxmax - vx0[j]) + dx;
        }
      } else {
        for (size_t j = 0; j < nNodes; ++j) {
          vx[j] = vx0[j] + dx;
        }
      }

      // Loop over the periodicities in y.
      for (int ny = nMinY; ny <= nMaxY; ny++) {
        const double dy = sy * ny;
        // Determine the y-coordinates of the vertices.
        if (perym && ny != 2 * (ny / 2)) {
          for (size_t j = 0; j < nNodes; ++j) {
            vy[j] = mapymin + (mapymax - vy0[j]) + dy;
          }
        } else {
          for (size_t j = 0; j < nNodes; ++j) {
            vy[j] = vy0[j] + dy;
          }
        }

        // Loop over the periodicities in z.
        for (int nz = nMinZ; nz <= nMaxZ; nz++) {
          const double dz = sz * nz;
          // Determine the z-coordinates of the vertices.
          if (perzm && nz != 2 * (nz / 2)) {
            for (size_t j = 0; j < nNodes; ++j) {
              vz[j] = mapzmin + (mapzmax - vz0[j]) + dz;
            }
          } else {
            for (size_t j = 0; j < nNodes; ++j) {
              vz[j] = vz0[j] + dz;
            }
          }

          // Store the x and y coordinates of the relevant mesh vertices.
          std::vector<double> vX;
          std::vector<double> vY;

          // Value used to determine whether a vertex is in the plane.
          const double pcf = std::max(
              {std::abs(vx[0]), std::abs(vy[0]), std::abs(vz[0]), std::abs(fx),
               std::abs(fy), std::abs(fz), std::abs(dist)});
          const double tol = 1.e-4 * pcf;
          // First isolate the vertices that are in the viewing plane.
          std::vector<bool> in(nNodes, false);
          int cnt = 0;
          for (size_t j = 0; j < nNodes; ++j) {
            const double d = fx * vx[j] + fy * vy[j] + fz * vz[j] - dist;
            if (std::abs(d) < tol) {
              // Point is in the plane.
              in[j] = true;
              // Calculate the planar coordinates.
              double xp = 0., yp = 0.;
              ToPlane(vx[j], vy[j], vz[j], xp, yp);
              vX.push_back(xp);
              vY.push_back(yp);
            } else {
              if (d > 0.) {
                cnt += 1;
              } else {
                cnt -= 1;
              }
            }
          }
          // Stop if all points are on the same side of the plane.
          if (std::abs(cnt) == (int)nNodes) continue;
          for (size_t j = 0; j < nNodes; ++j) {
            const size_t k = j < nNodes - 1 ? j + 1 : 0;
            if (in[j] || in[k]) continue;
            if (PlaneCut(vx[j], vy[j], vz[j], vx[k], vy[k], vz[k], xMat)) {
              vX.push_back(xMat[0]);
              vY.push_back(xMat[1]);
            }
          }
          if (vX.size() < 2) continue;

          // Create vectors to store the clipped polygon.
          std::vector<double> cX;
          std::vector<double> cY;

          // Clip the polygon to the view area.
          ClipToView(vX, vY, cX, cY);
          if (cX.size() < 2) continue;

          // Draw the polygon (plane coordinates in cm -> display units).
          std::vector<float> xgr, ygr;
          xgr.reserve(cX.size());
          ygr.reserve(cY.size());
          for (const double v : cX) xgr.push_back(ToDisplay(v));
          for (const double v : cY) ygr.push_back(ToDisplay(v));
          gr.DrawGraph(xgr.size(), xgr.data(), ygr.data(), "lsame");
        }
      }
    }
  }
}

void ViewFEMesh::DrawElements3d() {
  // Set the plot limits.
  if (!SetPlotLimits3d()) return;
  // Get the elementary cell, periodicities, and periodic copies to be drawn.
  PeriodicityInfo per;
  if (!GetPeriodicity(per)) return;
  const double mapxmin = per.xmin, mapymin = per.ymin, mapzmin = per.zmin;
  const double mapxmax = per.xmax, mapymax = per.ymax, mapzmax = per.zmax;
  const double sx = per.sx, sy = per.sy, sz = per.sz;
  const bool perxm = per.mirrorx, perym = per.mirrory, perzm = per.mirrorz;
  const int nMinX = per.nMinX, nMaxX = per.nMaxX;
  const int nMinY = per.nMinY, nMaxY = per.nMaxY;
  const int nMinZ = per.nMinZ, nMaxZ = per.nMaxZ;

  // Drop any handles from a previous plot before rebuilding the geometry.
  m_volumes.clear();
  m_media.clear();
  // Detach the current geometry (ours from a previous plot, or another
  // view's) before creating a new one: the TGeoManager constructor DELETES
  // the geometry gGeoManager points to, which may still be referenced by
  // primitives on some pad. The detached geometry is kept alive (leaked) on
  // purpose, so earlier canvases remain valid.
  gGeoManager = nullptr;
  m_geoManager = new TGeoManager("ViewFEMeshGeoManager", "");
  TGeoMaterial* matVacuum = new TGeoMaterial("Vacuum", 0., 0., 0.);
  TGeoMedium* medVacuum = new TGeoMedium("Vacuum", 1, matVacuum);
  m_media.push_back(medVacuum);
  // Use silicon as "default" material.
  TGeoMaterial* matDefault = new TGeoMaterial("Default", 28.085, 14., 2.329);
  TGeoMedium* medDefault = new TGeoMedium("Default", 1, matDefault);
  const double hxw = std::max(std::abs(m_xMaxBox), std::abs(m_xMinBox));
  const double hyw = std::max(std::abs(m_yMaxBox), std::abs(m_yMinBox));
  const double hzw = std::max(std::abs(m_zMaxBox), std::abs(m_zMinBox));
  TGeoVolume* top = m_geoManager->MakeBox("Top", medVacuum, ToDisplay(hxw),
                                          ToDisplay(hyw), ToDisplay(hzw));
  m_geoManager->SetTopVolume(top);
  m_volumes.push_back(top);

  // Loop over all elements.
  const auto nElements = m_cmp->GetNumberOfElements();
  for (size_t i = 0; i < nElements; ++i) {
    size_t mat = 0;
    bool driftmedium = false;
    if (!m_cmp->GetElementRegion(i, mat, driftmedium)) continue;
    // Do not plot the drift medium.
    if (driftmedium && !m_plotMeshBorders) continue;
    // Do not create polygons for disabled materials.
    if (m_disabledMaterial.count(mat) > 0 && m_disabledMaterial[mat]) {
      continue;
    }
    const short col = m_colorMap.count(mat) != 0 ? m_colorMap[mat] : 1;
    // Get the indices of the vertices.
    std::vector<size_t> nodes;
    if (!m_cmp->GetElementNodes(i, nodes, false)) continue;
    // Get the vertex coordinates in the basic cell.
    const size_t nNodes = nodes.size();
    if (nNodes != 4) continue;
    std::vector<std::array<double, 3> > v0;
    for (size_t j = 0; j < nNodes; ++j) {
      double xn = 0., yn = 0., zn = 0.;
      if (!m_cmp->GetNode(nodes[j], xn, yn, zn)) break;
      v0.push_back({xn, yn, zn});
    }
    if (v0.size() != nNodes) {
      std::cerr << m_className << "::DrawElements3d:\n"
                << "    Error retrieving nodes of element " << i << ".\n";
      continue;
    }
    // Coordinates of vertices
    std::array<std::array<double, 3>, 4> v;
    // Loop over the periodicities in x.
    for (int nx = nMinX; nx <= nMaxX; nx++) {
      const double dx = sx * nx;
      // Determine the x-coordinates of the vertices.
      if (perxm && nx != 2 * (nx / 2)) {
        for (size_t j = 0; j < nNodes; ++j) {
          v[j][0] = mapxmin + (mapxmax - v0[j][0]) + dx;
        }
      } else {
        for (size_t j = 0; j < nNodes; ++j) {
          v[j][0] = v0[j][0] + dx;
        }
      }

      // Loop over the periodicities in y.
      for (int ny = nMinY; ny <= nMaxY; ny++) {
        const double dy = sy * ny;
        // Determine the y-coordinates of the vertices.
        if (perym && ny != 2 * (ny / 2)) {
          for (size_t j = 0; j < nNodes; ++j) {
            v[j][1] = mapymin + (mapymax - v0[j][1]) + dy;
          }
        } else {
          for (size_t j = 0; j < nNodes; ++j) {
            v[j][1] = v0[j][1] + dy;
          }
        }

        // Loop over the periodicities in z.
        for (int nz = nMinZ; nz <= nMaxZ; nz++) {
          const double dz = sz * nz;
          // Determine the z-coordinates of the vertices.
          if (perzm && nz != 2 * (nz / 2)) {
            for (size_t j = 0; j < nNodes; ++j) {
              v[j][2] = mapzmin + (mapzmax - v0[j][2]) + dz;
            }
          } else {
            for (size_t j = 0; j < nNodes; ++j) {
              v[j][2] = v0[j][2] + dz;
            }
          }
          // Convert the (absolute, cm) vertex coordinates to display units.
          std::array<std::array<double, 3>, 4> vd;
          for (size_t j = 0; j < 4; ++j) {
            for (size_t k = 0; k < 3; ++k) vd[j][k] = ToDisplay(v[j][k]);
          }
          auto tet = new TGeoTet("Tet", vd);
          std::string vname = "Tet" + std::to_string(m_volumes.size());
          TGeoVolume* vol = new TGeoVolume(vname.c_str(), tet, medDefault);
          vol->SetLineColor(col);
          vol->SetTransparency(kMaxPadTransparency);
          m_volumes.push_back(vol);
          top->AddNodeOverlap(vol, 1, gGeoIdentity);
        }
      }
    }
  }
  m_geoManager->CloseGeometry();
  // Hide the container volume itself. Note: hiding it using transparency
  // would suppress the whole scene when painting on a pad (the classic,
  // non-GL painter skips scenes containing volumes with transparency > 50).
  top->SetVisibility(false);
  m_geoManager->SetMaxVisNodes(m_volumes.size() + 1);
  m_geoManager->GetTopNode()->Draw("same");
}

void ViewFEMesh::DrawBorders3d() {
  // Set the plot limits.
  if (!SetPlotLimits3d()) return;
  // Get the elementary cell, periodicities, and periodic copies to be drawn.
  PeriodicityInfo per;
  if (!GetPeriodicity(per)) return;
  const double mapxmin = per.xmin, mapymin = per.ymin, mapzmin = per.zmin;
  const double mapxmax = per.xmax, mapymax = per.ymax, mapzmax = per.zmax;
  const double sx = per.sx, sy = per.sy, sz = per.sz;
  const bool perxm = per.mirrorx, perym = per.mirrory, perzm = per.mirrorz;
  const int nMinX = per.nMinX, nMaxX = per.nMaxX;
  const int nMinY = per.nMinY, nMaxY = per.nMaxY;
  const int nMinZ = per.nMinZ, nMaxZ = per.nMaxZ;

  // Drop any handles from a previous plot before rebuilding the geometry.
  m_volumes.clear();
  m_media.clear();
  // Detach the current geometry (ours from a previous plot, or another
  // view's) before creating a new one: the TGeoManager constructor DELETES
  // the geometry gGeoManager points to, which may still be referenced by
  // primitives on some pad. The detached geometry is kept alive (leaked) on
  // purpose, so earlier canvases remain valid.
  gGeoManager = nullptr;
  m_geoManager = new TGeoManager("ViewFEMeshGeoManager", "");
  TGeoMaterial* matVacuum = new TGeoMaterial("Vacuum", 0., 0., 0.);
  TGeoMedium* medVacuum = new TGeoMedium("Vacuum", 1, matVacuum);
  m_media.push_back(medVacuum);
  // Use silicon as "default" material.
  TGeoMaterial* matDefault = new TGeoMaterial("Default", 28.085, 14., 2.329);
  TGeoMedium* medDefault = new TGeoMedium("Default", 1, matDefault);
  const double hxw = std::max(std::abs(m_xMaxBox), std::abs(m_xMinBox));
  const double hyw = std::max(std::abs(m_yMaxBox), std::abs(m_yMinBox));
  const double hzw = std::max(std::abs(m_zMaxBox), std::abs(m_zMinBox));
  TGeoVolume* top = m_geoManager->MakeBox("Top", medVacuum, ToDisplay(hxw),
                                          ToDisplay(hyw), ToDisplay(hzw));
  m_geoManager->SetTopVolume(top);
  m_volumes.push_back(top);

  bool cst = false;
  if (dynamic_cast<ComponentCST*>(m_cmp)) cst = true;
  std::map<Facet, std::vector<size_t> > facetElements;
  const auto nElements = m_cmp->GetNumberOfElements();
  std::vector<std::vector<Facet> > elementFacets(nElements);
  // Loop over all elements.
  for (size_t i = 0; i < nElements; ++i) {
    size_t mat = 0;
    bool driftmedium = false;
    if (!m_cmp->GetElementRegion(i, mat, driftmedium)) continue;
    // Do not plot the drift medium.
    if (driftmedium && !m_plotMeshBorders) continue;
    // Do not plot disabled materials.
    if (m_disabledMaterial.count(mat) > 0 && m_disabledMaterial[mat]) {
      continue;
    }
    // Get the indices of the element vertices.
    std::vector<size_t> nodes;
    if (!m_cmp->GetElementNodes(i, nodes, false)) continue;
    // Get the faces of the element.
    const std::vector<Facet> facets = GetFacets(nodes, cst);
    for (const auto& f : facets) {
      elementFacets[i].push_back(f);
      if (facetElements.count(f) != 0) {
        facetElements[f].push_back(i);
      } else {
        facetElements[f] = {i};
      }
    }
  }
  std::vector<bool> edone(nElements, false);
  for (size_t i = 0; i < nElements; ++i) {
    if (edone[i]) continue;
    size_t mat = 0;
    bool dm = false;
    if (!m_cmp->GetElementRegion(i, mat, dm)) {
      edone[i] = true;
      continue;
    }
    if (dm || (m_disabledMaterial.count(mat) > 0 && m_disabledMaterial[mat])) {
      edone[i] = true;
      continue;
    }
    const short col = m_colorMap.count(mat) != 0 ? m_colorMap[mat] : 1;
    // Collect recursively the boundary facets of all elements in
    // this region.
    std::vector<Facet> facets;
    AddFacets(i, elementFacets, facetElements, facets, edone);
    if (facets.empty()) continue;
    // Create a tesselated solid.
    auto solid = new TGeoTessellated("Tessellated", facets.size());
    for (const auto& facet : facets) {
      std::vector<Tessellated::Vertex_t> nodes;
      for (const auto k : facet) {
        double xn = 0., yn = 0., zn = 0.;
        m_cmp->GetNode(k, xn, yn, zn);
        nodes.emplace_back(
            Tessellated::Vertex_t(ToDisplay(xn), ToDisplay(yn), ToDisplay(zn)));
      }
      if (nodes.size() == 3) {
        solid->AddFacet(nodes[0], nodes[1], nodes[2]);
      } else if (nodes.size() == 4) {
        solid->AddFacet(nodes[0], nodes[1], nodes[2], nodes[3]);
      }
    }
    const bool flip = false;
    if (!solid->CheckClosure(flip, m_debug)) {
      std::cerr << m_className << "::DrawBorders3d: CheckClosure failed.\n";
    }
    solid->CloseShape(true, flip, m_debug);
    if (m_debug) solid->Print();
    std::string vname = "Tessellated" + std::to_string(m_volumes.size());
    TGeoVolume* vol = new TGeoVolume(vname.c_str(), solid, medDefault);
    vol->SetLineColor(col);
    vol->SetLineWidth(3);
    vol->SetTransparency(kMaxPadTransparency);
    m_volumes.push_back(vol);
    int nCopies = 0;
    // Loop over the periodicities in x.
    for (int nx = nMinX; nx <= nMaxX; nx++) {
      double dx = sx * nx;
      if (perxm && nx != 2 * (nx / 2)) dx += mapxmin + mapxmax;
      // Loop over the periodicities in y.
      for (int ny = nMinY; ny <= nMaxY; ny++) {
        double dy = sy * ny;
        if (perym && ny != 2 * (ny / 2)) dy += mapymin + mapymax;
        // Loop over the periodicities in z.
        for (int nz = nMinZ; nz <= nMaxZ; nz++) {
          double dz = sz * nz;
          if (perzm && nz != 2 * (nz / 2)) dz += mapzmin + mapzmax;
          TGeoRotation rot(*gGeoIdentity);
          if (perxm && nx != 2 * (nx / 2)) rot.ReflectX(true);
          if (perym && ny != 2 * (ny / 2)) rot.ReflectY(true);
          if (perzm && nz != 2 * (nz / 2)) rot.ReflectZ(true);
          TGeoTranslation tr(ToDisplay(dx), ToDisplay(dy), ToDisplay(dz));
          ++nCopies;
          top->AddNodeOverlap(vol, nCopies, new TGeoCombiTrans(tr, rot));
        }
      }
    }
  }
  m_geoManager->CloseGeometry();
  // Hide the container volume itself. Note: hiding it using transparency
  // would suppress the whole scene when painting on a pad (the classic,
  // non-GL painter skips scenes containing volumes with transparency > 50).
  top->SetVisibility(false);
  // Draw on the pad (wireframe, using the view set up by the caller) rather
  // than forcing the GL viewer, so that overlays (field contours, drift
  // lines) end up in the same scene. The GL viewer remains available via the
  // canvas menu (View -> OpenGL) and then picks up the whole scene.
  m_geoManager->GetTopNode()->Draw("same");
}

void ViewFEMesh::AddFacets(
    const size_t i, const std::vector<std::vector<Facet> >& elementFacets,
    const std::map<Facet, std::vector<size_t> >& facetElements,
    std::vector<Facet>& facets, std::vector<bool>& done) const {
  if (done[i]) return;
  done[i] = true;
  for (const auto& f : elementFacets[i]) {
    const auto& elements = facetElements.at(f);
    if (elements.empty() || elements.size() > 2) {
      // Should not happen.
      continue;
    }
    if (elements.size() == 1) {
      // Boundary with no adjacent element.
      if (i != elements[0]) {
        std::cerr << m_className << "::AddFacets: Unexpected element index.\n";
      } else {
        facets.push_back(f);
        // Make sure that all facets have a consistent orientation.
        if (!FacetSign(f, i)) {
          // Flip the facet.
          std::reverse(facets.back().begin(), facets.back().end());
        }
      }
      continue;
    }
    size_t mat0 = 0, mat1 = 0;
    bool dm0 = false, dm1 = false;
    if (!m_cmp->GetElementRegion(elements[0], mat0, dm0)) continue;
    if (!m_cmp->GetElementRegion(elements[1], mat1, dm1)) continue;
    if (i != elements[0] && i != elements[1]) {
      std::cerr << m_className << "::AddFacets:"
                << " Unexpected element index. Program bug!\n";
      continue;
    }
    if (mat0 == mat1) {
      // Adjacent element belongs to the same region. Continue the search.
      const size_t j = (i == elements[0]) ? elements[1] : elements[0];
      AddFacets(j, elementFacets, facetElements, facets, done);
    } else {
      // Adjacent element belongs to a different region.
      facets.push_back(f);
      // Make sure that all facets have a consistent orientation.
      if (!FacetSign(f, i)) {
        // Flip the facet.
        std::reverse(facets.back().begin(), facets.back().end());
      }
    }
  }
}

bool ViewFEMesh::FacetSign(const Facet& f, const size_t element) const {
  std::array<double, 4> x;
  std::array<double, 4> y;
  std::array<double, 4> z;
  for (size_t i = 0; i < 3; ++i) {
    if (!m_cmp->GetNode(f[i], x[i], y[i], z[i])) return false;
  }
  // Find the element vertex that is not part of the facet.
  std::vector<size_t> nodes;
  if (!m_cmp->GetElementNodes(element, nodes, false)) return false;
  for (const auto i : nodes) {
    bool found = false;
    for (const auto j : f) {
      if (i == j) {
        found = true;
        break;
      }
    }
    if (found) continue;
    if (!m_cmp->GetNode(i, x[3], y[3], z[3])) return false;
    break;
  }
  // Compute the normal vector.
  double ax = x[1] - x[0];
  double ay = y[1] - y[0];
  double az = z[1] - z[0];
  double bx = x[2] - x[0];
  double by = y[2] - y[0];
  double bz = z[2] - z[0];
  double nx = ay * bz - az * by;
  double ny = az * bx - ax * bz;
  double nz = ax * by - ay * bx;
  // Compute the distance between the fourth point and the facet.
  double s = nx * (x[0] - x[3]) + ny * (y[0] - y[3]) + nz * (z[0] - z[3]);
  return std::signbit(s);
}

void ViewFEMesh::DrawDriftLines2d() {
  if (!m_viewDrift) return;
  // Plot a 2D projection of the drift line.
  for (const auto& driftLine : m_viewDrift->m_driftLines) {
    TGraph gr;
    if (driftLine.particle == Particle::Electron) {
      gr.SetLineColor(m_viewDrift->m_colElectron);
    } else if (driftLine.particle == Particle::Hole) {
      gr.SetLineColor(m_viewDrift->m_colHole);
    } else {
      gr.SetLineColor(m_viewDrift->m_colIon);
    }
    std::vector<float> xgr;
    std::vector<float> ygr;
    // Loop over the points.
    for (const auto& point : driftLine.points) {
      // Project this point onto the plane.
      float xp = 0., yp = 0.;
      ToPlane(point[0], point[1], point[2], xp, yp);
      // Add this point (converted to display units) if it is within the view.
      if (InView(xp, yp)) {
        xgr.push_back(ToDisplay(xp));
        ygr.push_back(ToDisplay(yp));
      }
    }
    if (!xgr.empty()) {
      gr.DrawGraph(xgr.size(), xgr.data(), ygr.data(), "lsame");
    }
  }
}

void ViewFEMesh::DrawCST(ComponentCST* cst) {
  /*The method is based on ViewFEMesh::Draw, thus the first part is copied from
   * there.
   * At the moment only x-y, x-z, and y-z are available due to the simple
   * implementation.
   * The advantage of this method is that there is no element loop and thus it
   * is much
   * faster.
   */

  // Helper struct.
  struct PolygonInfo {
    double p1[2];
    double p2[2];
    double p3[2];
    double p4[2];
    int element;
  };

  // Get the elementary cell, periodicities, and periodic copies to be drawn.
  PeriodicityInfo per;
  if (!GetPeriodicity(per)) return;
  const double mapxmin = per.xmin, mapymin = per.ymin, mapzmin = per.zmin;
  const double mapxmax = per.xmax, mapymax = per.ymax, mapzmax = per.zmax;
  const double sx = per.sx, sy = per.sy, sz = per.sz;
  // NB: like the other drawers, periodic copies are only mirrored under
  // MIRROR periodicity. (Previously this method reflected the copies also
  // for simple periodicity.)
  const int nMinX = per.nMinX, nMaxX = per.nMaxX;
  const int nMinY = per.nMinY, nMaxY = per.nMaxY;
  const int nMinZ = per.nMinZ, nMaxZ = per.nMaxZ;

  std::vector<PolygonInfo> elements;
  int nMinU = 0, nMaxU = 0, nMinV = 0, nMaxV = 0;
  double mapumin = 0., mapumax = 0., mapvmin = 0., mapvmax = 0.;
  double su = 0., sv = 0.;
  bool mirroru = false, mirrorv = false;
  double uMin, vMin, uMax, vMax;
  std::size_t n_x, n_y, n_z;
  cst->GetNumberOfMeshLines(n_x, n_y, n_z);

  const double fx = m_plane[0];
  const double fy = m_plane[1];
  const double fz = m_plane[2];
  constexpr double eps = 1.e-8;
  if (fabs(fx) < eps && fabs(fy) < eps && fabs(fz - 1.) < eps) {
    // xy view
    std::cout << m_className << "::DrawCST: Creating x-y mesh view.\n";
    // Calculate the z position.
    std::size_t i, j, z;
    const double z0 = m_plane[3] * fz;
    if (!cst->Coordinate2Index(0, 0, z0, i, j, z)) {
      std::cerr << "    Could not determine the z-index of the plane.\n";
      return;
    }
    std::cout << "    The z-index of the plane is " << z << ".\n";
    nMinU = nMinX;
    nMaxU = nMaxX;
    nMinV = nMinY;
    nMaxV = nMaxY;
    uMin = m_xMinBox;
    uMax = m_xMaxBox;
    vMin = m_yMinBox;
    vMax = m_yMaxBox;

    mapumin = mapxmin;
    mapumax = mapxmax;
    mapvmin = mapymin;
    mapvmax = mapymax;
    su = sx;
    sv = sy;
    mirroru = per.mirrorx;
    mirrorv = per.mirrory;
    for (std::size_t y = 0; y < (n_y - 1); y++) {
      for (std::size_t x = 0; x < (n_x - 1); x++) {
        auto elem = cst->Index2Element(x, y, z);
        double e_xmin, e_xmax, e_ymin, e_ymax, e_zmin, e_zmax;
        cst->GetElementBoundaries(elem, e_xmin, e_xmax, e_ymin, e_ymax, e_zmin,
                                  e_zmax);
        PolygonInfo tmp_info;
        tmp_info.element = elem;
        tmp_info.p1[0] = e_xmin;
        tmp_info.p2[0] = e_xmax;
        tmp_info.p3[0] = e_xmax;
        tmp_info.p4[0] = e_xmin;
        tmp_info.p1[1] = e_ymin;
        tmp_info.p2[1] = e_ymin;
        tmp_info.p3[1] = e_ymax;
        tmp_info.p4[1] = e_ymax;
        elements.push_back(std::move(tmp_info));
      }
    }
  } else if (fabs(fx) < eps && fabs(fy + 1.) < eps && fabs(fz) < eps) {
    // xz-view
    std::cout << m_className << "::DrawCST: Creating x-z mesh view.\n";
    // Calculate the y position.
    std::size_t i = 0, j = 0, y = 0;
    const double y0 = m_plane[3] * fy;
    if (!cst->Coordinate2Index(0, y0, 0, i, y, j)) {
      std::cerr << "    Could not determine the y-index of the plane.\n";
      return;
    }
    std::cout << "    The y-index of the plane is " << y << ".\n";

    nMinU = nMinX;
    nMaxU = nMaxX;
    nMinV = nMinZ;
    nMaxV = nMaxZ;
    uMin = m_xMinBox;
    uMax = m_xMaxBox;
    vMin = m_zMinBox;
    vMax = m_zMaxBox;

    mapumin = mapxmin;
    mapumax = mapxmax;
    mapvmin = mapzmin;
    mapvmax = mapzmax;
    su = sx;
    sv = sz;
    mirroru = per.mirrorx;
    mirrorv = per.mirrorz;
    for (std::size_t z = 0; z < (n_z - 1); z++) {
      for (std::size_t x = 0; x < (n_x - 1); x++) {
        auto elem = cst->Index2Element(x, y, z);
        double e_xmin, e_xmax, e_ymin, e_ymax, e_zmin, e_zmax;
        cst->GetElementBoundaries(elem, e_xmin, e_xmax, e_ymin, e_ymax, e_zmin,
                                  e_zmax);
        PolygonInfo tmp_info;
        tmp_info.element = elem;
        tmp_info.p1[0] = e_xmin;
        tmp_info.p2[0] = e_xmax;
        tmp_info.p3[0] = e_xmax;
        tmp_info.p4[0] = e_xmin;
        tmp_info.p1[1] = e_zmin;
        tmp_info.p2[1] = e_zmin;
        tmp_info.p3[1] = e_zmax;
        tmp_info.p4[1] = e_zmax;
        elements.push_back(std::move(tmp_info));
      }
    }
  } else if (fabs(fx + 1.) < eps && fabs(fy) < eps && fabs(fz) < eps) {
    // yz-view
    std::cout << m_className << "::DrawCST: Creating z-y mesh view.\n";
    // Calculate the x position.
    std::size_t i, j, x;
    const double x0 = m_plane[3] * fx;
    if (!cst->Coordinate2Index(x0, 0, 0, x, i, j)) {
      std::cerr << "    Could not determine the x-index of the plane.\n";
      return;
    }
    std::cout << "    The x-index of the plane is " << x << ".\n";
    nMinU = nMinZ;
    nMaxU = nMaxZ;
    nMinV = nMinY;
    nMaxV = nMaxY;
    // In this branch u = z and v = y (see the period, map, step and mirror
    // assignments below), so the view bounds must be taken from the z and y
    // box limits respectively.
    uMin = m_zMinBox;
    uMax = m_zMaxBox;
    vMin = m_yMinBox;
    vMax = m_yMaxBox;

    mapumin = mapzmin;
    mapumax = mapzmax;
    mapvmin = mapymin;
    mapvmax = mapymax;
    su = sz;
    sv = sy;
    mirroru = per.mirrorz;
    mirrorv = per.mirrory;
    for (std::size_t z = 0; z < (n_z - 1); z++) {
      for (std::size_t y = 0; y < (n_y - 1); y++) {
        auto elem = cst->Index2Element(x, y, z);
        double e_xmin, e_xmax, e_ymin, e_ymax, e_zmin, e_zmax;
        cst->GetElementBoundaries(elem, e_xmin, e_xmax, e_ymin, e_ymax, e_zmin,
                                  e_zmax);
        PolygonInfo tmp_info;
        tmp_info.element = elem;
        tmp_info.p1[0] = e_zmin;
        tmp_info.p2[0] = e_zmax;
        tmp_info.p3[0] = e_zmax;
        tmp_info.p4[0] = e_zmin;
        tmp_info.p1[1] = e_ymin;
        tmp_info.p2[1] = e_ymin;
        tmp_info.p3[1] = e_ymax;
        tmp_info.p4[1] = e_ymax;
        // Add the polygon to the mesh
        elements.push_back(std::move(tmp_info));
      }
    }
  } else {
    std::cerr << m_className << "::DrawCST:\n";
    std::cerr << "    The given plane name is not known.\n";
    std::cerr << "    Please choose one of the following: xy, xz, yz.\n";
    return;
  }

  std::cout << m_className << "::DrawCST:\n    " << elements.size()
            << " elements in the projection of the unit cell.\n";
  for (const auto& element : elements) {
    size_t mat = 0;
    bool driftmedium = false;
    if (!cst->GetElementRegion(element.element, mat, driftmedium)) continue;
    // Do not plot the drift medium.
    if (driftmedium && !m_plotMeshBorders) continue;
    // Do not create polygons for disabled materials.
    if (m_disabledMaterial[mat]) continue;
    TGraph gr;
    const short col = m_colorMap.count(mat) > 0 ? m_colorMap[mat] : 1;
    gr.SetLineColor(col);
    if (m_colorMap_fill.count(mat) > 0) {
      gr.SetFillColor(m_colorMap_fill[mat]);
    } else {
      gr.SetFillColor(col);
    }
    if (m_plotMeshBorders)
      gr.SetLineWidth(3);
    else
      gr.SetLineWidth(1);

    for (int nu = nMinU; nu <= nMaxU; nu++) {
      for (int nv = nMinV; nv <= nMaxV; nv++) {
        // Add 4 points of the square
        float tmp_u[4], tmp_v[4];
        if (mirroru && nu != 2 * (nu / 2)) {
          // nu is odd
          tmp_u[0] = mapumin + (mapumax - element.p1[0]) + su * nu;
          tmp_u[1] = mapumin + (mapumax - element.p2[0]) + su * nu;
          tmp_u[2] = mapumin + (mapumax - element.p3[0]) + su * nu;
          tmp_u[3] = mapumin + (mapumax - element.p4[0]) + su * nu;
        } else {
          // nu is even
          tmp_u[0] = element.p1[0] + su * nu;
          tmp_u[1] = element.p2[0] + su * nu;
          tmp_u[2] = element.p3[0] + su * nu;
          tmp_u[3] = element.p4[0] + su * nu;
        }
        if (mirrorv && nv != 2 * (nv / 2)) {
          tmp_v[0] = mapvmin + (mapvmax - element.p1[1]) + sv * nv;
          tmp_v[1] = mapvmin + (mapvmax - element.p2[1]) + sv * nv;
          tmp_v[2] = mapvmin + (mapvmax - element.p3[1]) + sv * nv;
          tmp_v[3] = mapvmin + (mapvmax - element.p4[1]) + sv * nv;
        } else {
          tmp_v[0] = element.p1[1] + sv * nv;
          tmp_v[1] = element.p2[1] + sv * nv;
          tmp_v[2] = element.p3[1] + sv * nv;
          tmp_v[3] = element.p4[1] + sv * nv;
        }
        // Cull cells that extend beyond the view region. Use the actual
        // min/max of the four corners: for mirrored (odd) copies the
        // reflection swaps which corner holds the min and the max, so a fixed
        // corner ordering cannot be assumed here.
        const float umin = std::min({tmp_u[0], tmp_u[1], tmp_u[2], tmp_u[3]});
        const float umax = std::max({tmp_u[0], tmp_u[1], tmp_u[2], tmp_u[3]});
        const float vmin = std::min({tmp_v[0], tmp_v[1], tmp_v[2], tmp_v[3]});
        const float vmax = std::max({tmp_v[0], tmp_v[1], tmp_v[2], tmp_v[3]});
        if (umin < uMin || umax > uMax || vmin < vMin || vmax > vMax) {
          continue;
        }
        std::string opt = "";
        if (m_plotMeshBorders || !m_fillMesh) opt += "l";
        if (m_fillMesh) opt += "f";
        opt += "same";
        // Convert the (cm) plane coordinates to display units for drawing.
        float du[4], dv[4];
        for (int c = 0; c < 4; ++c) {
          du[c] = ToDisplay(tmp_u[c]);
          dv[c] = ToDisplay(tmp_v[c]);
        }
        gr.DrawGraph(4, du, dv, opt.c_str());
      }
    }
  }
}

// Removes duplicate points and line crossings by correctly ordering
//  the points in the provided vectors.
//
//  NOTE: This is a 2D version of the BUTFLD method in Garfield.  It
//   follows the same general algorithm.
//
// TODO: there is an algorithm which always sorts points correctly using cross
// product, see IntersectPlaneArea.
void ViewFEMesh::RemoveCrossings(std::vector<double>& x,
                                 std::vector<double>& y) {
  // Determine element dimensions
  double xmin = x[0], xmax = x[0];
  double ymin = y[0], ymax = y[0];
  for (int i = 1; i < (int)x.size(); i++) {
    if (x[i] < xmin) xmin = x[i];
    if (x[i] > xmax) xmax = x[i];
    if (y[i] < ymin) ymin = y[i];
    if (y[i] > ymax) ymax = y[i];
  }

  // First remove duplicate points
  double xtol = 1e-10 * std::abs(xmax - xmin);
  double ytol = 1e-10 * std::abs(ymax - ymin);
  for (int i = 0; i < (int)x.size(); i++) {
    for (int j = i + 1; j < (int)x.size(); j++) {
      if (std::abs(x[i] - x[j]) < xtol && std::abs(y[i] - y[j]) < ytol) {
        x.erase(x.begin() + j);
        y.erase(y.begin() + j);
        j--;
      }
    }
  }

  // No crossings with 3 points or less
  if (x.size() <= 3) return;

  // Save the polygon size so it is easily accessible
  int NN = x.size();

  // Keep track of the number of attempts
  int attempts = 0;

  // Exchange points until crossings are eliminated or we have attempted NN
  // times
  bool crossings = true;
  while (crossings && (attempts < NN)) {
    // Assume we are done after this attempt.
    crossings = false;

    for (int i = 1; i <= NN; i++) {
      for (int j = i + 2; j <= NN; j++) {
        // End the j-loop if we have surpassed N and wrapped around to i
        if ((j + 1) > NN && 1 + (j % NN) >= i) break;
        // Otherwise, detect crossings and attempt to eliminate them.
        // Determine if we have a crossing.
        double xc = 0., yc = 0.;
        if (!LinesCrossed(x[(i - 1) % NN], y[(i - 1) % NN], x[i % NN],
                          y[i % NN], x[(j - 1) % NN], y[(j - 1) % NN],
                          x[j % NN], y[j % NN], xc, yc)) {
          continue;
        }
        // Swap each point from i towards j with each corresponding point
        // from j towards i.
        for (int k = 1; k <= (j - i) / 2; k++) {
          double xs = x[(i + k - 1) % NN];
          double ys = y[(i + k - 1) % NN];
          x[(i + k - 1) % NN] = x[(j - k) % NN];
          y[(i + k - 1) % NN] = y[(j - k) % NN];
          x[(j - k) % NN] = xs;
          y[(j - k) % NN] = ys;

          // Force another attempt
          crossings = true;
        }
      }  // end loop over j
    }  // end loop over i

    // Increment the number of attempts
    attempts++;

  }  // end while(crossings)

  if (attempts > NN) {
    std::cerr << m_className << "::RemoveCrossings:\n    Warning: "
              << "Maximum attempts reached. Crossings not removed.\n";
  }
}

/// Return true if the specified point is in the view region.
bool ViewFEMesh::InView(const double x, const double y) const {
  // Test whether this vertex is inside the view.
  if (m_userPlotLimits) {
    return (x >= m_xMinPlot && x <= m_xMaxPlot && y >= m_yMinPlot &&
            y <= m_yMaxPlot);
  }
  bool edge = false;
  return IsInPolygon(x, y, m_viewRegionX, m_viewRegionY, edge);
}

//
// Determines whether the line connecting points (x1,y1) and (x2,y2)
// and the line connecting points (u1,v1) and (u2,v2) cross somewhere
// between the 4 points.  Sets the crossing point in (xc, yc).
//
// Ported from Garfield function CROSSD
//
bool ViewFEMesh::LinesCrossed(double x1, double y1, double x2, double y2,
                              double u1, double v1, double u2, double v2,
                              double& xc, double& yc) const {
  // Set the tolerances.
  double xtol = 1.0e-10 * std::max({std::abs(x1), std::abs(x2), std::abs(u1),
                                    std::abs(u2)});
  double ytol = 1.0e-10 * std::max({std::abs(y1), std::abs(y2), std::abs(v1),
                                    std::abs(v2)});
  if (xtol <= 0) xtol = 1.0e-10;
  if (ytol <= 0) ytol = 1.0e-10;

  // Compute the distances and determinant (dx,dy) x (du,dv).
  double dy = y2 - y1;
  double dv = v2 - v1;
  double dx = x1 - x2;
  double du = u1 - u2;
  double det = dy * du - dx * dv;

  // Check for crossing because one of the endpoints is on both lines.
  if (OnLine(x1, y1, x2, y2, u1, v1)) {
    xc = u1;
    yc = v1;
    return true;
  } else if (OnLine(x1, y1, x2, y2, u2, v2)) {
    xc = u2;
    yc = v2;
    return true;
  } else if (OnLine(u1, v1, u2, v2, x1, y1)) {
    xc = x1;
    yc = y1;
    return true;
  } else if (OnLine(u1, v1, u2, v2, x2, y2)) {
    xc = x2;
    yc = y2;
    return true;
  }
  // Check if the lines are parallel (zero determinant).
  if (std::abs(det) < xtol * ytol) return false;
  // No special case: compute point of intersection.

  // Solve crossing equations.
  xc = (du * (x1 * y2 - x2 * y1) - dx * (u1 * v2 - u2 * v1)) / det;
  yc = ((-1 * dv) * (x1 * y2 - x2 * y1) + dy * (u1 * v2 - u2 * v1)) / det;

  // Determine if this point is on both lines.
  if (OnLine(x1, y1, x2, y2, xc, yc) && OnLine(u1, v1, u2, v2, xc, yc))
    return true;

  // The lines do not cross if we have reached this point.
  return false;
}

// Determines whether the point (u,v) lies on the line connecting
// points (x1,y1) and (x2,y2).
//
// Ported from Garfield function ONLIND
//
bool ViewFEMesh::OnLine(double x1, double y1, double x2, double y2, double u,
                        double v) const {
  // Set the tolerances
  double xtol = 1.e-10 * std::max({std::abs(x1), std::abs(x2), std::abs(u)});
  double ytol = 1.e-10 * std::max({std::abs(y1), std::abs(y2), std::abs(v)});
  if (xtol <= 0) xtol = 1.0e-10;
  if (ytol <= 0) ytol = 1.0e-10;

  // To store the coordinates of the comparison point
  double xc = 0, yc = 0;

  // Check if (u,v) is the point (x1,y1) or (x2,y2)
  if ((std::abs(x1 - u) <= xtol && std::abs(y1 - v) <= ytol) ||
      (std::abs(x2 - u) <= xtol && std::abs(y2 - v) <= ytol)) {
    return true;
  }
  // Check if the line is actually a point
  if (std::abs(x1 - x2) <= xtol && std::abs(y1 - y2) <= ytol) {
    return false;
  }
  // Choose (x1,y1) as starting point if closer to (u,v)
  if (std::abs(u - x1) + std::abs(v - y1) <
      std::abs(u - x2) + std::abs(v - y2)) {
    // Compute the component of the line from (x1,y1) to (u,v)
    // along the line from (x1,y1) to (x2,y2)
    double dpar = ((u - x1) * (x2 - x1) + (v - y1) * (y2 - y1)) /
                  ((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1));

    // Determine the point on the line to which to compare (u,v)
    if (dpar < 0.0) {
      xc = x1;
      yc = y1;
    } else if (dpar > 1.0) {
      xc = x2;
      yc = y2;
    } else {
      xc = x1 + dpar * (x2 - x1);
      yc = y1 + dpar * (y2 - y1);
    }
  } else {
    // Choose (x2,y2) as starting point if closer to (u,v)
    // Compute the component of the line from (x2,y2) to (u,v)
    //  along the line from (x2,y2) to (x1,y1)
    double dpar = ((u - x2) * (x1 - x2) + (v - y2) * (y1 - y2)) /
                  ((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1));

    // Determine the point on the line to which to compare (u,v)
    if (dpar < 0.0) {
      xc = x2;
      yc = y2;
    } else if (dpar > 1.0) {
      xc = x1;
      yc = y1;
    } else {
      xc = x2 + dpar * (x1 - x2);
      yc = y2 + dpar * (y1 - y2);
    }
  }

  // Compare the calculated point to (u,v)
  if (std::abs(u - xc) < xtol && std::abs(v - yc) < ytol) return true;

  return false;
}

// Ported from Garfield: determines the point of intersection, in planar
// coordinates, of a plane with the line connecting multiple points
// x1,y1,z1;x2,y2,z2: the world coordinates of the two points
// projMat;planeMat: the projection and plane matrices
// xMat: the resulting planar coordinates of the intersection point
bool ViewFEMesh::PlaneCut(double x1, double y1, double z1, double x2, double y2,
                          double z2, std::array<double, 3>& xMat) {
  // Set up the matrix for cutting edges not in the plane.
  const std::array<std::array<double, 3>, 3> cutMat = {
      {{m_proj[0][0], m_proj[1][0], x1 - x2},
       {m_proj[0][1], m_proj[1][1], y1 - y2},
       {m_proj[0][2], m_proj[1][2], z1 - z2}}};

  // Calculate the determinant of the cut matrix.
  const double cutDet =
      cutMat[0][0] *
          (cutMat[1][1] * cutMat[2][2] - cutMat[1][2] * cutMat[2][1]) -
      cutMat[0][1] *
          (cutMat[1][0] * cutMat[2][2] - cutMat[1][2] * cutMat[2][0]) +
      cutMat[0][2] *
          (cutMat[1][0] * cutMat[2][1] - cutMat[1][1] * cutMat[2][0]);

  // Do not proceed if the matrix is singular.
  if (std::abs(cutDet) < 1e-20) return false;

  // Set up a coordinate vector (RHS of equation).
  const std::array<double, 3> rhs = {x1 - m_proj[2][0], y1 - m_proj[2][1],
                                     z1 - m_proj[2][2]};
  // Solve using Cramer's rule.
  for (size_t i = 0; i < 3; ++i) {
    auto m = cutMat;
    for (size_t j = 0; j < 3; ++j) m[j][i] = rhs[j];
    const double det =
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
        m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
        m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    xMat[i] = det / cutDet;
  }

  // Return success if the plane point is between the two vertices.
  if (xMat[2] < 0 || xMat[2] > 1) return false;
  return true;
}

// Calculates view region and canvas dimensions based on projection plane
// and view area
bool ViewFEMesh::IntersectPlaneArea(double& xmin, double& ymin, double& xmax,
                                    double& ymax) {
  std::vector<std::array<double, 3> > intersect_points;
  m_viewRegionX.clear();
  m_viewRegionY.clear();
  // Loop over box edges
  for (int i0 = 0; i0 < 2; ++i0) {
    for (int j0 = 0; j0 < 2; ++j0) {
      for (int k0 = 0; k0 < 2; ++k0) {
        for (int i1 = i0; i1 < 2; ++i1) {
          for (int j1 = j0; j1 < 2; ++j1) {
            for (int k1 = k0; k1 < 2; ++k1) {
              if (i1 - i0 + j1 - j0 + k1 - k0 != 1) continue;
              const double x0 = i0 ? m_xMinBox : m_xMaxBox;
              const double y0 = j0 ? m_yMinBox : m_yMaxBox;
              const double z0 = k0 ? m_zMinBox : m_zMaxBox;
              const double x1 = i1 ? m_xMinBox : m_xMaxBox;
              const double y1 = j1 ? m_yMinBox : m_yMaxBox;
              const double z1 = k1 ? m_zMinBox : m_zMaxBox;
              std::array<double, 3> xMat;
              if (!PlaneCut(x0, y0, z0, x1, y1, z1, xMat)) continue;
              if (m_debug) {
                std::cout << m_className << "::IntersectPlaneArea:\n"
                          << "    Intersection of plane at (" << xMat[0]
                          << ", " << xMat[1] << ", " << xMat[2]
                          << ") with edge\n    (" << x0 << ", " << y0 << ", "
                          << z0 << ")-(" << x1 << ", " << y1 << ", " << z1
                          << ")\n";
              }
              // Do not add same points (the case when plane contains an edge)
              bool skip = false;
              for (auto& p : intersect_points) {
                const double dx = xMat[0] - p[0];
                const double dy = xMat[1] - p[1];
                if (std::hypot(dx, dy) < 1e-10) {
                  skip = true;
                  break;
                }
              }
              if (!skip) intersect_points.push_back(xMat);
            }
          }
        }
      }
    }
  }
  if (intersect_points.size() < 3) {
    std::cerr << m_className << "::IntersectPlaneArea:\n"
              << "    WARNING: Empty intersection of view plane with area.\n";
    return false;
  }
  const auto offset = intersect_points[0];
  xmin = xmax = intersect_points[0][0];
  ymin = ymax = intersect_points[0][1];
  // Remove crossings by sorting points rotation-wise.
  for (auto& p : intersect_points) {
    for (size_t i = 0; i < 3; ++i) p[i] -= offset[i];
  }
  std::sort(intersect_points.begin(), intersect_points.end(),
            [](const std::array<double, 3>& a,
               const std::array<double, 3>& b) -> bool {
              const double cross_z = a[0] * b[1] - a[1] * b[0];
              return cross_z < 0;
            });
  for (auto& p : intersect_points) {
    for (size_t i = 0; i < 3; ++i) p[i] += offset[i];
    m_viewRegionX.push_back(p[0]);
    m_viewRegionY.push_back(p[1]);
    xmin = std::min(p[0], xmin);
    ymin = std::min(p[1], ymin);
    xmax = std::max(p[0], xmax);
    ymax = std::max(p[1], ymax);
  }
  return true;
}

// Ported from Garfield (function INTERD):
// Returns true if the point (x,y) is inside of the specified polygon.
// x: the x-coordinate
// y: the y-coordinate
// px: the x-vertices of the polygon
// py: the y-vertices of the polygon
// edge: a variable set to true if the point is located on the polygon edge
bool ViewFEMesh::IsInPolygon(double x, double y, const std::vector<double>& px,
                             const std::vector<double>& py, bool& edge) const {
  // Get the number and coordinates of the polygon vertices.
  const size_t pN = px.size();

  // Handle the special case of less than 2 vertices.
  if (pN < 2) return false;
  // Handle the special case of exactly 2 vertices (a line).
  if (pN == 2) return OnLine(px[0], py[0], px[1], py[1], x, y);

  // Set the minimum and maximum coordinates of all polygon vertices.
  double px_min = px[0], py_min = py[0];
  double px_max = px[0], py_max = py[0];
  for (size_t i = 0; i < pN; i++) {
    px_min = std::min(px_min, px[i]);
    py_min = std::min(py_min, py[i]);
    px_max = std::max(px_max, px[i]);
    py_max = std::max(py_max, py[i]);
  }

  // Set the tolerances
  double xtol = 1.0e-10 * std::max(std::abs(px_min), std::abs(px_max));
  double ytol = 1.0e-10 * std::max(std::abs(py_min), std::abs(py_max));
  if (xtol <= 0) xtol = 1.0e-10;
  if (ytol <= 0) ytol = 1.0e-10;

  // If we have essentially one x value, check to see if y is in range.
  if (std::abs(px_max - px_min) < xtol) {
    edge = (y > (py_min - ytol) && y < (py_max + ytol) &&
            std::abs(px_max + px_min - 2 * x) < xtol);
    return false;
  }
  // If we have essentially one y value, check to see if x is in range.
  if (std::abs(py_max - py_min) < ytol) {
    edge = (x > (px_min - xtol) && x < (px_max + xtol) &&
            std::abs(py_max + py_min - 2 * y) < ytol);
    return false;
  }

  // Set "infinity" points.
  double xinf = px_min - std::abs(px_max - px_min);
  double yinf = py_min - std::abs(py_max - py_min);

  // Loop until successful or maximum iterations (100) reached.
  int niter = 0;
  bool done = false;
  int ncross = 0;

  while (!done && niter < 100) {
    // Assume we will finish on this loop.
    done = true;

    // Loop over all edges, counting the number of edges crossed by a line
    // extending from (x, y) to (xinf, yinf).
    ncross = 0;
    for (size_t i = 0; (done && i < pN); i++) {
      // Determine whether the point lies on the edge.
      if (OnLine(px[i % pN], py[i % pN], px[(i + 1) % pN], py[(i + 1) % pN], x,
                 y)) {
        edge = true;
        return false;
      }

      // Determine whether this edge is crossed; if so increment the counter.
      double xc = 0., yc = 0.;
      if (LinesCrossed(x, y, xinf, yinf, px[i % pN], py[i % pN],
                       px[(i + 1) % pN], py[(i + 1) % pN], xc, yc))
        ncross++;

      // Ensure this vertex is not crossed by the line from (x,y)
      //  to (xinf,yinf); if so recompute (xinf,yinf) and start over.
      if (OnLine(x, y, xinf, yinf, px[i], py[i])) {
        // Recompute (xinf,yinf).
        xinf = px_min - RndmUniform() * std::abs(px_max - xinf);
        yinf = py_min - RndmUniform() * std::abs(py_max - yinf);

        // Start over.
        done = false;
        niter++;
      }
    }
  }

  // If we failed to finish iterating, return false.
  if (niter >= 100) {
    std::cerr << m_className << "::IsInPolygon: Unable to determine whether ("
              << x << ", " << y << ") is inside a polygon. Returning false.\n";
    return false;
  }

  // Point is inside for an odd, nonzero number of crossings.
  return (ncross != 2 * (ncross / 2));
}

// Ported from Garfield (method GRCONV):
// Clip the specified polygon to the view region; return the clipped polygon.
// px: the x-vertices of the polygon
// py: the y-vertices of the polygon
// cx: to contain the x-vertices of the clipped polygon
// cy: to contain the y-vertices of the clipped polygon
void ViewFEMesh::ClipToView(std::vector<double>& px, std::vector<double>& py,
                            std::vector<double>& cx, std::vector<double>& cy) {
  // Get the number and coordinates of the polygon vertices.
  int pN = (int)px.size();

  // Clear the vectors to contain the final polygon.
  cx.clear();
  cy.clear();

  // Set up the view vertices.
  const auto& vx = m_viewRegionX;
  const auto& vy = m_viewRegionY;
  const int vN = m_viewRegionX.size();

  // Do nothing if we have less than 2 points.
  if (pN < 2) return;

  // Loop over the polygon vertices.
  for (int i = 0; i < pN; i++) {
    // Flag for skipping check for edge intersection.
    bool skip = false;

    // Loop over the view vertices.
    for (int j = 0; j < vN; j++) {
      // Determine whether this vertex lies on a view edge:
      // if so add the vertex to the final polygon.
      if (OnLine(vx[j % vN], vy[j % vN], vx[(j + 1) % vN], vy[(j + 1) % vN],
                 px[i], py[i])) {
        // Add the vertex.
        cx.push_back(px[i]);
        cy.push_back(py[i]);

        // Skip edge intersection check in this case.
        skip = true;
      }

      // Determine whether a corner of the view area lies on this edge:
      // if so add the corner to the final polygon.
      if (OnLine(px[i % pN], py[i % pN], px[(i + 1) % pN], py[(i + 1) % pN],
                 vx[j], vy[j])) {
        // Add the vertex.
        cx.push_back(vx[j]);
        cy.push_back(vy[j]);

        // Skip edge intersection check in this case.
        skip = true;
      }
    }

    // If we have not skipped the edge intersection check, look for an
    // intersection between this edge and the view edges.
    if (skip) continue;
    // Loop over the view vertices.
    for (int j = 0; j < vN; j++) {
      // Check for a crossing with this edge;
      // if one exists, add the crossing point.
      double xc = 0., yc = 0.;
      if (LinesCrossed(vx[j % vN], vy[j % vN], vx[(j + 1) % vN],
                       vy[(j + 1) % vN], px[i % pN], py[i % pN],
                       px[(i + 1) % pN], py[(i + 1) % pN], xc, yc)) {
        // Add a vertex.
        cx.push_back(xc);
        cy.push_back(yc);
      }
    }
  }

  // Find all view field vertices inside the polygon.
  for (int j = 0; j < vN; j++) {
    // Test whether this vertex is inside the polygon.
    // If so, add it to the final polygon.
    bool edge = false;
    if (IsInPolygon(vx[j], vy[j], px, py, edge)) {
      // Add the view vertex.
      cx.push_back(vx[j]);
      cy.push_back(vy[j]);
    }
  }

  // Find all polygon vertices inside the box.
  for (int i = 0; i < pN; i++) {
    // Test whether this vertex is inside the view.
    // If so, add it to the final polygon.
    bool edge = false;
    if (IsInPolygon(px[i], py[i], vx, vy, edge)) {
      // Add the polygon vertex.
      cx.push_back(px[i]);
      cy.push_back(py[i]);
    }
  }
}
}  // namespace Garfield
