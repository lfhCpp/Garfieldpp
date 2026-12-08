#include "Garfield/ViewGeometry.hh"

#include <TGeoArb8.h>
#include <TGeoBBox.h>
#include <TGeoBoolNode.h>
#include <TGeoCompositeShape.h>
#include <TGeoCone.h>
#include <TGeoManager.h>
#include <TGeoXtru.h>
#include <TPolyLine.h>
#include <TPolyLine3D.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <vector>

#include "Garfield/Exceptions.hh"
#include "Garfield/GeometrySimple.hh"
#include "Garfield/Medium.hh"
#include "Garfield/Solid.hh"

namespace Garfield {

ViewGeometry::ViewGeometry() : ViewBase("ViewGeometry") {}

ViewGeometry::ViewGeometry(GeometrySimple* geometry) : ViewGeometry() {
  SetGeometry(geometry);
}

void ViewGeometry::SetGeometry(GeometrySimple* geometry) {
  if (!geometry) throw Exception("::SetGeometry: Null pointer");
  m_geometry = geometry;
}

void ViewGeometry::Plot(const bool twod) {
  if (twod) {
    Plot2d();
  } else {
    Plot3d();
  }
}

void ViewGeometry::Plot3d(const bool ogl) {
  if (!m_geometry) throw Exception("Geometry is not defined");
  const auto nSolids = m_geometry->GetNumberOfSolids();
  if (nSolids == 0) throw Exception("Geometry is empty");
  // Get the bounding box.
  double xMin = 0., yMin = 0., zMin = 0.;
  double xMax = 0., yMax = 0., zMax = 0.;
  if (!m_geometry->GetBoundingBox(xMin, yMin, zMin, xMax, yMax, zMax))
    throw Exception("Cannot retrieve bounding box");
  // The TGeo geometry below is built in display units (all dimensions and node
  // translations converted from cm via ToDisplay), consistent with the view
  // box set by SetupView3d.
  ChooseLengthUnit(std::max({fabs(xMax - xMin), fabs(yMax - yMin),
                             fabs(zMax - zMin)}));
  auto pad = GetCanvas();
  pad->cd();

  // When re-plotting, drop the volume a previous call appended to the pad;
  // the geometry it belongs to is rebuilt below.
  if (m_geoManager && m_geoManager->GetTopVolume()) {
    pad->GetListOfPrimitives()->Remove(m_geoManager->GetTopVolume());
  }
  // Detach the current geometry (ours from a previous plot, or another
  // view's) before creating a new one: the TGeoManager constructor DELETES
  // the geometry gGeoManager points to, which may still be referenced by
  // primitives on some pad.
  gGeoManager = nullptr;
  m_geoManager = new TGeoManager("ViewGeometryGeoManager", "");

  TGeoMaterial* matVacuum = new TGeoMaterial("Vacuum", 0., 0., 0.);
  TGeoMedium* medVacuum = new TGeoMedium("Vacuum", 1, matVacuum);

  // Use silicon as "default" material.
  TGeoMaterial* matDefault = new TGeoMaterial("Default", 28.085, 14., 2.329);
  TGeoMedium* medDefault = new TGeoMedium("Default", 1, matDefault);

  TGeoVolume* world = m_geoManager->MakeBox(
      "World", medVacuum, ToDisplay(std::max(fabs(xMin), fabs(xMax))),
      ToDisplay(std::max(fabs(yMin), fabs(yMax))),
      ToDisplay(std::max(fabs(zMin), fabs(zMax))));
  m_geoManager->SetTopVolume(world);

  for (size_t i = 0; i < nSolids; ++i) {
    auto solid = m_geometry->GetSolid(i);
    if (!solid) {
      std::cerr << m_className << "::Plot3d:\n"
                << "    Could not get solid " << i << " from geometry.\n";
      continue;
    }
    // Get the center coordinates.
    double x0 = 0., y0 = 0., z0 = 0.;
    if (!solid->GetCentre(x0, y0, z0)) {
      std::cerr << m_className
                << "::Plot3d: Could not determine solid centre.\n";
      continue;
    }
    // Get the rotation.
    double ctheta = 1., stheta = 0.;
    double cphi = 1., sphi = 0.;
    if (!solid->GetOrientation(ctheta, stheta, cphi, sphi)) {
      std::cerr << m_className << "::Plot3d:\n"
                << "    Could not determine solid orientation.\n";
      continue;
    }
    double matrix[9] = {cphi * ctheta, -sphi, cphi * stheta,
                        sphi * ctheta, cphi,  sphi * stheta,
                        -stheta,       0,     ctheta};
    TGeoVolume* volume = nullptr;
    if (solid->IsTube()) {
      const double rt = solid->GetRadius();
      const double lz = solid->GetHalfLengthZ();
      volume = m_geoManager->MakeTube("Tube", medDefault, 0., ToDisplay(rt),
                                      ToDisplay(lz));
    } else if (solid->IsWire()) {
      const double rw = solid->GetRadius();
      const double lz = solid->GetHalfLengthZ();
      volume = m_geoManager->MakeTube("Wire", medDefault, 0., ToDisplay(rw),
                                      ToDisplay(lz));
    } else if (solid->IsBox()) {
      const double dx = solid->GetHalfLengthX();
      const double dy = solid->GetHalfLengthY();
      const double dz = solid->GetHalfLengthZ();
      volume = m_geoManager->MakeBox("Box", medDefault, ToDisplay(dx),
                                     ToDisplay(dy), ToDisplay(dz));
    } else if (solid->IsSphere()) {
      const double rmin = std::max(solid->GetInnerRadius(), 0.);
      const double rmax = solid->GetOuterRadius();
      volume = m_geoManager->MakeSphere("Sphere", medDefault, ToDisplay(rmin),
                                        ToDisplay(rmax));
    } else if (solid->IsHole()) {
      const double r1 = solid->GetLowerRadius();
      const double r2 = solid->GetUpperRadius();
      const double dx = solid->GetHalfLengthX();
      const double dy = solid->GetHalfLengthY();
      const double dz = solid->GetHalfLengthZ();
      const double lz = 10 * std::max({dx, dy, dz});
      const double rm = 0.5 * (r1 + r2);
      const double dr = 0.5 * (r2 - r1) * lz / dz;
      TGeoBBox* box = new TGeoBBox("HoleBox", ToDisplay(dx), ToDisplay(dy),
                                   ToDisplay(dz));
      TGeoCone* cone = new TGeoCone("HoleCone", ToDisplay(lz), 0,
                                    ToDisplay(rm - dr), 0, ToDisplay(rm + dr));
      TGeoCompositeShape* hole =
          new TGeoCompositeShape("Hole", new TGeoSubtraction(box, cone));
      hole->RegisterYourself();
      volume = new TGeoVolume("Hole", hole, medDefault);
    } else if (solid->IsRidge()) {
      const double dx = solid->GetHalfLengthX();
      const double dy = solid->GetHalfLengthY();
      const double dz = 0.5 * solid->GetRidgeHeight();
      const double xr = solid->GetRidgeOffset();
      volume = m_geoManager->MakeArb8("Ridge", medDefault, ToDisplay(dz));
      auto arb = (TGeoArb8*)volume->GetShape();
      arb->SetVertex(0, ToDisplay(-dx), ToDisplay(-dy));
      arb->SetVertex(1, ToDisplay(-dx), ToDisplay(+dy));
      arb->SetVertex(2, ToDisplay(+dx), ToDisplay(+dy));
      arb->SetVertex(3, ToDisplay(+dx), ToDisplay(-dy));
      arb->SetVertex(4, ToDisplay(xr), ToDisplay(-dy));
      arb->SetVertex(5, ToDisplay(xr), ToDisplay(+dy));
      arb->SetVertex(6, ToDisplay(xr), ToDisplay(+dy));
      arb->SetVertex(7, ToDisplay(xr), ToDisplay(-dy));
      z0 += dz;  // cm; z0 is converted to display units at the translation
    } else if (solid->IsExtrusion()) {
      const double dz = solid->GetHalfLengthZ();
      std::vector<double> xp;
      std::vector<double> yp;
      if (!solid->GetProfile(xp, yp)) continue;
      for (auto& v : xp) v = ToDisplay(v);
      for (auto& v : yp) v = ToDisplay(v);
      volume = m_geoManager->MakeXtru("Extrusion", medDefault, 2);
      auto xtru = (TGeoXtru*)volume->GetShape();
      xtru->DefinePolygon(xp.size(), xp.data(), yp.data());
      xtru->DefineSection(0, ToDisplay(-dz));
      xtru->DefineSection(1, ToDisplay(dz));
    } else {
      std::cerr << m_className << "::Plot3d: Unknown type of solid.\n";
      continue;
    }
    Medium* medium = m_geometry->GetMedium(x0, y0, z0);
    if (solid->GetColour() >= 0) {
      volume->SetLineColor(solid->GetColour());
    } else if (!medium) {
      volume->SetLineColor(kGreen + 2);
      volume->SetTransparency(kMaxPadTransparency);
    } else if (medium->IsGas()) {
      volume->SetLineColor(kBlue + medium->GetId());
      volume->SetTransparency(kMaxPadTransparency);
    } else if (medium->IsSemiconductor()) {
      volume->SetLineColor(kRed + medium->GetId());
      volume->SetTransparency(kMaxPadTransparency);
    } else {
      volume->SetLineColor(kViolet + medium->GetId());
      volume->SetTransparency(0);
    }
    TGeoRotation r;
    r.SetMatrix(matrix);
    TGeoTranslation t(ToDisplay(x0), ToDisplay(y0), ToDisplay(z0));
    TGeoCombiTrans* transform = new TGeoCombiTrans(t, r);
    m_geoManager->GetTopVolume()->AddNode(volume, 1, transform);
  }
  m_geoManager->CloseGeometry();
  // Establish a 3D view (reused by any overlay) so that overlaid content lines
  // up and a wireframe renders at the right scale.
  SetupView3d(xMin, yMin, zMin, xMax, yMax, zMax, true);
  // Draw on the pad (wireframe) rather than forcing the GL viewer, so that
  // overlays (field contours, drift lines) end up in the same scene.
  m_geoManager->GetTopNode()->Draw("same");
  StyleAxes3d(pad);
  // Open an interactive GL viewer (in addition to the canvas), once the
  // current plotting sequence (including any subsequent overlays) is done.
  if (ogl) AttachGLViewer(pad);
}

void ViewGeometry::Plot2d() {
  if (!m_geometry) throw Exception("Geometry is not defined");
  const auto nSolids = m_geometry->GetNumberOfSolids();
  if (nSolids == 0) throw Exception("Geometry is empty");
  // When overlaying onto an existing frame, adopt its configuration
  // (viewing plane, plot limits, display unit), unless set explicitly.
  AdoptViewConfig(GetCanvas());
  // Determine the plot limits.
  double x0 = 0., y0 = 0.;
  double x1 = 0., y1 = 0.;
  if (m_userPlotLimits) {
    x0 = m_xMinPlot;
    y0 = m_yMinPlot;
    x1 = m_xMaxPlot;
    y1 = m_yMaxPlot;
  } else if (m_userBox) {
    PlotLimitsFromUserBox(x0, y0, x1, y1);
  } else {
    std::array<double, 3> bbmin;
    std::array<double, 3> bbmax;
    if (!m_geometry->GetBoundingBox(bbmin[0], bbmin[1], bbmin[2], bbmax[0],
                                    bbmax[1], bbmax[2]))
      throw Exception("Cannot retrieve bounding box");
    PlotLimits(bbmin, bbmax, x0, y0, x1, y1);
  }

  auto canvas = GetCanvas();
  canvas->cd();
  canvas->SetTitle("Geometry");

  // Reuse an existing frame when overlaying; otherwise set the range. The
  // transparent overlay pad keeps filled content from hiding an underlying plot.
  ChooseLengthUnit(std::max(fabs(x1 - x0), fabs(y1 - y0)));
  SetupFrame(x0, y0, x1, y1, false, true);
  TPolyLine pl;
  pl.SetLineWidth(2);
  for (size_t i = 0; i < nSolids; ++i) {
    auto solid = m_geometry->GetSolid(i);
    if (!solid) continue;
    std::vector<Panel> panels;
    solid->Cut(m_proj[2][0], m_proj[2][1], m_proj[2][2], m_plane[0], m_plane[1],
               m_plane[2], panels);
    for (const auto& panel : panels) {
      const auto nv = panel.xv.size();
      if (nv < 3) continue;
      std::vector<double> xpl;
      std::vector<double> ypl;
      for (size_t j = 0; j < nv; ++j) {
        double u, v;
        ToPlaneDisplay(panel.xv[j], panel.yv[j], panel.zv[j], u, v);
        xpl.push_back(u);
        ypl.push_back(v);
      }
      xpl.push_back(xpl[0]);
      ypl.push_back(ypl[0]);
      if (panel.colour < 0) {
        pl.SetLineColor(kBlack);
      } else {
        pl.SetLineColor(panel.colour);
      }
      pl.DrawPolyLine(nv + 1, xpl.data(), ypl.data(), "same");
    }
  }
  gPad->Update();
}

void ViewGeometry::PlotPanels() {
  if (!m_geometry) throw Exception("Geometry is not defined");
  const auto nSolids = m_geometry->GetNumberOfSolids();
  if (nSolids == 0) throw Exception("Geometry is empty");
  // Get the bounding box.
  double xMin = 0., yMin = 0., zMin = 0.;
  double xMax = 0., yMax = 0., zMax = 0.;
  if (!m_geometry->GetBoundingBox(xMin, yMin, zMin, xMax, yMax, zMax))
    throw Exception("Cannot retrieve bounding box");
  auto pad = GetCanvas();
  pad->cd();

  for (size_t i = 0; i < nSolids; ++i) {
    auto solid = m_geometry->GetSolid(i);
    if (!solid) continue;
    std::vector<Panel> panels;
    if (!solid->SolidPanels(panels)) continue;
    for (const auto& panel : panels) {
      const auto nv = panel.xv.size();
      if (nv < 3) continue;
      std::vector<float> p;
      for (size_t k = 0; k < nv; ++k) {
        p.push_back(panel.xv[k]);
        p.push_back(panel.yv[k]);
        p.push_back(panel.zv[k]);
      }
      p.push_back(panel.xv[0]);
      p.push_back(panel.yv[0]);
      p.push_back(panel.zv[0]);
      TPolyLine3D pl(nv + 1, p.data());
      pl.SetLineWidth(2);
      if (panel.colour < 0) {
        pl.SetLineColor(kBlack);
      } else {
        pl.SetLineColor(panel.colour);
      }
      pl.DrawPolyLine(nv + 1, p.data(), "same");
    }
  }
  gPad->Update();
}

}  // namespace Garfield
