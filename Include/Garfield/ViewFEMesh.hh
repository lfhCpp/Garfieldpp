#ifndef G_VIEW_FE_MESH
#define G_VIEW_FE_MESH

#include <algorithm>
#include <array>
#include <cstddef>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "Garfield/ViewBase.hh"

class TGeoVolume;
class TGeoMedium;
class TGeoManager;

namespace Garfield {

class Component;
class ComponentCST;
class ViewDrift;

/// Draw the mesh of a field-map component.

class ViewFEMesh : public ViewBase {
 public:
  /// Default constructor.
  ViewFEMesh();
  /// Constructor.
  explicit ViewFEMesh(Component* cmp);
  explicit ViewFEMesh(std::nullptr_t) = delete;
  /// Destructor.
  ~ViewFEMesh();

  /// Set the component from which to retrieve the mesh and field.
  void SetComponent(Component* cmp);

  void SetPlane(const double fx, const double fy, const double fz,
                const double x0, const double y0, const double z0) override;
  void SetPlane(const double fx, const double fy, const double fz,
                const double x0, const double y0, const double z0,
                const double hx, const double hy, const double hz) override;

  // Axes
  void SetXaxisTitle(const std::string& xtitle) { m_xaxisTitle = xtitle; }
  void SetYaxisTitle(const std::string& ytitle) { m_yaxisTitle = ytitle; }
  void EnableAxes() { m_drawAxes = true; }
  void DisableAxes() { m_drawAxes = false; }

  /// Plot method to be called by user. In case of a 3D plot, an interactive
  /// OpenGL viewer is opened in addition to the canvas (unless \a ogl is
  /// false or in batch mode).
  bool Plot(const bool twod = true, const bool outline = false,
            const bool ogl = true);
  /// Plot the mesh in two dimensions (cut at the current viewing plane),
  /// either the individual elements (default) or only the boundaries
  /// between different materials (\a outline = true).
  bool Plot2d(const bool outline = false) { return Plot(true, outline); }
  /// Make a three-dimensional plot of the mesh, by default only of the
  /// boundaries between different materials (\a outline = true); otherwise
  /// all (tetrahedral) elements are drawn individually. An interactive
  /// OpenGL viewer is opened in addition to the canvas (unless \a ogl is
  /// false or in batch mode).
  bool Plot3d(const bool outline = true, const bool ogl = true) {
    return Plot(false, outline, ogl);
  }

  /// Element fill switch; 2D only, set false for wireframe mesh
  void SetFillMesh(const bool f) { m_fillMesh = f; }

  /// Display intersection of projection plane with viewing area
  void SetDrawViewRegion(bool do_draw) { m_drawViewRegion = do_draw; }
  bool GetDrawViewRegion(void) const { return m_drawViewRegion; }

  /// Associate a color with each element material map ID.
  /// Uses ROOT color numberings.
  void SetColor(int matID, int colorID) { m_colorMap[matID] = colorID; }
  void SetColors(const std::map<int, int>& colors) {
    for (const auto& c : colors) SetColor(c.first, c.second);
  }
  void SetFillColor(int matID, int colorID) {
    m_colorMap_fill[matID] = colorID;
  }
  void SetFillColors(const std::map<int, int>& colors) {
    for (const auto& c : colors) SetFillColor(c.first, c.second);
  }
  /// Set the optional associated ViewDrift
  void SetViewDrift(ViewDrift* vd) { m_viewDrift = vd; }

  /// Show filled mesh elements
  void SetFillMeshWithBorders() {
    m_plotMeshBorders = true;
    m_fillMesh = true;
  }

  /// Disable a material so that its mesh cells are not drawn
  void DisableMaterial(int materialID) {
    m_disabledMaterial[materialID] = true;
  }

 private:
  // Options
  bool m_fillMesh{false};

  // Intersection of viewing plane with plotted area in planar coordinates
  bool m_drawViewRegion{false};
  std::vector<double> m_viewRegionX;
  std::vector<double> m_viewRegionY;

  // Field map object
  Component* m_cmp{nullptr};

  // Optional associated ViewDrift object
  ViewDrift* m_viewDrift{nullptr};
  bool m_plotMeshBorders{false};

  // Axes
  std::string m_xaxisTitle;
  std::string m_yaxisTitle;
  bool m_drawAxes{false};

  // The color map
  std::map<int, int> m_colorMap;
  std::map<int, int> m_colorMap_fill;

  // Disabled materials -> not shown in the mesh view
  std::map<int, bool> m_disabledMaterial;

  std::vector<TGeoVolume*> m_volumes;
  std::vector<TGeoMedium*> m_media;
  // Non-owning: TGeoManager and all geometry objects created for the 3D view
  // are managed (and deleted) by ROOT.
  TGeoManager* m_geoManager{nullptr};

  // Element plotting methods
  void DrawElements2d();
  void DrawElements3d();
  void DrawCST(ComponentCST* componentCST);
  void DrawBorders2d();
  void DrawBorders3d();

  typedef std::vector<std::size_t> Facet;
  void AddFacets(
      const std::size_t i,
      const std::vector<std::vector<Facet> >& elementFacets,
      const std::map<Facet, std::vector<std::size_t> >& facetElements,
      std::vector<Facet>& facets, std::vector<bool>& done) const;
  bool FacetSign(const Facet& f, const std::size_t element) const;
  void DrawDriftLines2d();

  bool GetPlotLimits();
  // Determine the 3D bounding box (from the user settings and the extent of
  // the elementary cell of the field map).
  bool SetPlotLimits3d();

  // Elementary cell of the field map, mirror periodicities, and the range of
  // periodic copies of the cell needed to cover the current bounding box.
  struct PeriodicityInfo {
    // Extent of the elementary cell.
    double xmin = 0., ymin = 0., zmin = 0.;
    double xmax = 0., ymax = 0., zmax = 0.;
    // Dimensions of the elementary cell.
    double sx = 0., sy = 0., sz = 0.;
    // Mirror periodicity flags.
    bool mirrorx = false, mirrory = false, mirrorz = false;
    // Range of periodic copies intersecting the bounding box.
    int nMinX = 0, nMaxX = 0;
    int nMinY = 0, nMaxY = 0;
    int nMinZ = 0, nMaxZ = 0;
  };
  bool GetPeriodicity(PeriodicityInfo& per) const;

  /// Return true if the specified point is in the view region.
  bool InView(const double x, const double y) const;

  bool LinesCrossed(double x1, double y1, double x2, double y2, double u1,
                    double v1, double u2, double v2, double& xc,
                    double& yc) const;
  bool IntersectPlaneArea(double& xmin, double& ymin, double& xmax,
                          double& ymax);
  bool OnLine(double x1, double y1, double x2, double y2, double u,
              double v) const;
  void RemoveCrossings(std::vector<double>& x, std::vector<double>& y);
  bool PlaneCut(double x1, double y1, double z1, double x2, double y2,
                double z2, std::array<double, 3>& xMat);
  void ClipToView(std::vector<double>& px, std::vector<double>& py,
                  std::vector<double>& cx, std::vector<double>& cy);
  bool IsInPolygon(double x, double y, const std::vector<double>& px,
                   const std::vector<double>& py, bool& edge) const;

  void Reset();
};

}  // namespace Garfield
#endif
