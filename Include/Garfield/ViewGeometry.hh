#ifndef G_VIEW_GEOMETRY
#define G_VIEW_GEOMETRY

#include "Garfield/ViewBase.hh"

class TGeoManager;

namespace Garfield {

class GeometrySimple;

/// Visualize a geometry defined using the "native" shapes.

class ViewGeometry : public ViewBase {
 public:
  /// Default constructor.
  ViewGeometry();
  /// Constructor.
  explicit ViewGeometry(GeometrySimple* geometry);
  explicit ViewGeometry(std::nullptr_t) = delete;

  /// Set the geometry to be drawn.
  void SetGeometry(GeometrySimple* geometry);
  /// Draw the geometry.
  void Plot(const bool twod = false);
  /// Draw a cut through the geometry at the current viewing plane.
  void Plot2d();
  /// Draw a three-dimensional view of the geometry. An interactive OpenGL
  /// viewer is opened in addition to the canvas (unless \a ogl is false or
  /// in batch mode).
  void Plot3d(const bool ogl = true);
  /// Draw the surface panels.
  void PlotPanels();

 private:
  GeometrySimple* m_geometry{nullptr};

  TGeoManager* m_geoManager;
};
}  // namespace Garfield
#endif
