#ifndef G_GEOMETRY_ROOT_H
#define G_GEOMETRY_ROOT_H

#include <TGeoManager.h>
#include <TGeoMaterial.h>

#include <cstddef>
#include <map>
#include <string>

#include "Garfield/Geometry.hh"

namespace Garfield {

/// Use a geometry defined using the ROOT TGeo package.

class GeometryRoot : public Geometry {
 public:
  /// Constructor
  GeometryRoot();
  /// Destructor
  ~GeometryRoot() = default;

  /// Set the geometry (pointer to ROOT TGeoManager).
  void SetGeometry(TGeoManager* geoman);
  /// Associate a ROOT material with a Garfield medium.
  void SetMedium(const std::size_t imat, Medium* medium);
  /// Associate a ROOT material with a Garfield medium.
  void SetMedium(const std::string& mat, Medium* medium);

  Medium* GetMedium(const double x, const double y, const double z,
                    const bool tesselated = false) const override;

  /// Get the number of materials defined in the ROOT geometry.
  std::size_t GetNumberOfMaterials();
  /// Get a pointer to the ROOT material with a given index.
  TGeoMaterial* GetMaterial(const std::size_t i);
  /// Get a pointer to the ROOT material with a given name.
  TGeoMaterial* GetMaterial(const char* name);

  bool IsInside(const double x, const double y, const double z,
                const bool tesselated = false) const override;
  bool GetBoundingBox(double& xmin, double& ymin, double& zmin, double& xmax,
                      double& ymax, double& zmax) override;

  /** Enable checks whether a drift-line step has crossed an
   * interface between an active and a non-active region. Unlike the
   * panel-based implementations, the crossings are determined using
   * the (exact) ROOT geometry navigation: the step is propagated
   * from volume boundary to volume boundary and terminated at the
   * first boundary where the ability to transport charge carriers
   * changes. */
  bool EnableInterfaceCrossings(const bool on = true) override;
  bool HasInterfaceCrossings() const override {
    return m_useInterfaceCrossings && m_geoManager;
  }
  bool CrossedInterface(const double x0, const double y0, const double z0,
                        const double x1, const double y1, const double z1,
                        double& xc, double& yc, double& zc) const override;

  /// Switch debugging and warning messages on/off.
  void EnableDebugging(const bool on = true) { m_debug = on; }

 protected:
  // ROOT geometry manager
  TGeoManager* m_geoManager{nullptr};

  // List of ROOT materials associated to Garfield media
  std::map<std::string, Medium*> m_materials;

  /// Check drift steps for interface crossings.
  bool m_useInterfaceCrossings{false};

  // Switch on/off debugging messages.
  bool m_debug{false};

  /// Return the navigator of the calling thread (created if needed).
  TGeoNavigator* Navigator() const;
  /// Return the medium associated to the material at the current
  /// position of the navigator.
  Medium* CurrentMedium(TGeoNavigator* nav) const;
};
}  // namespace Garfield

#endif
