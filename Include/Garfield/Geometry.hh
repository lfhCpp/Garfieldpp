#ifndef G_GEOMETRY_H
#define G_GEOMETRY_H

#include <cstddef>
#include <string>

namespace Garfield {

class Medium;
class Solid;

/// Abstract base class for geometry classes.
class Geometry {
 public:
  /// Default constructor.
  Geometry() = delete;
  /// Constructor
  Geometry(const std::string& name) : m_className(name) {}
  /// Destructor
  virtual ~Geometry() = default;

  /// Retrieve the medium at a given point.
  virtual Medium* GetMedium(const double x, const double y, const double z,
                            const bool tesselated = false) const = 0;

  /// Return the number of solids in the geometry.
  virtual std::size_t GetNumberOfSolids() const { return 0; }
  /// Get a solid from the list.
  virtual Solid* GetSolid(const std::size_t /*i*/) const { return nullptr; }
  /// Get a solid from the list, together with the associated medium.
  virtual Solid* GetSolid(const std::size_t /*i*/, Medium*& /*medium*/) const {
    return nullptr;
  }
  /// Check if a point is inside the geometry.
  virtual bool IsInside(const double x, const double y, const double z,
                        const bool tesselated = false) const = 0;

  /// Get the bounding box (envelope of the geometry).
  virtual bool GetBoundingBox(double& xmin, double& ymin, double& zmin,
                              double& xmax, double& ymax, double& zmax) = 0;

  /** Enable checks whether a drift-line step has crossed an interface
   * between an active and a non-active region, based on panels
   * describing the surfaces of the solids. Not available for all
   * geometry classes. */
  virtual bool EnableInterfaceCrossings(const bool /*on*/ = true) {
    return false;
  }
  /// Interface-crossing checks available?
  virtual bool HasInterfaceCrossings() const { return false; }
  /// Determine whether the line between two points crosses an
  /// interface between an active and a non-active region.
  virtual bool CrossedInterface(const double /*x0*/, const double /*y0*/,
                                const double /*z0*/, const double /*x1*/,
                                const double /*y1*/, const double /*z1*/,
                                double& /*xc*/, double& /*yc*/,
                                double& /*zc*/) const {
    return false;
  }

 protected:
  std::string m_className{"Geometry"};
};
}  // namespace Garfield

#endif
