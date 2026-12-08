#ifndef G_COMPONENT_NEBEM_2D_H
#define G_COMPONENT_NEBEM_2D_H

#include <cstddef>
#include <mutex>
#include <vector>

#include "Garfield/Component.hh"
#include "Garfield/InterfacePanels.hh"

namespace Garfield {

class Medium;
namespace Numerics {
namespace LinAlg {
class DenseLU;
}
}

/// Two-dimensional implementation of the nearly exact Boundary %Element Method.

class ComponentNeBem2d : public Component {
 public:
  /// Constructor
  ComponentNeBem2d();
  /// Destructor
  ~ComponentNeBem2d() = default;

  /// Set the "background" medium.
  void SetMedium(Medium* medium);

  /** Add a conducting straight-line segment.
   * \param x0,y0,x1,y1 coordinates of start and end point.
   * \param v applied potential.
   * \param ndiv number of elements in which to split the segment.
   */
  bool AddSegment(const double x0, const double y0, const double x1,
                  const double y1, const double v, const int ndiv = -1);
  /** Add a wire.
    * \param x,y centre of the wire.
    * \param d wire diameter.
    * \param v applied potential.
    * \param ntrap multiple of the wire radius within which a particle is
             considered to be trapped by the wire.
    */
  bool AddWire(const double x, const double y, const double d, const double v,
               const int ntrap = 5);
  /** Add a region bounded by a polygon.
   * \param xp,yp x/y-coordinates of the vertices of the polygon.
   * \param medium pointer to the medium associated to the region.
   * \param bctype 1: fixed voltage, 4: dielectric-dielectric interface.
   * \param v applied potential.
   * \param ndiv number of elements on each edge segment.
   */
  bool AddRegion(const std::vector<double>& xp, const std::vector<double>& yp,
                 Medium* medium, const std::size_t bctype = 4,
                 const double v = 0., const int ndiv = -1);
  void AddChargeDistribution(const double x, const double y, const double a,
                             const double b, const double rho);
  /// Set the extent of the drift region along z.
  void SetRangeZ(const double zmin, const double zmax);

  /** Discretise the geometry and compute the solution.
    * Called automatically the first time the field is evaluated; calling it
    * again recomputes the solution.
    */
  bool Initialise();

  /// Set the default number of elements per segment.
  void SetNumberOfDivisions(const std::size_t ndiv);

  void SetNumberOfCollocationPoints(const std::size_t ncoll);
  void EnableAutoResizing(const bool on = true) { m_autoSize = on; }
  void EnableRandomCollocation(const bool on = true) {
    m_randomCollocation = on;
  }
  void SetMaxNumberOfIterations(const std::size_t niter);

  /// Return the number of regions.
  std::size_t GetNumberOfRegions() const { return m_regions.size(); }
  /// Return the properties of a given region.
  bool GetRegion(const std::size_t i, std::vector<double>& xv,
                 std::vector<double>& yv, Medium*& medium, std::size_t& bctype,
                 double& v);
  /// Return the number of conducting straight-line segments.
  std::size_t GetNumberOfSegments() const { return m_segments.size(); }
  /// Return the coordinates and voltage of a given straight-line segment.
  bool GetSegment(const std::size_t i, double& x0, double& y0, double& x1,
                  double& x2, double& v) const;
  /// Return the number of wires.
  std::size_t GetNumberOfWires() const { return m_wires.size(); }
  /// Return the coordinates, diameter, potential and charge of a given wire.
  bool GetWire(const std::size_t i, double& x, double& y, double& d, double& v,
               double& q) const;
  /// Return the number of boundary elements.
  std::size_t GetNumberOfElements() const override { return m_elements.size(); }
  /// Length of the shortest boundary element (after initialisation).
  double StepSizeHint() override;
  /// Return the coordinates and charge of a given boundary element.
  bool GetElement(const std::size_t i, double& x0, double& y0, double& x1,
                  double& y1, double& q) const;

  Medium* GetMedium(const double x, const double y, const double z) override;

  void ElectricField(const double x, const double y, const double z, double& ex,
                     double& ey, double& ez, Medium*& m, int& status) override;
  void ElectricField(const double x, const double y, const double z, double& ex,
                     double& ey, double& ez, double& v, Medium*& m,
                     int& status) override;
  using Component::ElectricField;
  bool GetVoltageRange(double& vmin, double& vmax) override;

  bool GetBoundingBox(double& xmin, double& ymin, double& zmin, double& xmax,
                      double& ymax, double& zmax) override;
  bool GetElementaryCell(double& xmin, double& ymin, double& zmin, double& xmax,
                         double& ymax, double& zmax) override;

  bool CrossedWire(const double x0, const double y0, const double z0,
                   const double x1, const double y1, const double z1,
                   double& xc, double& yc, double& zc, const bool centre,
                   double& rc) override;
  bool InTrapRadius(const double q0, const double x0, const double y0,
                    const double z0, double& xw, double& yx,
                    double& rw) override;

  /** Enable checks whether a drift-line step has crossed a
   * conducting segment or an interface between regions that differ
   * in their ability to transport charge carriers. Conducting
   * segments and the edges of fixed-potential regions always
   * terminate drift lines (also zero-thickness electrodes, which the
   * end points of a step cannot detect); edges of dielectric regions
   * only if the media on the two sides differ. Wires are handled
   * separately. To be called after Initialise(). */
  bool EnableInterfaceCrossings(const bool on = true) override;
  bool HasInterfaceCrossings() const override {
    return m_useInterfaceCrossings && m_interfacePanels.IsInitialised();
  }
  bool CrossedInterface(const double x0, const double y0, const double z0,
                        const double x1, const double y1, const double z1,
                        double& xc, double& yc, double& zc) override;
  /// Return the number of interface panels.
  std::size_t GetNumberOfInterfacePanels() const {
    return m_interfacePanels.GetNumberOfPanels();
  }

 private:
  /// Guards the solution against being computed by several threads at once.
  std::mutex m_mutex;
  /// Compute the solution. The caller must hold m_mutex.
  bool ComputeSolution();
  /// Compute the solution unless it is already there. Called from the
  /// functions that evaluate the field, which run in the worker threads of
  /// the transport classes.
  bool EnsureInitialised();

  static const double InvEpsilon0;
  static const double InvTwoPiEpsilon0;

  /// Default number elements per segment.
  std::size_t m_nDivisions{5};
  std::size_t m_nCollocationPoints{1};
  bool m_autoSize{false};
  bool m_randomCollocation{false};
  std::size_t m_nMaxIterations{3};

  /// Background medium.
  Medium* m_medium{nullptr};
  /// Interface-crossing checks.
  bool m_useInterfaceCrossings{false};
  /// Interface panels (conducting segments and region edges).
  InterfacePanels m_interfacePanels;
  /// Flag whether a z-range has been defined by the user.
  bool m_useRangeZ{false};
  /// Lower z limit.
  double m_zmin{-1.};
  /// Upper z limit.
  double m_zmax{1.};
  /// Boundary condition type.
  enum BC {
    Voltage = 1,  ///< Fixed potential.
    Charge,       ///< Fixed charge density (not implemented).
    Floating,     ///< Floating conductor (not implemented).
    Dielectric    ///< Dielectric-dielectric interface.
  };
  struct Region {
    std::vector<double> xv;    ///< x-coordinates of the vertices.
    std::vector<double> yv;    ///< y-coordinates of the vertices.
    Medium* medium{nullptr};   ///< Medium associated to the region.
    std::pair<BC, double> bc;  ///< Applied boundary condition.
    std::size_t depth{0};      ///< Level in the hierarchy.
    int ndiv{0};               ///< Number of elements per edge segment.
  };
  /// Regions.
  std::vector<Region> m_regions;

  struct Segment {
    std::array<double, 2> x0;  ///< Coordinates of the start point.
    std::array<double, 2> x1;  ///< Coordinates of the end point.
    int region1{0};            ///< Inner region.
    int region2{0};            ///< Outer region.
    std::pair<BC, double> bc;  ///< Applied boundary condition.
    int ndiv{0};               ///< Number of elements.
  };
  /// User-specified conducting straight-line segments.
  std::vector<Segment> m_segments;

  struct Wire {
    double x{0.};
    double y{0.};  ///< Coordinates of the centre.
    double r{0.};  ///< Radius.
    double v{0.};  ///< Potential.
    double q{0.};  ///< Charge.
    int ntrap{0};  ///< Trap radius (in units of the wire radius).
  };
  /// Wires.
  std::vector<Wire> m_wires;

  struct Element {
    double x{0.};
    double y{0.};  ///< Coordinates of the element centre (collocation point).
    double a{0.};  ///< Half-length.
    double cphi{0.};           ///< Rotation.
    double sphi{0.};           ///< Rotation.
    double q{0.};              ///< Charge density (solution).
    std::pair<BC, double> bc;  ///< Boundary condition.
    double lambda{0.};         ///< Ratio of dielectric permittivities.
  };
  /// Straight-line boundary elements.
  std::vector<Element> m_elements;

  struct SpaceCharge {
    double x{0.};
    double y{0.};  ///< Coordinates of the centre.
    double a{0.};
    double b{0.};   ///< Half-lengths.
    double q{0.};   ///< Charge density.
    double v0{0.};  ///< Offset.
  };
  std::vector<SpaceCharge> m_spaceCharge;

  /// Split/merge overlapping segments.
  void EliminateOverlaps(std::vector<Segment>& segments);
  /// Create elements from a straight-line segment.
  bool Discretise(const Segment& segment, std::vector<Element>& elements,
                  const double lambda, const std::size_t ndiv);

  bool ComputeInfluenceMatrix(std::vector<std::vector<double> >& infmat) const;

  bool Solve(const Numerics::LinAlg::DenseLU& lu,
             const std::vector<double>& bc);
  bool CheckConvergence(const double tol, std::vector<bool>& ok);
  void SplitElement(Element& oldElement, std::vector<Element>& elements);

  /// Potential of a line segment (half-width a) in local coordinates.
  double LinePotential(const double a, const double x, const double y) const;
  /// Potential of a thin wire with radius r0.
  double WirePotential(const double r0, const double x, const double y) const;
  /// Field of a line segment (half-width a) in local coordinates.
  void LineField(const double a, const double x, const double y, double& ex,
                 double& ey) const;
  /// Field of a thin wire with radius r0.
  void WireField(const double r0, const double x, const double y, double& ex,
                 double& ey) const;

  /// Potential of a uniformly charged rectangle.
  double BoxPotential(const double a, const double b, const double x,
                      const double y, const double v0) const;
  /// Field of a uniformly charged rectangle.
  void BoxField(const double a, const double b, const double x, const double y,
                double& ex, double& ey) const;

  void Reset() override;
  void UpdatePeriodicity() override;
  /// Rotation from global to local coordinates.
  void ToLocal(const double xIn, const double yIn, const double cphi,
               const double sphi, double& xOut, double& yOut) const;
  /// Rotation from local to global coordinates.
  void ToGlobal(const double xIn, const double yIn, const double cphi,
                const double sphi, double& xOut, double& yOut) const;

  /// Evaluation of the electric field (and optionally potential).
  int Field(const double x, const double y, const double z, double& ex,
            double& ey, double& ez, double& v, Medium*& m, const bool opt);
};
}  // namespace Garfield

#endif
