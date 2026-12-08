#ifndef G_COMPONENT_POISSON_2D_H
#define G_COMPONENT_POISSON_2D_H

#include <array>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include "Garfield/ComponentFieldMap.hh"
#include "Garfield/Numerics.hh"

namespace Garfield {

/// Built-in two-dimensional Poisson solver for semiconductor sensors.
///
/// Solves the linear Poisson equation on a triangular mesh, with the
/// space charge given by the (fully ionised) net doping concentration.
/// This corresponds to the "fully depleted" approximation: free carriers
/// are not included in the space charge.
///
/// The geometry is described by polygonal regions (associated to a Medium,
/// which determines the relative permittivity) and electrodes
/// (straight-line Dirichlet boundary segments). Boundaries without
/// electrodes are treated as homogeneous Neumann boundaries (zero normal
/// field); mirror periodicities can be applied using the functions
/// of the Component base class.
///
/// The weighting potential of each electrode is computed as part of the
/// solution. Changing the bias voltages after the initialisation
/// (using SetVoltage and Solve) is cheap, since the potential is a
/// linear combination of the space-charge solution and the
/// weighting potentials.

class ComponentPoisson2d : public ComponentFieldMap {
 public:
  /// Constructor
  ComponentPoisson2d();
  /// Destructor
  ~ComponentPoisson2d();

  /** Add a region bounded by a polygon.
   * \param xv,yv coordinates of the vertices of the polygon [cm].
   * \param medium pointer to the medium associated to the region;
   *        determines the relative permittivity and (for semiconductors)
   *        whether the doping-related space charge is applied.
   * \param label optional name of the region, used to address the region
   *        when specifying the doping.
   *
   * In case of overlaps, regions added later take precedence.
   * Polygon edges should be parallel to the x- or y-axis;
   * other edges are approximated by a staircase.
   */
  bool AddRegion(const std::vector<double>& xv, const std::vector<double>& yv,
                 Medium* medium, const std::string& label = "");

  /** Add an electrode (Dirichlet boundary condition) along a
   * straight-line segment.
   * \param x0,y0,x1,y1 coordinates of start and end point [cm].
   * \param v applied potential [V].
   * \param label name of the electrode; used for setting the bias voltage
   *        and as identifier of the weighting potential.
   *
   * Segments sharing the same label form a single electrode.
   */
  bool AddElectrode(const double x0, const double y0, const double x1,
                    const double y1, const double v, const std::string& label);

  /// Set the extent of the active volume along z.
  void SetRangeZ(const double zmin, const double zmax);

  /// Set a uniform donor and acceptor concentration [cm-3] in a region.
  bool SetDoping(const std::string& region, const double nd, const double na);

  /** Add a Gaussian implant profile below a baseline segment.
   * \param x0,y0,x1,y1 start and end point of the baseline segment [cm].
   * \param peak peak concentration [cm-3] (> 0: donors, < 0: acceptors).
   * \param depth depth of the peak with respect to the baseline [cm].
   * \param sigma vertical straggle [cm].
   * \param lateral lateral straggle, as fraction of the vertical one.
   */
  void AddImplant(const double x0, const double y0, const double x1,
                  const double y1, const double peak, const double depth,
                  const double sigma, const double lateral = 0.8);

  /// Set an additional net doping concentration (Nd - Na) [cm-3]
  /// as function of x and y.
  void SetDopingProfile(std::function<double(double, double)> f);

  /** Set a fixed space-charge density as function of x and y,
   * e. g. an ion cloud in a gas detector.
   * \param f charge density [elementary charges / cm3],
   *        positive for positive charge.
   *
   * The space charge is applied in all regions, irrespective of the
   * medium (unlike the doping, which only contributes in semiconductors).
   */
  void SetSpaceCharge(std::function<double(double, double)> f);

  /** Add a fixed sheet charge along a straight-line segment,
   * e. g. oxide charge at a Si-SiO2 interface.
   * \param x0,y0,x1,y1 coordinates of start and end point [cm].
   * \param q charge density [elementary charges / cm2],
   *        positive for positive charge.
   */
  bool AddInterfaceCharge(const double x0, const double y0, const double x1,
                          const double y1, const double q);

  /// Net doping concentration (Nd - Na) [cm-3] at a given point.
  double GetDoping(const double x, const double y) const;

  /// Change the potential [V] of a named electrode.
  /// Call Solve to update the solution.
  bool SetVoltage(const std::string& label, const double v);

  /// Target mesh element size [cm] near electrode and implant edges (hmin)
  /// and in the bulk (hmax).
  void SetMeshGranularity(const double hmin, const double hmax);

  /** Switch to axisymmetric (r, z) mode.
   *
   * The geometry is then interpreted as the (r, z) half-plane of a
   * solid of revolution around the z-axis: the first coordinate of
   * AddRegion, AddElectrode etc. is the radius (r >= 0), the second
   * the coordinate along the symmetry axis. Line electrodes become
   * cylinders, cones or annular plates; sheet charges become
   * cylindrical or annular sheets; AddCharge deposits a ring of total
   * charge q [elementary charges]. Fields are evaluated at Cartesian
   * (x, y, z) positions; the orientation of the symmetry axis can be
   * chosen ('z' by default, matching e. g. the wire direction of
   * ComponentAnalyticField for combining the two components).
   * The axis r = 0 needs no boundary condition.
   * Must be called before Initialise.
   */
  void SetAxisymmetric(const bool on = true, const char axis = 'z');

  /// Set the max. number of iterations of the conjugate-gradient solver
  /// (only used with the built-in linear-algebra backend).
  void SetMaxIterations(const unsigned int n);
  /// Set the relative tolerance of the conjugate-gradient solver
  /// (only used with the built-in linear-algebra backend).
  void SetTolerance(const double eps);
  /// Select the strategy of the linear solver (see
  /// Numerics::LinAlg::SparseSPDSolver::Mode); automatic by default.
  void SetSolverMode(const Numerics::LinAlg::SparseSPDSolver::Mode mode) {
    m_solverMode = mode;
    m_ready = false;
  }
  /// Use the optional CUDA PCG solver (requires a CUDA build and GPU).
  void SetUseCudaSolver(const bool on = true) {
    m_useCudaSolver = on;
    m_ready = false;
  }

  /** Deposit a line charge (extending along z), e. g. from a
   * transported ion.
   * \param x,y position [cm].
   * \param q charge per unit depth [elementary charges / cm],
   *        positive for positive charge.
   *
   * The charge is assigned to the nodes of the containing mesh element
   * (consistent finite-element load) and contributes to the solution
   * after the next call to Solve. Charges outside the mesh are ignored
   * (return value false); charge deposited on electrode nodes is
   * considered collected. Deposited charge is discarded by Initialise.
   */
  bool AddCharge(const double x, const double y, const double q);
  /// Remove all deposited charge (the solution is updated by the next
  /// call to Solve).
  void ClearCharge();
  /// Total deposited charge [elementary charges / cm].
  double GetTotalDepositedCharge() const;

  /// Generate the mesh and compute the potential. Weighting potentials
  /// are computed lazily, on first request per electrode.
  bool Initialise();
  /// Update the solution after a bias-voltage or deposited-charge
  /// change (keeping the mesh and the factorisation): rebuilding the
  /// space-charge solution requires one linear solve; a pure bias
  /// change requires none.
  bool Solve();

  /// Compute the weighting potential of an electrode (otherwise done
  /// on the first request). Solving it up-front avoids the one-off cost
  /// during signal simulation, e. g. before starting multiple threads.
  bool RequestWeightingPotential(const std::string& label);

  void WeightingField(const double x, const double y, const double z,
                      double& wx, double& wy, double& wz,
                      const std::string& label) override;
  double WeightingPotential(const double x, const double y, const double z,
                            const std::string& label) override;
  std::vector<std::string> GetElectrodeLabels() const override;

 private:
  struct Region {
    std::vector<double> xv;   ///< x-coordinates of the vertices.
    std::vector<double> yv;   ///< y-coordinates of the vertices.
    Medium* medium{nullptr};  ///< Medium associated to the region.
    std::string label;        ///< Name of the region.
    double nd{0.};            ///< Uniform donor concentration.
    double na{0.};            ///< Uniform acceptor concentration.
  };
  std::vector<Region> m_regions;

  struct Segment {
    std::array<double, 2> p0;  ///< Coordinates of the start point.
    std::array<double, 2> p1;  ///< Coordinates of the end point.
  };
  struct Electrode {
    std::vector<Segment> segments;  ///< Boundary segments.
    double v{0.};                   ///< Applied potential.
    std::vector<size_t> nodes;      ///< Indices of the constrained nodes.
  };
  /// Electrodes, keyed by label.
  std::map<std::string, Electrode> m_electrodes;

  struct Implant {
    std::array<double, 2> p0;  ///< Coordinates of the start point.
    std::array<double, 2> p1;  ///< Coordinates of the end point.
    double peak{0.};           ///< Peak concentration.
    double depth{0.};          ///< Depth of the peak below the baseline.
    double sigma{0.};          ///< Vertical straggle.
    double lateral{0.};        ///< Lateral straggle / vertical straggle.
  };
  std::vector<Implant> m_implants;

  struct InterfaceCharge {
    std::array<double, 2> p0;  ///< Coordinates of the start point.
    std::array<double, 2> p1;  ///< Coordinates of the end point.
    double q{0.};              ///< Charge density [elementary charges / cm2].
  };
  std::vector<InterfaceCharge> m_interfaceCharges;

  /// User-defined net doping profile.
  std::function<double(double, double)> m_dopingProfile;
  /// User-defined space-charge density.
  std::function<double(double, double)> m_spaceCharge;

  /// Requested element size near electrode/implant edges.
  double m_hmin{-1.};
  /// Requested element size in the bulk.
  double m_hmax{-1.};
  /// Element size near electrode/implant edges used in the last mesh.
  double m_hminEff{-1.};
  /// Axisymmetric (r, z) mode.
  bool m_axisymmetric{false};
  /// Orientation of the symmetry axis in axisymmetric mode.
  char m_symmetryAxis{'z'};

  /// Max. number of conjugate-gradient iterations.
  unsigned int m_nMaxIterations{10000};
  /// Relative tolerance of the conjugate-gradient solver.
  double m_tolerance{1.e-9};
  /// Strategy of the linear solver.
  Numerics::LinAlg::SparseSPDSolver::Mode m_solverMode{
      Numerics::LinAlg::SparseSPDSolver::Mode::Automatic};
  bool m_useCudaSolver{false};

  /// Space-charge contribution to the potential at each node
  /// (solution with all electrodes grounded).
  std::vector<double> m_phiSpaceCharge;

  /// Linear solver, kept after the initialisation for the lazy
  /// computation of weighting potentials and for charge updates.
  std::unique_ptr<Numerics::LinAlg::SparseSPDSolver> m_solver;
  /// Static (doping, profile, sheet-charge) load vector [fC / cm].
  std::vector<double> m_staticLoad;
  /// Flags of the Dirichlet-constrained nodes.
  std::vector<bool> m_fixed;
  /// Deposited charge, assigned to the mesh nodes with the element
  /// shape functions [elementary charges / cm].
  std::vector<double> m_depositedCharge;
  /// True if the deposited charge changed since the last solve.
  bool m_chargeDirty{false};
  /// Guard for the lazy computation of weighting potentials.
  std::mutex m_wpotMutex;
  /// Guard for concurrent charge deposition.
  std::mutex m_chargeMutex;

  /// Eliminated stiffness-matrix entry coupling a free node (row)
  /// to a constrained node (col).
  struct Coupling {
    size_t row;
    size_t col;
    double val;
  };
  std::vector<Coupling> m_couplings;

  /// Index of the region containing a given point (-1 if outside).
  int FindRegion(const double x, const double y) const;
  /// Space charge density [fC / cm3] at a given point.
  double ChargeDensity(const double x, const double y) const;

  /// Generate the mesh (fills m_nodes, m_elements, m_degenerate).
  bool GenerateMesh();
  /// Compute the grid lines along one axis.
  std::vector<double> MakeGridLines(const std::vector<double>& features,
                                    const std::vector<bool>& sharp,
                                    const double hmin,
                                    const double hmax) const;
  /// Identify the nodes on the electrode segments.
  bool FindElectrodeNodes();
  /// Assemble the stiffness matrix (in compressed-sparse-row format)
  /// and the space-charge load vector, applying the Dirichlet constraints.
  void Assemble(const std::vector<bool>& fixed, std::vector<size_t>& rowStart,
                std::vector<int>& cols, std::vector<double>& vals,
                std::vector<double>& load,
                std::vector<Coupling>& couplings) const;
  /// Add the sheet-charge contributions to the load vector.
  void AssembleInterfaceCharges(std::vector<double>& load) const;
  /// Solve the Dirichlet problem for the given constrained-node values.
  bool SolveConstrained(const std::vector<double>& g,
                        const std::vector<double>& load,
                        std::vector<double>& phi) const;
  /// Compute the weighting potential of an electrode if not yet done.
  bool EnsureWeightingPotential(const std::string& label);
  /// Solve for the weighting potential of an electrode.
  bool SolveWeightingPotential(const std::string& label);
  /// Combine space-charge solution and weighting potentials into m_pot.
  void CombinePotentials();

  void Reset() override;
  /// Periodicities can be requested before the mesh has been generated;
  /// defer the update until the initialisation.
  void UpdatePeriodicity() override {
    if (!m_ready) return;
    ComponentFieldMap::UpdatePeriodicity();
  }
};
}  // namespace Garfield

#endif
