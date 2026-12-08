#ifndef G_COMPONENT_POISSON_3D_H
#define G_COMPONENT_POISSON_3D_H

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

/// Built-in three-dimensional Poisson solver.
///
/// Solves the linear Poisson equation on a tetrahedral mesh generated
/// from a graded, axis-aligned grid. The geometry is described by
/// axis-aligned boxes (associated to a Medium, which determines the
/// relative permittivity) and electrodes (axis-aligned rectangles with
/// a fixed potential). Boundaries without electrodes are treated as
/// homogeneous Neumann boundaries (zero normal field); mirror
/// periodicities can be applied using the functions of the Component
/// base class.
///
/// The weighting potential of each electrode is computed as part of
/// the solution. Changing the bias voltages after the initialisation
/// (using SetVoltage and Solve) is cheap, since the potential is a
/// linear combination of the space-charge solution and the
/// weighting potentials.

class ComponentPoisson3d : public ComponentFieldMap {
 public:
  /// Constructor
  ComponentPoisson3d();
  /// Destructor
  ~ComponentPoisson3d();

  /** Add a region bounded by an axis-aligned box.
   * \param x0,y0,z0,x1,y1,z1 opposite corners of the box [cm].
   * \param medium pointer to the medium associated to the region;
   *        determines the relative permittivity.
   * \param label optional name of the region.
   *
   * In case of overlaps, regions added later take precedence.
   */
  bool AddRegion(const double x0, const double y0, const double z0,
                 const double x1, const double y1, const double z1,
                 Medium* medium, const std::string& label = "");

  /** Add an electrode (Dirichlet boundary condition) on an
   * axis-aligned rectangle.
   * \param x0,y0,z0,x1,y1,z1 opposite corners of the rectangle [cm];
   *        the coordinates must coincide along exactly one axis
   *        (the normal direction of the rectangle).
   * \param v applied potential [V].
   * \param label name of the electrode; used for setting the bias
   *        voltage and as identifier of the weighting potential.
   *
   * Rectangles sharing the same label form a single electrode.
   */
  bool AddElectrode(const double x0, const double y0, const double z0,
                    const double x1, const double y1, const double z1,
                    const double v, const std::string& label);

  /// Set a uniform donor and acceptor concentration [cm-3] in a region.
  bool SetDoping(const std::string& region, const double nd, const double na);

  /** Add a Gaussian implant profile below an axis-aligned rectangle.
   * \param x0,y0,z0,x1,y1,z1 opposite corners of the baseline
   *        rectangle [cm]; the coordinates must coincide along exactly
   *        one axis (the normal direction).
   * \param peak peak concentration [cm-3] (> 0: donors, < 0: acceptors).
   * \param depth distance of the peak from the baseline, along the
   *        normal direction [cm].
   * \param sigma straggle along the normal direction [cm].
   * \param lateral straggle along the in-plane directions,
   *        as fraction of the normal one.
   */
  void AddImplant(const double x0, const double y0, const double z0,
                  const double x1, const double y1, const double z1,
                  const double peak, const double depth, const double sigma,
                  const double lateral = 0.8);

  /// Set an additional net doping concentration (Nd - Na) [cm-3]
  /// as function of x, y and z.
  void SetDopingProfile(std::function<double(double, double, double)> f);

  /** Set a fixed space-charge density as function of x, y and z.
   * \param f charge density [elementary charges / cm3],
   *        positive for positive charge.
   *
   * The space charge is applied in all regions, irrespective of the
   * medium (unlike the doping, which only contributes in
   * semiconductors).
   */
  void SetSpaceCharge(std::function<double(double, double, double)> f);

  /** Add a fixed sheet charge on an axis-aligned rectangle,
   * e. g. oxide charge at an interface.
   * \param x0,y0,z0,x1,y1,z1 opposite corners of the rectangle [cm];
   *        the coordinates must coincide along exactly one axis.
   * \param q charge density [elementary charges / cm2],
   *        positive for positive charge.
   */
  bool AddInterfaceCharge(const double x0, const double y0, const double z0,
                          const double x1, const double y1, const double z1,
                          const double q);

  /// Net doping concentration (Nd - Na) [cm-3] at a given point.
  double GetDoping(const double x, const double y, const double z) const;

  /// Change the potential [V] of a named electrode.
  /// Call Solve to update the solution.
  bool SetVoltage(const std::string& label, const double v);

  /// Target mesh element size [cm] near electrode edges (hmin)
  /// and in the bulk (hmax).
  void SetMeshGranularity(const double hmin, const double hmax);

  /// Set the element order: 1 (linear tetrahedra) or
  /// 2 (quadratic tetrahedra, default). Linear elements are faster
  /// and lighter but interpolate the field piecewise-constantly;
  /// they are suited to space-charge/distortion studies rather than
  /// to calculations requiring an accurate local field.
  void SetElementOrder(const unsigned int order);

  /// Set the max. number of iterations of the iterative solver.
  void SetMaxIterations(const unsigned int n);
  /// Set the relative tolerance of the iterative solver.
  void SetTolerance(const double eps);
  /// Select the strategy of the linear solver (see
  /// Numerics::LinAlg::SparseSPDSolver::Mode); automatic by default.
  void SetSolverMode(const Numerics::LinAlg::SparseSPDSolver::Mode mode) {
    m_solverMode = mode;
    m_ready = false;
  }
  /// Use the optional CUDA PCG solver (requires a CUDA build and GPU).
  /// Select before Initialise; changing the setting invalidates the mesh setup.
  void SetUseCudaSolver(const bool on = true) {
    m_useCudaSolver = on;
    m_ready = false;
  }
  /// Set the maximum number of grid cells of the generated mesh
  /// (a guard against accidentally huge meshes; default: 150000).
  void SetMaxNumberOfCells(const size_t n) {
    if (n > 0) m_maxCells = n;
  }

  /** Deposit a point charge, e. g. from a transported ion.
   * \param x,y,z position [cm].
   * \param q charge [elementary charges], positive for positive charge.
   *
   * The charge is assigned to the nodes of the containing mesh element
   * (consistent finite-element load) and contributes to the solution
   * after the next call to Solve. Charges outside the mesh are ignored
   * (return value false); charge deposited on electrode nodes is
   * considered collected and does not contribute. Deposited charge is
   * discarded by Initialise.
   */
  bool AddCharge(const double x, const double y, const double z,
                 const double q);
  /// Remove all deposited charge (the solution is updated by the next
  /// call to Solve).
  void ClearCharge();
  /// Total deposited charge [elementary charges].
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
    std::array<double, 3> p0;  ///< Lower corner.
    std::array<double, 3> p1;  ///< Upper corner.
    Medium* medium{nullptr};   ///< Medium associated to the region.
    std::string label;         ///< Name of the region.
    double nd{0.};             ///< Uniform donor concentration.
    double na{0.};             ///< Uniform acceptor concentration.
  };
  std::vector<Region> m_regions;

  struct Rectangle {
    std::array<double, 3> p0;  ///< Lower corner.
    std::array<double, 3> p1;  ///< Upper corner.
    size_t normal{0};          ///< Axis along which the extent vanishes.
  };
  struct Electrode {
    std::vector<Rectangle> rects;  ///< Boundary rectangles.
    double v{0.};                  ///< Applied potential.
    std::vector<size_t> nodes;     ///< Indices of the constrained nodes.
  };
  /// Electrodes, keyed by label.
  std::map<std::string, Electrode> m_electrodes;

  struct Implant {
    Rectangle rect;    ///< Baseline rectangle.
    double peak{0.};   ///< Peak concentration.
    double depth{0.};  ///< Distance of the peak from the baseline.
    double sigma{0.};  ///< Straggle along the normal direction.
    double lateral{0.};  ///< In-plane straggle / normal straggle.
  };
  std::vector<Implant> m_implants;

  struct InterfaceCharge {
    Rectangle rect;  ///< Rectangle carrying the charge.
    double q{0.};    ///< Charge density [elementary charges / cm2].
  };
  std::vector<InterfaceCharge> m_interfaceCharges;

  /// User-defined net doping profile.
  std::function<double(double, double, double)> m_dopingProfile;
  /// User-defined space-charge density.
  std::function<double(double, double, double)> m_spaceCharge;

  /// Requested element size near electrode edges.
  double m_hmin{-1.};
  /// Requested element size in the bulk.
  double m_hmax{-1.};
  /// Element size near electrode edges used in the last mesh.
  double m_hminEff{-1.};
  /// Element order (1: linear, 2: quadratic).
  unsigned int m_order{2};

  /// Max. number of iterations of the iterative solver.
  unsigned int m_nMaxIterations{10000};
  /// Relative tolerance of the iterative solver.
  double m_tolerance{1.e-9};
  /// Strategy of the linear solver.
  Numerics::LinAlg::SparseSPDSolver::Mode m_solverMode{
      Numerics::LinAlg::SparseSPDSolver::Mode::Automatic};
  bool m_useCudaSolver{false};
  /// Maximum number of grid cells of the generated mesh.
  size_t m_maxCells{150000};

  /// Space-charge contribution to the potential at each node
  /// (solution with all electrodes grounded).
  std::vector<double> m_phiSpaceCharge;

  /// Linear solver, kept after the initialisation for the lazy
  /// computation of weighting potentials and for charge updates.
  std::unique_ptr<Numerics::LinAlg::SparseSPDSolver> m_solver;
  /// Static (doping, profile, sheet-charge) load vector [fC].
  std::vector<double> m_staticLoad;
  /// Deposited charge, assigned to the mesh nodes with the element
  /// shape functions [elementary charges].
  std::vector<double> m_depositedCharge;
  /// True if the deposited charge changed since the last solve.
  bool m_chargeDirty{false};
  /// Guard for concurrent charge deposition.
  std::mutex m_chargeMutex;
  /// Flags of the Dirichlet-constrained nodes.
  std::vector<bool> m_fixed;
  /// Guard for the lazy computation of weighting potentials.
  std::mutex m_wpotMutex;

  /// Eliminated stiffness-matrix entry coupling a free node (row)
  /// to a constrained node (col).
  struct Coupling {
    size_t row;
    size_t col;
    double val;
  };
  std::vector<Coupling> m_couplings;

  /// Index of the region containing a given point (-1 if outside).
  int FindRegion(const double x, const double y, const double z) const;
  /// Space charge density [fC / cm3] at a given point.
  double ChargeDensity(const double x, const double y, const double z) const;

  /// Generate the mesh (fills m_nodes and m_elements).
  bool GenerateMesh();
  /// Compute the grid lines along one axis.
  std::vector<double> MakeGridLines(const std::vector<double>& features,
                                    const std::vector<bool>& sharp,
                                    const double hmin, const double hmax) const;
  /// Identify the nodes on the electrode rectangles.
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
