#ifndef G_COMPONENT_TCAD_BASE_H
#define G_COMPONENT_TCAD_BASE_H

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

#include "Garfield/Component.hh"
#include "Garfield/InterfacePanels.hh"

namespace Garfield {

class Medium;
/// Interpolation in a field map created by Sentaurus Device.

template <std::size_t N>
class ComponentTcadBase : public Component {
 public:
  /// Default constructor
  ComponentTcadBase() = delete;
  /// Constructor
  ComponentTcadBase(const std::string& name) : Component(name) {
    m_regions.reserve(10);
    m_vertices.reserve(10000);
    m_elements.reserve(10000);
  }
  /// Destructor
  virtual ~ComponentTcadBase() = default;
  /// Set the medium to be associated to a given region.
  void SetMedium(const std::size_t index, Medium* medium);
  /// Set the medium to be associated to all regions with a given material.
  void SetMedium(const std::string& material, Medium* medium);

  /** Import mesh and field map from files.
   * \param gridfilename name of the .grd file containing the mesh
   * \param datafilename name of the .dat file containing the nodal solution
   */
  bool Initialise(const std::string& gridfilename,
                  const std::string& datafilename);

  /// Import mesh and field map from a Silvaco ATHENA (.str) or ATLAS (.sta) file.
  bool InitialiseSilvaco(const std::string& filename);

  /** Import field maps defining the prompt weighting field and potential.
    * \param datfile1 .dat file containing the field map at nominal bias.
    * \param datfile2 .dat file containing the field map for a configuration
                      with the potential at the electrode to be read out
                      increased by a small voltage dv.
    * \param dv increase in electrode potential between the two field maps.
    * \param label name of the electrode
    *
    * The field maps must use the same mesh as the drift field.
    */
  bool SetWeightingField(const std::string& datfile1,
                         const std::string& datfile2, const double dv,
                         const std::string& label);

  /// Import field maps defining the prompt weighting field and potential.
  bool SetWeightingPotential(const std::string& datfile1,
                             const std::string& datfile2, const double dv,
                             const std::string& label) {
    return SetWeightingField(datfile1, datfile2, dv, label);
  }
  /// Shift the maps of weighting field/potential for a given electrode
  /// with respect to the original mesh. If the electrode does not exist
  /// yet, a new one will be added to the list.
  bool SetWeightingFieldShift(const std::string& label, const double x,
                              const double y, const double z);
  /// Import time-dependent weighting potentials at t >= 0.
  bool SetDynamicWeightingPotential(const std::string& datfile1,
                                    const std::string& datfile2,
                                    const double dv, const double t,
                                    const std::string& label);
  /// Import time-dependent weighting fields at t >= 0.
  bool SetDynamicWeightingField(const std::string& datfile1,
                                const std::string& datfile2, const double dv,
                                const double t, const std::string& label);

  /// List all currently defined regions.
  void PrintRegions() const;
  /// Get the number of regions in the device.
  /** Enable checks whether a drift-line step has crossed an
   * interface between an active and a non-active region (or the
   * mesh boundary), based on panels reconstructed from the element
   * facets. The panels are built when this function is called; call
   * it again if the periodicities, the region/medium assignments or
   * the drift-region flags are changed afterwards. */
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

  std::size_t GetNumberOfRegions() const { return m_regions.size(); }
  /// Get the name and "active volume" flag of a region.
  void GetRegion(const std::size_t ireg, std::string& name, bool& active) const;
  /// Make a region active ("driftable").
  void SetDriftRegion(const std::size_t ireg);
  /// Make a region inactive.
  void UnsetDriftRegion(const std::size_t ireg);

  std::size_t GetNumberOfElements() const override { return m_elements.size(); }
  bool GetElementNodes(const std::size_t i,
                       std::vector<std::size_t>& nodes, bool) const override;
  bool GetElementRegion(const std::size_t i, std::size_t& region,
                        bool& active) const override;
  std::size_t GetNumberOfNodes() const override { return m_vertices.size(); }

  /// Switch use of the imported velocity map on/off.
  void EnableVelocityMap(const bool on);

  /// Get the number of defect states found in the map.
  std::size_t GetNumberOfDefects() { return m_defects.size(); }

  /** Set the properties of a defect state.
   * \param i index of the defect
   * \param exsec cross-section [cm2] for electrons
   * \param hxsec cross-section [cm2] for holes
   * \param concentration defect density [cm-3]
   */
  bool SetDefect(const std::size_t i, const double exsec, const double hxsec,
                 const double concentration);
  /// List the properties of all traps in the map.
  void PrintDefects() const;

  /** Set the thermal velocities [cm / ns] of electrons and holes, used for
    * converting the defect densities and capture cross-sections to capture
    * rates. By default they are taken from the medium associated to the
    * drift region. */
  void SetThermalVelocity(const double ve, const double vh) {
    m_vThermalE = ve;
    m_vThermalH = vh;
    UpdateAttachment();
  }

  /// Use the imported impact ionisation map or not.
  void EnableAlphaMap(const bool on = true) { m_useAlphaMap = on; }

  /// Use the imported trapping map or not.
  void EnableTrapOccupationMap(const bool on = true);
  /// Use the imported lifetime map or not.
  void EnableLifetimeMap(const bool on = true);

  /// Get the electron mobility at a given point in the mesh.
  bool GetElectronMobility(const double x, const double y, const double z,
                           double& mob);
  /// Get the hole mobility at a given point in the mesh.
  bool GetHoleMobility(const double x, const double y, const double z,
                       double& mob);

  double ElectronLifetime(const double x, const double y, const double z);
  double HoleLifetime(const double x, const double y, const double z);

  void WeightingField(const double x, const double y, const double z,
                      double& wx, double& wy, double& wz,
                      const std::string& label) override;
  double WeightingPotential(const double x, const double y, const double z,
                            const std::string& label) override;
  const std::vector<double>& DelayedSignalTimes(
      const std::string& label) override;
  void DelayedWeightingField(const double x, const double y, const double z,
                             const double t, double& wx, double& wy, double& wz,
                             const std::string& label) override;
  double DelayedWeightingPotential(const double x, const double y,
                                   const double z, const double t,
                                   const std::string& label) override;

  bool GetVoltageRange(double& vmin, double& vmax) override;

  bool HasVelocityMap() const override {
    return m_useVelocityMap && !(m_eVelocity.empty() && m_hVelocity.empty());
  }
  bool ElectronVelocity(const double x, const double y, const double z,
                        double& vx, double& vy, double& vz) override;
  bool HoleVelocity(const double x, const double y, const double z, double& vx,
                    double& vy, double& vz) override;

  bool HasTownsendMap() const override {
    return m_useAlphaMap && !(m_eAlpha.empty() && m_hAlpha.empty());
  }
  bool HasAttachmentMap() const override {
    return ((m_useTrapOccMap || m_useLifetimeMap) &&
            !(m_eEta.empty() && m_hEta.empty()));
  }
  bool HasMobilityMap() const override {
    return !(m_eMobility.empty() && m_hMobility.empty());
  }
  bool HasElectronDensityMap() const override { return !m_eDensity.empty(); }
  bool HasHoleDensityMap() const override { return !m_hDensity.empty(); }
  bool ElectronDensity(const double x, const double y, const double z,
                       double& n) override;
  bool HoleDensity(const double x, const double y, const double z,
                   double& n) override;

  /** Dielectric relaxation time [ns], \f$\epsilon\epsilon_0/\sigma\f$ with
    * \f$\sigma = e(n\mu_e + p\mu_h)\f$. It is the time in which the medium
    * screens an excess charge. Where it is much shorter than the time a
    * carrier needs to move an appreciable distance -- in the quasi-neutral
    * core of an implant, say -- the carrier is in effect already collected.
    * Returns a negative value if the densities, the mobilities or the medium
    * are not available. */
  double DielectricRelaxationTime(const double x, const double y,
                                  const double z);
  bool ElectronAttachment(const double x, const double y, const double z,
                          double& eta) override;
  bool HoleAttachment(const double x, const double y, const double z,
                      double& eta) override;
  bool ElectronMobility(const double x, const double y, const double z,
                        double& mu) override;
  bool HoleMobility(const double x, const double y, const double z,
                    double& mu) override;

  bool ElectronTownsend(const double x, const double y, const double z,
                        double& alpha) override;
  bool HoleTownsend(const double x, const double y, const double z,
                    double& alpha) override;

  /** Makes a weighting potential copy of a imported map which can be translated
   * and rotated. \param label name of new electrode \param labelSource name of
   * the source electrode that will be copied \param x translation in the
   * x-direction. \param y translation in the y-direction. \param z translation
   * in the z-direction. \param alpha rotation around the x-axis. \param beta
   * rotation around the y-axis. \param gamma rotation around the z-axis.
   */
  void CopyWeightingPotential(const std::string& label,
                              const std::string& labelSource, const double x,
                              const double y, const double z,
                              const double alpha, const double beta,
                              const double gamma);

  /// Return the labels of electrodes/readouts defined for this component.
  std::vector<std::string> GetElectrodeLabels() const override;
  double GetElementLength(int i) { return m_elements[i].length; }

  std::array<double, N> GetVertex(int elem, int vert) {
    return m_vertices[m_elements[elem].vertex[vert]];
  }

  double GetElementType(int i) { return m_elements[i].type; }

  /// Enable or disable the warm-start element cache, which remembers the last
  /// element found (per thread) and tries it first on the next query. Speeds
  /// up tracking-like access; default: on. A hint only, always re-validated,
  /// so results are unchanged.
  void EnableElementSearchCache(const bool on = true) {
    m_useElementSearchCache = on;
  }
  /// Enable or disable the face-neighbour search, which on a warm-start cache
  /// miss tries the neighbours of the last element before the tree lookup.
  /// Requires the warm-start cache; default: on.
  void EnableNeighbourSearch(const bool on = true) { m_useNeighbourSearch = on; }

 protected:
  // Max. number of vertices per element
  static constexpr std::size_t nMaxVertices{4};

  // Regions
  struct Region {
    // Name of the region (from Tcad)
    std::string name;
    // Material of the region (from Tcad)
    std::string material;
    // Flag indicating if the region is active (i. e. a drift medium)
    bool drift{false};
    // Medium object associated to the region
    Medium* medium{nullptr};
  };
  std::vector<Region> m_regions;

  // Vertex coordinates [cm].
  std::vector<std::array<double, N>> m_vertices;

  // Elements
  struct Element {
    // Indices of vertices
    std::size_t vertex[nMaxVertices]{0, 0, 0, 0};
    // Type of element
    // 0: Point
    // 1: Segment (line)
    // 2: Triangle
    // 3: Rectangle
    // 4: Polygon
    // 5: Tetrahedron
    // 6: Pyramid
    // 7: Prism
    // 8: Brick
    // 9: Tetrabrick
    // 10: Polyhedron
    // In 2D, types 1 - 3 are supported.
    // In 3D, only types 2 and 5 are supported.
    std::size_t type{0};
    // Associated region
    std::size_t region{0};
    // Bounding box
    std::array<float, N> bbMin;
    std::array<float, N> bbMax;
    // Length of the elements minimal edge
    double length{0.};
  };
  std::vector<Element> m_elements;

  // Warm-start element cache and face-neighbour search (accelerate tracking).
  bool m_useElementSearchCache{true};
  bool m_useNeighbourSearch{true};
  // For each element, the neighbour across facet k (face opposite vertex k for
  // tetrahedra/triangles, edge k for rectangles), or -1 for a boundary facet.
  // Built from shared vertices in BuildNeighbourList(); consulted as a hint.
  std::vector<std::array<int, nMaxVertices>> m_neighbours;

  /// Check drift steps for interface crossings.
  bool m_useInterfaceCrossings{false};
  /// Interface panels (facets between active and non-active regions).
  InterfacePanels m_interfacePanels;

  // Potential [V] at each vertex.
  std::vector<double> m_epot;
  // Electric field [V / cm].
  std::vector<std::array<double, N>> m_efield;

  // Weighting field and potential at each vertex.
  std::map<std::string, std::vector<std::array<double, N>>> m_wfield;
  std::map<std::string, std::vector<double>> m_wpot;
  // Weighting field labels and offsets.
  std::map<std::string, std::vector<double>> m_wshift;

  // Delayed weighting field and potential.
  std::map<std::string, std::vector<std::vector<std::array<double, N>>>> m_dwf;
  std::map<std::string, std::vector<std::vector<double>>> m_dwp;
  // Times corresponding to the delayed weighting fields/potentials.
  std::map<std::string, std::vector<double>> m_dwtf;
  std::map<std::string, std::vector<double>> m_dwtp;

  struct WeightingFieldCopy {
    std::string source;  // label of the source electrode
    double rot[3][3];    // 3x3 rotation
    double trans[3];     // translation vector
  };
  std::unordered_map<std::string, WeightingFieldCopy> m_wfieldCopies;

  // Velocities [cm / ns]
  std::vector<std::array<double, N>> m_eVelocity;
  std::vector<std::array<double, N>> m_hVelocity;
  // Carrier densities [cm-3]
  std::vector<double> m_eDensity;
  std::vector<double> m_hDensity;
  // Mobilities [cm2 / (V ns)]
  std::vector<double> m_eMobility;
  std::vector<double> m_hMobility;
  // Impact ionisation coefficients [1 / cm]
  std::vector<double> m_eAlpha;
  std::vector<double> m_hAlpha;
  // Lifetimes [ns]
  std::vector<double> m_eLifetime;
  std::vector<double> m_hLifetime;
  // Trap occupations [dimensionless]
  std::vector<std::vector<float>> m_defectOcc;
  // Attachment coefficients [1 / cm]
  std::vector<double> m_eEta;
  std::vector<double> m_hEta;

  enum class DefectType { Donor = 0, Acceptor };
  struct Defect {
    /// Defect type
    DefectType type;
    /// Electron cross-section
    double xsece{0.};
    /// Hole cross-section
    double xsech{0.};
    /// Concentration
    double conc{0.};
  };
  std::vector<Defect> m_defects;

  // Thermal velocities [cm / ns]; <= 0 means "take them from the medium".
  double m_vThermalE{-1.};
  double m_vThermalH{-1.};

  // Use velocity map or not.
  bool m_useVelocityMap{false};
  // Use trap occupation probability map or not.
  bool m_useTrapOccMap{false};
  // Use lifetime map or not.
  bool m_useLifetimeMap{false};
  // Use impact ionisation map or not.
  bool m_useAlphaMap{false};

  // Bounding box.
  std::array<double, 3> m_bbMin = {{0., 0., 0.}};
  std::array<double, 3> m_bbMax = {{0., 0., 0.}};

  // Voltage range
  double m_pMin{0.};
  double m_pMax{0.};

  void UpdatePeriodicity() override;

  void Cleanup();

  static std::size_t ElementVertices(const Element& element) {
    return std::min(element.type + 1, static_cast<std::size_t>(4));
  }
  virtual bool Interpolate(const double x, const double y, const double z,
                           const std::vector<double>& field, double& f) = 0;
  virtual bool Interpolate(const double x, const double y, const double z,
                           const std::vector<std::array<double, N>>& field,
                           double& fx, double& fy, double& fz) = 0;
  virtual void FillTree() = 0;

  // Build the face/edge-neighbour adjacency (m_neighbours) from the shared
  // vertices of the elements. Called after FillTree().
  void BuildNeighbourList();
  /** Per-thread, per-instance last-found element index (warm-start hint).
    * Defined here rather than in the source file so that the owner check can
    * be inlined; resolving the thread-local itself is a call into the dynamic
    * loader on some platforms and shows up in profiles of drift-line loops.
    * Tracking which instance last owned the slot keeps two maps used on one
    * thread from feeding each other stale indices. A thread_local static
    * local in a const method is not member state, so const-correctness holds.
    * The sentinel SIZE_MAX means "no valid hint". */
  std::size_t& LastElement() const {
    struct Slot {
      const ComponentTcadBase<N>* owner;
      std::size_t last;
    };
    static thread_local Slot slot{nullptr,
                                  std::numeric_limits<std::size_t>::max()};
    if (slot.owner != this) {
      slot.owner = this;
      slot.last = std::numeric_limits<std::size_t>::max();
    }
    return slot.last;
  }

  std::size_t FindRegion(const std::string& name) const;
  void MapCoordinates(std::array<double, N>& x,
                      std::array<bool, N>& mirr) const;
  /// Reconstruct the interface panels from the element facets.
  bool BuildInterfacePanels();
  bool InBoundingBox(const std::array<double, N>& x) const {
    for (std::size_t i = 0; i < N; ++i) {
      if (x[i] < m_bbMin[i] || x[i] > m_bbMax[i]) return false;
    }
    return true;
  }
  void UpdateAttachment();
  void ComputeEtaFromLifetime();
  void ComputeEtaFromTraps();

  bool GetOffset(const std::string& label, double& dx, double& dy,
                 double& dz) const;
  bool LoadGrid(const std::string& gridfilename);
  bool LoadData(const std::string& datafilename);
  bool LoadSilvaco(const std::string& filename);
  bool ReadDataset(std::ifstream& datafile, const std::string& dataset);
  bool SetupDefects(const std::string& line);
  bool LoadWeightingField(const std::string& datafilename,
                          std::vector<std::array<double, N>>& wf,
                          std::vector<double>& wp);
};
}  // namespace Garfield
#endif
