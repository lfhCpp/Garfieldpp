#include "Garfield/ComponentPoisson3d.hh"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <utility>

#include "Garfield/FundamentalConstants.hh"
#include "Garfield/Medium.hh"
#include "Garfield/Numerics.hh"

namespace {

/// Gradients of the barycentric coordinates of a (straight) tetrahedron
/// with corners p0..p3, and the signed determinant (6 x volume).
void BarycentricGradients(const std::array<std::array<double, 3>, 4>& p,
                          std::array<std::array<double, 3>, 4>& g,
                          double& det) {
  std::array<double, 3> b, c, d;
  for (size_t i = 0; i < 3; ++i) {
    b[i] = p[1][i] - p[0][i];
    c[i] = p[2][i] - p[0][i];
    d[i] = p[3][i] - p[0][i];
  }
  const std::array<double, 3> cxd = {c[1] * d[2] - c[2] * d[1],
                                     c[2] * d[0] - c[0] * d[2],
                                     c[0] * d[1] - c[1] * d[0]};
  const std::array<double, 3> dxb = {d[1] * b[2] - d[2] * b[1],
                                     d[2] * b[0] - d[0] * b[2],
                                     d[0] * b[1] - d[1] * b[0]};
  const std::array<double, 3> bxc = {b[1] * c[2] - b[2] * c[1],
                                     b[2] * c[0] - b[0] * c[2],
                                     b[0] * c[1] - b[1] * c[0]};
  det = b[0] * cxd[0] + b[1] * cxd[1] + b[2] * cxd[2];
  for (size_t i = 0; i < 3; ++i) {
    g[1][i] = cxd[i] / det;
    g[2][i] = dxb[i] / det;
    g[3][i] = bxc[i] / det;
    g[0][i] = -g[1][i] - g[2][i] - g[3][i];
  }
}

/// Fill an axis-aligned rectangle from two corners; exactly one axis
/// must be degenerate. Returns false otherwise.
template <typename Rect>
bool MakeRectangle(const double x0, const double y0, const double z0,
                   const double x1, const double y1, const double z1,
                   Rect& rect) {
  rect.p0 = {std::min(x0, x1), std::min(y0, y1), std::min(z0, z1)};
  rect.p1 = {std::max(x0, x1), std::max(y0, y1), std::max(z0, z1)};
  size_t nDegenerate = 0;
  for (size_t i = 0; i < 3; ++i) {
    if (rect.p1[i] - rect.p0[i] <= 0.) {
      rect.normal = i;
      ++nDegenerate;
    }
  }
  return nDegenerate == 1;
}

}  // namespace

namespace Garfield {

ComponentPoisson3d::ComponentPoisson3d() : ComponentFieldMap("Poisson3d") {
  m_is3d = true;
}

ComponentPoisson3d::~ComponentPoisson3d() = default;

bool ComponentPoisson3d::AddRegion(const double x0, const double y0,
                                   const double z0, const double x1,
                                   const double y1, const double z1,
                                   Medium* medium, const std::string& label) {
  const std::string hdr = m_className + "::AddRegion:";
  if (!medium) {
    std::cerr << hdr << " Null pointer to medium.\n";
    return false;
  }
  Region region;
  region.p0 = {std::min(x0, x1), std::min(y0, y1), std::min(z0, z1)};
  region.p1 = {std::max(x0, x1), std::max(y0, y1), std::max(z0, z1)};
  for (size_t i = 0; i < 3; ++i) {
    if (region.p1[i] - region.p0[i] <= 0.) {
      std::cerr << hdr << " Degenerate box.\n";
      return false;
    }
  }
  region.medium = medium;
  region.label = label;
  m_regions.push_back(std::move(region));
  m_ready = false;
  return true;
}

bool ComponentPoisson3d::AddElectrode(const double x0, const double y0,
                                      const double z0, const double x1,
                                      const double y1, const double z1,
                                      const double v,
                                      const std::string& label) {
  const std::string hdr = m_className + "::AddElectrode:";
  if (label.empty()) {
    std::cerr << hdr << " Empty electrode label.\n";
    return false;
  }
  Rectangle rect;
  if (!MakeRectangle(x0, y0, z0, x1, y1, z1, rect)) {
    std::cerr << hdr << "\n    The rectangle must be axis-aligned "
              << "(coordinates coinciding along exactly one axis).\n";
    return false;
  }
  if (m_electrodes.count(label) > 0 &&
      m_electrodes[label].v != v) {
    std::cerr << hdr << "\n    Potential of electrode " << label
              << " differs from the previously set value;\n    using "
              << m_electrodes[label].v << " V.\n";
  } else {
    m_electrodes[label].v = v;
  }
  m_electrodes[label].rects.push_back(std::move(rect));
  m_ready = false;
  return true;
}

bool ComponentPoisson3d::SetDoping(const std::string& region, const double nd,
                                   const double na) {
  bool found = false;
  for (auto& reg : m_regions) {
    if (reg.label != region) continue;
    reg.nd = nd;
    reg.na = na;
    found = true;
  }
  if (!found) {
    std::cerr << m_className << "::SetDoping: Unknown region " << region
              << ".\n";
    return false;
  }
  m_ready = false;
  return true;
}

void ComponentPoisson3d::AddImplant(const double x0, const double y0,
                                    const double z0, const double x1,
                                    const double y1, const double z1,
                                    const double peak, const double depth,
                                    const double sigma, const double lateral) {
  if (sigma <= 0.) {
    std::cerr << m_className << "::AddImplant: Straggle must be > 0.\n";
    return;
  }
  Implant implant;
  if (!MakeRectangle(x0, y0, z0, x1, y1, z1, implant.rect)) {
    std::cerr << m_className << "::AddImplant:\n"
              << "    The baseline rectangle must be axis-aligned "
              << "(coordinates coinciding along exactly one axis).\n";
    return;
  }
  implant.peak = peak;
  implant.depth = depth;
  implant.sigma = sigma;
  implant.lateral = std::max(lateral, 0.01);
  m_implants.push_back(std::move(implant));
  m_ready = false;
}

void ComponentPoisson3d::SetDopingProfile(
    std::function<double(double, double, double)> f) {
  m_dopingProfile = f;
  m_ready = false;
}

void ComponentPoisson3d::SetSpaceCharge(
    std::function<double(double, double, double)> f) {
  m_spaceCharge = f;
  m_ready = false;
}

bool ComponentPoisson3d::AddInterfaceCharge(const double x0, const double y0,
                                            const double z0, const double x1,
                                            const double y1, const double z1,
                                            const double q) {
  InterfaceCharge charge;
  if (!MakeRectangle(x0, y0, z0, x1, y1, z1, charge.rect)) {
    std::cerr << m_className << "::AddInterfaceCharge:\n"
              << "    The rectangle must be axis-aligned "
              << "(coordinates coinciding along exactly one axis).\n";
    return false;
  }
  charge.q = q;
  m_interfaceCharges.push_back(std::move(charge));
  m_ready = false;
  return true;
}

double ComponentPoisson3d::GetDoping(const double x, const double y,
                                     const double z) const {
  const int ireg = FindRegion(x, y, z);
  if (ireg < 0) return 0.;
  double n = m_regions[ireg].nd - m_regions[ireg].na;
  const std::array<double, 3> pt = {x, y, z};
  for (const auto& implant : m_implants) {
    const auto& rect = implant.rect;
    // Distance from the baseline plane, along the normal direction.
    const double d = std::fabs(pt[rect.normal] - rect.p0[rect.normal]);
    const double arg = (d - implant.depth) / implant.sigma;
    // Lateral roll-off beyond the edges of the baseline rectangle.
    const double sl = implant.lateral * implant.sigma * Sqrt2;
    double mask = 1.;
    for (size_t a = 0; a < 3; ++a) {
      if (a == rect.normal) continue;
      mask *= 0.5 * (erf((pt[a] - rect.p0[a]) / sl) -
                     erf((pt[a] - rect.p1[a]) / sl));
    }
    n += implant.peak * exp(-0.5 * arg * arg) * mask;
  }
  if (m_dopingProfile) n += m_dopingProfile(x, y, z);
  return n;
}

bool ComponentPoisson3d::SetVoltage(const std::string& label,
                                    const double v) {
  if (m_electrodes.count(label) == 0) {
    std::cerr << m_className << "::SetVoltage: Electrode " << label
              << " does not exist.\n";
    return false;
  }
  m_electrodes[label].v = v;
  return true;
}

void ComponentPoisson3d::SetMeshGranularity(const double hmin,
                                            const double hmax) {
  if (hmin <= 0. || hmax <= 0. || hmin > hmax) {
    std::cerr << m_className << "::SetMeshGranularity:\n"
              << "    Requirement 0 < hmin <= hmax not satisfied.\n";
    return;
  }
  m_hmin = hmin;
  m_hmax = hmax;
  m_ready = false;
}

void ComponentPoisson3d::SetElementOrder(const unsigned int order) {
  if (order != 1 && order != 2) {
    std::cerr << m_className << "::SetElementOrder:\n"
              << "    Order must be 1 (linear) or 2 (quadratic).\n";
    return;
  }
  m_order = order;
  m_ready = false;
}

void ComponentPoisson3d::SetMaxIterations(const unsigned int n) {
  if (n == 0) {
    std::cerr << m_className << "::SetMaxIterations:\n"
              << "    Number of iterations must be > 0.\n";
    return;
  }
  m_nMaxIterations = n;
}

void ComponentPoisson3d::SetTolerance(const double eps) {
  if (eps <= 0.) {
    std::cerr << m_className << "::SetTolerance:\n"
              << "    Tolerance must be > 0.\n";
    return;
  }
  m_tolerance = eps;
}

int ComponentPoisson3d::FindRegion(const double x, const double y,
                                   const double z) const {
  // Regions added later take precedence.
  const int n = m_regions.size();
  for (int i = n - 1; i >= 0; --i) {
    const auto& region = m_regions[i];
    if (x >= region.p0[0] && x <= region.p1[0] && y >= region.p0[1] &&
        y <= region.p1[1] && z >= region.p0[2] && z <= region.p1[2]) {
      return i;
    }
  }
  return -1;
}

double ComponentPoisson3d::ChargeDensity(const double x, const double y,
                                         const double z) const {
  const int ireg = FindRegion(x, y, z);
  if (ireg < 0) return 0.;
  double n = 0.;
  // Doping-related space charge is only present in semiconductors.
  if (m_regions[ireg].medium->IsSemiconductor()) n += GetDoping(x, y, z);
  // User-defined space charge is applied in all regions.
  if (m_spaceCharge) n += m_spaceCharge(x, y, z);
  // Charge density in fC / cm3.
  return ElementaryCharge * n;
}

bool ComponentPoisson3d::Initialise() {
  const std::string hdr = m_className + "::Initialise:";
  if (m_regions.empty()) {
    std::cerr << hdr << " No regions are defined.\n";
    return false;
  }
  if (m_electrodes.empty()) {
    std::cerr << hdr << " No electrodes are defined.\n";
    return false;
  }
  ComponentFieldMap::Reset();
  m_elementLength.clear();
  m_elementIndices.clear();
  m_phiSpaceCharge.clear();
  for (auto& electrode : m_electrodes) electrode.second.nodes.clear();

  m_elementType = m_order == 1 ? ElementType::LinearTetrahedron
                               : ElementType::CurvedTetrahedron;

  // Set up the materials (one per distinct medium).
  std::map<Medium*, size_t> matIndex;
  for (const auto& region : m_regions) {
    if (matIndex.count(region.medium) > 0) continue;
    Material material;
    material.eps = region.medium->GetDielectricConstant();
    material.ohm = 0.;
    material.driftmedium = region.medium->IsDriftable();
    material.medium = region.medium;
    matIndex[region.medium] = m_materials.size();
    m_materials.push_back(std::move(material));
  }

  if (!GenerateMesh()) return false;
  std::cout << hdr << "\n    Generated a mesh with " << m_nodes.size()
            << " nodes and " << m_elements.size() << " elements.\n";

  if (!FindElectrodeNodes()) return false;

  // Flag the constrained nodes.
  const size_t nNodes = m_nodes.size();
  std::vector<bool> fixed(nNodes, false);
  for (const auto& electrode : m_electrodes) {
    for (const size_t i : electrode.second.nodes) fixed[i] = true;
  }

  m_fixed = fixed;

  // Assemble the stiffness matrix and the space-charge load vector.
  std::vector<size_t> rowStart;
  std::vector<int> cols;
  std::vector<double> vals;
  std::vector<double> load(nNodes, 0.);
  m_couplings.clear();
  Assemble(fixed, rowStart, cols, vals, load, m_couplings);
  // Add the sheet-charge contributions to the load vector.
  AssembleInterfaceCharges(load);
  m_staticLoad = load;
  // Deposited charge is discarded when the mesh is rebuilt.
  m_depositedCharge.assign(nNodes, 0.);
  m_chargeDirty = false;

  // Prepare the linear solver (factorise or set up the preconditioner);
  // it is kept for the lazy computation of the weighting potentials.
  std::cout << "    Preparing the linear solver ("
            << (m_useCudaSolver ? "CUDA PCG" : Numerics::LinAlg::Backend())
            << " backend)...\n";
  m_solver = std::make_unique<Numerics::LinAlg::SparseSPDSolver>();
  m_solver->SetMode(m_solverMode);
  m_solver->SetUseCuda(m_useCudaSolver);
  // In automatic mode, prefer the iterative solver beyond 30k
  // unknowns. Benchmark (P2 tetrahedra, 80k unknowns): the
  // factorisation costs ~285 s and 0.9 GB extra and pays off only
  // after ~30 right-hand sides; at 30k the break-even is around 7,
  // matching the typical usage (potential plus a few weighting
  // fields). For long PIC loops on a large mesh, select Mode::Direct
  // explicitly (memory permitting).
  m_solver->SetDirectSizeLimit(30000);
  m_solver->SetTolerance(m_tolerance);
  m_solver->SetMaxIterations(m_nMaxIterations);
  if (!m_solver->Compute(nNodes, rowStart, cols, vals)) {
    m_solver.reset();
    return false;
  }

  // Solve for the space-charge contribution (all electrodes grounded).
  std::cout << "    Solving for the space-charge contribution...\n";
  const std::vector<double> zeros(nNodes, 0.);
  m_phiSpaceCharge.assign(nNodes, 0.);
  if (!SolveConstrained(zeros, load, m_phiSpaceCharge)) return false;

  // The weighting potentials are computed lazily, on the first request;
  // those needed at the present bias settings are triggered by
  // CombinePotentials.
  m_ready = true;
  CombinePotentials();
  Prepare();
  std::cout << "    Initialisation finished.\n";
  return true;
}

bool ComponentPoisson3d::SolveConstrained(const std::vector<double>& g,
                                          const std::vector<double>& load,
                                          std::vector<double>& phi) const {
  if (!m_solver) return false;
  const size_t nNodes = m_nodes.size();
  std::vector<double> rhs = load;
  for (const auto& coupling : m_couplings) {
    rhs[coupling.row] -= coupling.val * g[coupling.col];
  }
  for (size_t i = 0; i < nNodes; ++i) {
    if (m_fixed[i]) rhs[i] = g[i];
  }
  return m_solver->Solve(rhs, phi);
}

bool ComponentPoisson3d::EnsureWeightingPotential(const std::string& label) {
  std::lock_guard<std::mutex> lock(m_wpotMutex);
  if (m_wpot.count(label) > 0) return true;
  // Weighting-potential copies refer to a source electrode.
  if (m_wfieldCopies.count(label) > 0) {
    const std::string source = m_wfieldCopies[label].source;
    if (m_wpot.count(source) > 0) return true;
    if (m_electrodes.count(source) == 0) return false;
    // Fall through to solving the source.
    return SolveWeightingPotential(source);
  }
  if (m_electrodes.count(label) == 0) return false;
  return SolveWeightingPotential(label);
}

bool ComponentPoisson3d::SolveWeightingPotential(const std::string& label) {
  if (!m_ready || !m_solver) return false;
  std::cout << m_className << ": Solving for the weighting potential of "
            << "electrode " << label << "...\n";
  const size_t nNodes = m_nodes.size();
  std::vector<double> g(nNodes, 0.);
  for (const size_t i : m_electrodes[label].nodes) g[i] = 1.;
  const std::vector<double> zeros(nNodes, 0.);
  std::vector<double> w(nNodes, 0.);
  if (!SolveConstrained(g, zeros, w)) return false;
  m_wpot[label] = std::move(w);
  return true;
}

bool ComponentPoisson3d::RequestWeightingPotential(const std::string& label) {
  if (!m_ready) {
    std::cerr << m_className << "::RequestWeightingPotential: "
              << "Component not initialised; call Initialise first.\n";
    return false;
  }
  return EnsureWeightingPotential(label);
}

void ComponentPoisson3d::WeightingField(const double x, const double y,
                                        const double z, double& wx, double& wy,
                                        double& wz, const std::string& label) {
  EnsureWeightingPotential(label);
  ComponentFieldMap::WeightingField(x, y, z, wx, wy, wz, label);
}

double ComponentPoisson3d::WeightingPotential(const double x, const double y,
                                              const double z,
                                              const std::string& label) {
  EnsureWeightingPotential(label);
  return ComponentFieldMap::WeightingPotential(x, y, z, label);
}

std::vector<std::string> ComponentPoisson3d::GetElectrodeLabels() const {
  std::vector<std::string> labels;
  labels.reserve(m_electrodes.size() + m_wfieldCopies.size());
  for (const auto& electrode : m_electrodes) labels.push_back(electrode.first);
  for (const auto& kv : m_wfieldCopies) labels.push_back(kv.first);
  return labels;
}

bool ComponentPoisson3d::Solve() {
  if (!m_ready) {
    std::cerr << m_className << "::Solve: "
              << "Component not initialised; call Initialise first.\n";
    return false;
  }
  if (m_chargeDirty) {
    // Rebuild the space-charge solution, including the deposited
    // charge (one linear solve; the matrix is unchanged).
    const size_t nNodes = m_nodes.size();
    std::vector<double> load = m_staticLoad;
    for (size_t i = 0; i < nNodes; ++i) {
      // The consistent load of a point charge placed at a node is the
      // charge itself (all other shape functions vanish there).
      if (m_depositedCharge[i] != 0.) {
        load[i] += ElementaryCharge * m_depositedCharge[i];
      }
    }
    const std::vector<double> zeros(nNodes, 0.);
    if (!SolveConstrained(zeros, load, m_phiSpaceCharge)) return false;
    m_chargeDirty = false;
  }
  CombinePotentials();
  return true;
}

bool ComponentPoisson3d::AddCharge(const double x, const double y,
                                   const double z, const double q) {
  if (!m_ready) return false;
  // Locate the mesh element (the warm-start cache makes sequential
  // deposits along a track fast).
  double t1 = 0., t2 = 0., t3 = 0., t4 = 0.;
  double jac[4][4];
  double det = 0.;
  const int imap = FindElement13(x, y, z, t1, t2, t3, t4, jac, det);
  if (imap < 0) return false;
  // Consistent load: assign the charge to the element nodes with the
  // shape-function values at the charge position.
  const auto& element = m_elements[imap];
  const std::array<double, 4> t = {t1, t2, t3, t4};
  std::lock_guard<std::mutex> lock(m_chargeMutex);
  if (m_order == 1) {
    for (size_t a = 0; a < 4; ++a) {
      m_depositedCharge[element.emap[a]] += q * t[a];
    }
  } else {
    for (size_t a = 0; a < 4; ++a) {
      m_depositedCharge[element.emap[a]] += q * t[a] * (2. * t[a] - 1.);
    }
    constexpr std::array<std::array<size_t, 2>, 6> edges = {{
        {{0, 1}}, {{0, 2}}, {{0, 3}}, {{1, 2}}, {{1, 3}}, {{2, 3}}}};
    for (size_t e = 0; e < 6; ++e) {
      m_depositedCharge[element.emap[4 + e]] +=
          q * 4. * t[edges[e][0]] * t[edges[e][1]];
    }
  }
  m_chargeDirty = true;
  return true;
}

void ComponentPoisson3d::ClearCharge() {
  std::lock_guard<std::mutex> lock(m_chargeMutex);
  std::fill(m_depositedCharge.begin(), m_depositedCharge.end(), 0.);
  m_chargeDirty = true;
}

double ComponentPoisson3d::GetTotalDepositedCharge() const {
  double sum = 0.;
  for (const double q : m_depositedCharge) sum += q;
  return sum;
}

void ComponentPoisson3d::CombinePotentials() {
  const size_t nNodes = m_nodes.size();
  m_pot = m_phiSpaceCharge;
  for (const auto& electrode : m_electrodes) {
    const double v = electrode.second.v;
    if (v == 0.) continue;
    if (!EnsureWeightingPotential(electrode.first)) continue;
    const auto& w = m_wpot[electrode.first];
    for (size_t i = 0; i < nNodes; ++i) m_pot[i] += v * w[i];
  }
  m_mapvmin = *std::min_element(m_pot.begin(), m_pot.end());
  m_mapvmax = *std::max_element(m_pot.begin(), m_pot.end());
}

bool ComponentPoisson3d::GenerateMesh() {
  const std::string hdr = m_className + "::GenerateMesh:";
  // Determine the bounding box of the geometry.
  std::array<double, 3> pmin = m_regions.front().p0;
  std::array<double, 3> pmax = m_regions.front().p1;
  for (const auto& region : m_regions) {
    for (size_t i = 0; i < 3; ++i) {
      pmin[i] = std::min(pmin[i], region.p0[i]);
      pmax[i] = std::max(pmax[i], region.p1[i]);
    }
  }
  // Default mesh granularity.
  double hmax = m_hmax;
  double hmin = m_hmin;
  const double extent = std::max(
      {pmax[0] - pmin[0], pmax[1] - pmin[1], pmax[2] - pmin[2]});
  if (hmax <= 0.) hmax = extent / 20.;
  if (hmin <= 0.) hmin = 0.25 * hmax;
  m_hminEff = hmin;

  // Collect the feature coordinates along each axis.
  // Electrode edges attract refinement ("sharp" planes).
  std::array<std::vector<double>, 3> features;
  std::array<std::vector<bool>, 3> sharp;
  for (const auto& region : m_regions) {
    for (size_t i = 0; i < 3; ++i) {
      features[i].push_back(region.p0[i]);
      features[i].push_back(region.p1[i]);
      sharp[i].push_back(false);
      sharp[i].push_back(false);
    }
  }
  for (const auto& electrode : m_electrodes) {
    for (const auto& rect : electrode.second.rects) {
      for (size_t i = 0; i < 3; ++i) {
        features[i].push_back(rect.p0[i]);
        features[i].push_back(rect.p1[i]);
        sharp[i].push_back(true);
        sharp[i].push_back(true);
      }
    }
  }
  std::array<std::vector<double>, 3> lines;
  for (size_t i = 0; i < 3; ++i) {
    lines[i] = MakeGridLines(features[i], sharp[i], hmin, hmax);
    if (lines[i].size() < 2) {
      std::cerr << hdr << " Grid generation failed.\n";
      return false;
    }
  }
  const size_t nx = lines[0].size();
  const size_t ny = lines[1].size();
  const size_t nz = lines[2].size();
  if ((nx - 1) * (ny - 1) * (nz - 1) > m_maxCells) {
    std::cerr << hdr << "\n    Mesh would have more than " << m_maxCells
              << " cells (" << 6 * m_maxCells << " tetrahedra);\n"
              << "    increase the mesh granularity or the cell limit "
              << "(SetMaxNumberOfCells).\n";
    return false;
  }

  // Create the corner nodes of the cells that are inside the geometry
  // and split each cell into six tetrahedra (Kuhn split; conforming
  // because all cells use the same main diagonal).
  std::vector<int> cornerId(nx * ny * nz, -1);
  auto getCorner = [&](const size_t i, const size_t j, const size_t k) {
    const size_t l = (k * ny + j) * nx + i;
    if (cornerId[l] < 0) {
      Node node;
      node.x = lines[0][i];
      node.y = lines[1][j];
      node.z = lines[2][k];
      cornerId[l] = m_nodes.size();
      m_nodes.push_back(std::move(node));
    }
    return cornerId[l];
  };
  // Midside nodes (order 2), keyed by the pair of corner nodes.
  std::map<std::pair<int, int>, int> midside;
  auto getMidside = [&](int n0, int n1) {
    if (n0 > n1) std::swap(n0, n1);
    const auto key = std::make_pair(n0, n1);
    const auto it = midside.find(key);
    if (it != midside.end()) return it->second;
    Node node;
    node.x = 0.5 * (m_nodes[n0].x + m_nodes[n1].x);
    node.y = 0.5 * (m_nodes[n0].y + m_nodes[n1].y);
    node.z = 0.5 * (m_nodes[n0].z + m_nodes[n1].z);
    const int id = m_nodes.size();
    m_nodes.push_back(std::move(node));
    midside[key] = id;
    return id;
  };
  auto addTet = [&](const int n0, const int n1, const int n2, const int n3,
                    const size_t imat) {
    Element element;
    element.matmap = imat;
    element.emap[0] = n0;
    element.emap[1] = n1;
    element.emap[2] = n2;
    element.emap[3] = n3;
    if (m_order == 2) {
      // Midside nodes, in the order used by the base class:
      // (0,1), (0,2), (0,3), (1,2), (1,3), (2,3).
      element.emap[4] = getMidside(n0, n1);
      element.emap[5] = getMidside(n0, n2);
      element.emap[6] = getMidside(n0, n3);
      element.emap[7] = getMidside(n1, n2);
      element.emap[8] = getMidside(n1, n3);
      element.emap[9] = getMidside(n2, n3);
    }
    m_elements.push_back(std::move(element));
    m_degenerate.push_back(false);
  };
  std::map<Medium*, size_t> matIndex;
  for (size_t k = 0; k < m_materials.size(); ++k) {
    matIndex[m_materials[k].medium] = k;
  }
  for (size_t i = 0; i + 1 < nx; ++i) {
    for (size_t j = 0; j + 1 < ny; ++j) {
      for (size_t k = 0; k + 1 < nz; ++k) {
        const double xc = 0.5 * (lines[0][i] + lines[0][i + 1]);
        const double yc = 0.5 * (lines[1][j] + lines[1][j + 1]);
        const double zc = 0.5 * (lines[2][k] + lines[2][k + 1]);
        const int ireg = FindRegion(xc, yc, zc);
        if (ireg < 0) continue;
        const size_t imat = matIndex[m_regions[ireg].medium];
        // Cell corners (index = i + 2 j + 4 k pattern).
        const int c000 = getCorner(i, j, k);
        const int c100 = getCorner(i + 1, j, k);
        const int c010 = getCorner(i, j + 1, k);
        const int c110 = getCorner(i + 1, j + 1, k);
        const int c001 = getCorner(i, j, k + 1);
        const int c101 = getCorner(i + 1, j, k + 1);
        const int c011 = getCorner(i, j + 1, k + 1);
        const int c111 = getCorner(i + 1, j + 1, k + 1);
        // Kuhn split: six tetrahedra sharing the main diagonal.
        addTet(c000, c100, c110, c111, imat);
        addTet(c000, c100, c101, c111, imat);
        addTet(c000, c010, c110, c111, imat);
        addTet(c000, c010, c011, c111, imat);
        addTet(c000, c001, c101, c111, imat);
        addTet(c000, c001, c011, c111, imat);
      }
    }
  }
  if (m_elements.empty()) {
    std::cerr << hdr << " No elements inside the geometry.\n";
    return false;
  }
  return true;
}

std::vector<double> ComponentPoisson3d::MakeGridLines(
    const std::vector<double>& features, const std::vector<bool>& sharp,
    const double hmin, const double hmax) const {
  // Sort the feature planes, merging coincident ones.
  std::vector<size_t> index(features.size());
  std::iota(index.begin(), index.end(), 0);
  std::sort(index.begin(), index.end(), [&](const size_t i, const size_t j) {
    return features[i] < features[j];
  });
  const double tol =
      1.e-9 * std::max(1., features[index.back()] - features[index.front()]);
  std::vector<double> lines;
  std::vector<bool> isSharp;
  for (const size_t i : index) {
    if (!lines.empty() && features[i] - lines.back() < tol) {
      isSharp.back() = isSharp.back() || sharp[i];
      continue;
    }
    lines.push_back(features[i]);
    isSharp.push_back(sharp[i]);
  }
  // Subdivide the intervals between adjacent feature planes.
  std::vector<double> out;
  const size_t n = lines.size();
  for (size_t i = 0; i < n; ++i) {
    out.push_back(lines[i]);
    if (i + 1 == n) break;
    const double ha = isSharp[i] ? hmin : hmax;
    const double hb = isSharp[i + 1] ? hmin : hmax;
    const auto interior =
        Numerics::Subdivide(lines[i], lines[i + 1], ha, hb, hmax);
    out.insert(out.end(), interior.begin(), interior.end());
  }
  return out;
}

bool ComponentPoisson3d::FindElectrodeNodes() {
  const std::string hdr = m_className + "::FindElectrodeNodes:";
  const size_t nNodes = m_nodes.size();
  std::vector<std::string> owner(nNodes, "");
  for (auto& electrode : m_electrodes) {
    for (const auto& rect : electrode.second.rects) {
      // Nodes on grid planes coincide with the electrode rectangles up
      // to floating-point rounding; keep the tolerance well below the
      // minimum node spacing.
      double minExtent = m_hminEff;
      for (size_t a = 0; a < 3; ++a) {
        if (a == rect.normal) continue;
        minExtent = std::min(minExtent, rect.p1[a] - rect.p0[a]);
      }
      const double tol = 1.e-4 * minExtent + 1.e-12;
      for (size_t i = 0; i < nNodes; ++i) {
        const std::array<double, 3> x = {m_nodes[i].x, m_nodes[i].y,
                                         m_nodes[i].z};
        if (std::fabs(x[rect.normal] - rect.p0[rect.normal]) > tol) continue;
        bool inside = true;
        for (size_t a = 0; a < 3; ++a) {
          if (a == rect.normal) continue;
          if (x[a] < rect.p0[a] - tol || x[a] > rect.p1[a] + tol) {
            inside = false;
            break;
          }
        }
        if (!inside) continue;
        if (!owner[i].empty() && owner[i] != electrode.first) {
          std::cerr << hdr << "\n    Node (" << x[0] << ", " << x[1] << ", "
                    << x[2] << ") is claimed by electrodes " << owner[i]
                    << " and " << electrode.first << ".\n";
          return false;
        }
        if (owner[i].empty()) {
          owner[i] = electrode.first;
          electrode.second.nodes.push_back(i);
        }
      }
    }
    if (electrode.second.nodes.size() < 3) {
      std::cerr << hdr << "\n    Electrode " << electrode.first
                << " does not coincide with the mesh;\n"
                << "    check that it lies inside the geometry.\n";
      return false;
    }
  }
  return true;
}

void ComponentPoisson3d::Assemble(const std::vector<bool>& fixed,
                                  std::vector<size_t>& rowStart,
                                  std::vector<int>& cols,
                                  std::vector<double>& vals,
                                  std::vector<double>& load,
                                  std::vector<Coupling>& couplings) const {
  const size_t nNodes = m_nodes.size();
  std::vector<std::vector<std::pair<int, double> > > rows(nNodes);
  // Four-point quadrature rule, exact for quadratic integrands.
  constexpr double qa = 0.5854101966249685;
  constexpr double qb = 0.1381966011250105;
  constexpr std::array<std::array<double, 4>, 4> qp = {{
      {{qa, qb, qb, qb}}, {{qb, qa, qb, qb}},
      {{qb, qb, qa, qb}}, {{qb, qb, qb, qa}}}};
  const size_t nN = m_order == 1 ? 4 : 10;
  for (const auto& element : m_elements) {
    std::array<std::array<double, 3>, 4> p;
    for (size_t a = 0; a < 4; ++a) {
      const auto& node = m_nodes[element.emap[a]];
      p[a] = {node.x, node.y, node.z};
    }
    // Gradients of the barycentric coordinates (constant per element).
    std::array<std::array<double, 3>, 4> gl;
    double det = 0.;
    BarycentricGradients(p, gl, det);
    const double volume = std::fabs(det) / 6.;
    const double eps = m_materials[element.matmap].eps * VacuumPermittivity;
    const double wq = volume / 4.;
    std::array<std::array<double, 10>, 10> ke{};
    std::array<double, 10> fe{};
    for (const auto& t : qp) {
      // Gradients of the shape functions at this quadrature point.
      std::array<std::array<double, 3>, 10> gn;
      if (m_order == 1) {
        for (size_t a = 0; a < 4; ++a) gn[a] = gl[a];
      } else {
        // Corners: N = t (2t - 1); midsides (a, b): N = 4 t_a t_b,
        // in the node order used by the base class.
        for (size_t a = 0; a < 4; ++a) {
          for (size_t v = 0; v < 3; ++v) {
            gn[a][v] = (4. * t[a] - 1.) * gl[a][v];
          }
        }
        constexpr std::array<std::array<size_t, 2>, 6> edges = {{
            {{0, 1}}, {{0, 2}}, {{0, 3}}, {{1, 2}}, {{1, 3}}, {{2, 3}}}};
        for (size_t e = 0; e < 6; ++e) {
          const size_t a = edges[e][0];
          const size_t b = edges[e][1];
          for (size_t v = 0; v < 3; ++v) {
            gn[4 + e][v] = 4. * (t[b] * gl[a][v] + t[a] * gl[b][v]);
          }
        }
      }
      for (size_t a = 0; a < nN; ++a) {
        for (size_t b = a; b < nN; ++b) {
          ke[a][b] += wq * eps *
                      (gn[a][0] * gn[b][0] + gn[a][1] * gn[b][1] +
                       gn[a][2] * gn[b][2]);
        }
      }
      // Charge density at the quadrature point.
      const double xq =
          t[0] * p[0][0] + t[1] * p[1][0] + t[2] * p[2][0] + t[3] * p[3][0];
      const double yq =
          t[0] * p[0][1] + t[1] * p[1][1] + t[2] * p[2][1] + t[3] * p[3][1];
      const double zq =
          t[0] * p[0][2] + t[1] * p[1][2] + t[2] * p[2][2] + t[3] * p[3][2];
      const double rho = ChargeDensity(xq, yq, zq);
      if (rho != 0.) {
        if (m_order == 1) {
          for (size_t a = 0; a < 4; ++a) fe[a] += wq * t[a] * rho;
        } else {
          for (size_t a = 0; a < 4; ++a) {
            fe[a] += wq * t[a] * (2. * t[a] - 1.) * rho;
          }
          constexpr std::array<std::array<size_t, 2>, 6> edges = {{
              {{0, 1}}, {{0, 2}}, {{0, 3}}, {{1, 2}}, {{1, 3}}, {{2, 3}}}};
          for (size_t e = 0; e < 6; ++e) {
            fe[4 + e] += wq * 4. * t[edges[e][0]] * t[edges[e][1]] * rho;
          }
        }
      }
    }
    for (size_t a = 0; a < nN; ++a) {
      const int i = element.emap[a];
      load[i] += fe[a];
      for (size_t b = a; b < nN; ++b) {
        const int j = element.emap[b];
        rows[i].emplace_back(j, ke[a][b]);
        if (i != j) rows[j].emplace_back(i, ke[a][b]);
      }
    }
  }
  // Convert to compressed sparse rows, applying the Dirichlet constraints:
  // constrained rows and columns are replaced by identity, and the
  // eliminated couplings are recorded for the right-hand side.
  rowStart.assign(nNodes + 1, 0);
  cols.clear();
  vals.clear();
  for (size_t i = 0; i < nNodes; ++i) {
    if (fixed[i]) {
      cols.push_back(i);
      vals.push_back(1.);
      rowStart[i + 1] = cols.size();
      continue;
    }
    auto& row = rows[i];
    std::sort(row.begin(), row.end());
    size_t k = 0;
    while (k < row.size()) {
      const int j = row[k].first;
      double sum = 0.;
      while (k < row.size() && row[k].first == j) {
        sum += row[k].second;
        ++k;
      }
      if (fixed[j]) {
        couplings.push_back({i, static_cast<size_t>(j), sum});
      } else {
        cols.push_back(j);
        vals.push_back(sum);
      }
    }
    rowStart[i + 1] = cols.size();
  }
}

void ComponentPoisson3d::AssembleInterfaceCharges(
    std::vector<double>& load) const {
  if (m_interfaceCharges.empty()) return;
  for (const auto& charge : m_interfaceCharges) {
    // Sheet charge density in fC / cm2.
    const double sigma = ElementaryCharge * charge.q;
    const auto& rect = charge.rect;
    double minExtent = m_hminEff;
    for (size_t a = 0; a < 3; ++a) {
      if (a == rect.normal) continue;
      minExtent = std::min(minExtent, rect.p1[a] - rect.p0[a]);
    }
    const double tol = 1.e-4 * minExtent + 1.e-12;
    auto onRect = [&](const Node& node) {
      const std::array<double, 3> x = {node.x, node.y, node.z};
      if (std::fabs(x[rect.normal] - rect.p0[rect.normal]) > tol) return false;
      for (size_t a = 0; a < 3; ++a) {
        if (a == rect.normal) continue;
        if (x[a] < rect.p0[a] - tol || x[a] > rect.p1[a] + tol) return false;
      }
      return true;
    };
    // Find the element faces lying on the rectangle. A face at a
    // material interface is shared by two elements; count it only once.
    std::set<std::array<int, 3> > done;
    size_t nFaces = 0;
    // Faces (corner triples) and, for quadratic elements, the midside
    // nodes of the face edges.
    constexpr std::array<std::array<int, 3>, 4> faces = {{
        {{0, 1, 2}}, {{0, 1, 3}}, {{0, 2, 3}}, {{1, 2, 3}}}};
    constexpr std::array<std::array<int, 3>, 4> faceMids = {{
        {{4, 5, 7}}, {{4, 6, 8}}, {{5, 6, 9}}, {{7, 8, 9}}}};
    for (const auto& element : m_elements) {
      for (size_t f = 0; f < 4; ++f) {
        std::array<int, 3> corners = {element.emap[faces[f][0]],
                                      element.emap[faces[f][1]],
                                      element.emap[faces[f][2]]};
        if (!onRect(m_nodes[corners[0]]) || !onRect(m_nodes[corners[1]]) ||
            !onRect(m_nodes[corners[2]])) {
          continue;
        }
        std::array<int, 3> key = corners;
        std::sort(key.begin(), key.end());
        if (!done.insert(key).second) continue;
        ++nFaces;
        // Face area from the cross product.
        const auto& n0 = m_nodes[corners[0]];
        const auto& n1 = m_nodes[corners[1]];
        const auto& n2 = m_nodes[corners[2]];
        const double ux = n1.x - n0.x, uy = n1.y - n0.y, uz = n1.z - n0.z;
        const double vx = n2.x - n0.x, vy = n2.y - n0.y, vz = n2.z - n0.z;
        const double cx = uy * vz - uz * vy;
        const double cy = uz * vx - ux * vz;
        const double cz = ux * vy - uy * vx;
        const double area = 0.5 * sqrt(cx * cx + cy * cy + cz * cz);
        if (m_order == 1) {
          // Consistent load of a linear face with constant sheet charge.
          for (const int c : corners) load[c] += sigma * area / 3.;
        } else {
          // Consistent load of a quadratic face with constant sheet
          // charge: the corner contributions vanish.
          for (const int m : faceMids[f]) {
            load[element.emap[m]] += sigma * area / 3.;
          }
        }
      }
    }
    if (nFaces == 0) {
      std::cerr << m_className << "::AssembleInterfaceCharges:\n"
                << "    Warning: sheet charge rectangle does not coincide "
                << "with the mesh and is ignored.\n";
    }
  }
}

void ComponentPoisson3d::Reset() {
  // Clear the solution (the geometry description is retained,
  // consistent with the 2D class).
  ComponentFieldMap::Reset();
  m_elementLength.clear();
  m_elementIndices.clear();
  m_phiSpaceCharge.clear();
  m_solver.reset();
  m_fixed.clear();
  m_couplings.clear();
  m_staticLoad.clear();
  m_depositedCharge.clear();
  m_chargeDirty = false;
  for (auto& electrode : m_electrodes) electrode.second.nodes.clear();
}

}  // namespace Garfield
