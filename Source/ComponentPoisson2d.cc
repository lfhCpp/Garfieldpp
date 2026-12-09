#include "Garfield/ComponentPoisson2d.hh"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <numeric>
#include <set>

#include "Garfield/FundamentalConstants.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/Medium.hh"
#include "Garfield/Numerics.hh"
#include "Garfield/Polygon.hh"

namespace {

/// Distance of a point to a straight-line segment.
double DistanceToSegment(const double x, const double y, const double x0,
                         const double y0, const double x1, const double y1) {
  const double dx = x1 - x0;
  const double dy = y1 - y0;
  const double d2 = dx * dx + dy * dy;
  double t = 0.;
  if (d2 > 0.) {
    t = std::min(1., std::max(0., ((x - x0) * dx + (y - y0) * dy) / d2));
  }
  const double ux = x - (x0 + t * dx);
  const double uy = y - (y0 + t * dy);
  return sqrt(ux * ux + uy * uy);
}

}  // namespace

namespace Garfield {

ComponentPoisson2d::~ComponentPoisson2d() = default;

ComponentPoisson2d::ComponentPoisson2d() : ComponentFieldMap("Poisson2d") {
  m_is3d = false;
  m_elementType = ElementType::Serendipity;

  // Default bounding box.
  m_minBoundingBox[2] = -50.;
  m_maxBoundingBox[2] = 50.;
}

bool ComponentPoisson2d::AddRegion(const std::vector<double>& xv,
                                   const std::vector<double>& yv,
                                   Medium* medium, const std::string& label) {
  if (xv.size() != yv.size() || xv.size() < 3 ||
      !Polygon::NonTrivial(xv, yv)) {
    std::cerr << m_className << "::AddRegion: Not a valid polygon.\n";
    return false;
  }
  if (!medium) {
    std::cerr << m_className << "::AddRegion: Null pointer to medium.\n";
    return false;
  }
  if (medium->GetDielectricConstant() <= 0.) {
    std::cerr << m_className << "::AddRegion:\n"
              << "    Medium has a non-positive dielectric constant.\n";
    return false;
  }
  // Check whether the edges are parallel to the axes.
  const size_t n = xv.size();
  for (size_t i = 0; i < n; ++i) {
    const size_t j = (i + 1) % n;
    if (fabs(xv[j] - xv[i]) > 1.e-12 && fabs(yv[j] - yv[i]) > 1.e-12) {
      std::cerr << m_className << "::AddRegion:\n"
                << "    Warning: polygon edges that are not parallel to the\n"
                << "    x- or y-axis are approximated by a staircase.\n";
      break;
    }
  }
  Region region;
  region.xv = xv;
  region.yv = yv;
  region.medium = medium;
  region.label = label;
  m_regions.push_back(std::move(region));
  m_ready = false;
  return true;
}

bool ComponentPoisson2d::AddElectrode(const double x0, const double y0,
                                      const double x1, const double y1,
                                      const double v,
                                      const std::string& label) {
  if (label.empty()) {
    std::cerr << m_className << "::AddElectrode: Empty label.\n";
    return false;
  }
  const double dx = x1 - x0;
  const double dy = y1 - y0;
  if (dx * dx + dy * dy <= 0.) {
    std::cerr << m_className << "::AddElectrode: Zero-length segment.\n";
    return false;
  }
  if (fabs(dx) > 1.e-12 && fabs(dy) > 1.e-12) {
    std::cerr << m_className << "::AddElectrode:\n"
              << "    Only segments parallel to the x- or y-axis are "
              << "supported for the time being.\n";
    return false;
  }
  Segment segment;
  segment.p0 = {x0, y0};
  segment.p1 = {x1, y1};
  m_electrodes[label].segments.push_back(std::move(segment));
  m_electrodes[label].v = v;
  m_ready = false;
  return true;
}

void ComponentPoisson2d::SetRangeZ(const double zmin, const double zmax) {
  if (fabs(zmax - zmin) <= 0.) {
    std::cerr << m_className << "::SetRangeZ: Zero range is not permitted.\n";
    return;
  }
  m_minBoundingBox[2] = m_mapmin[2] = std::min(zmin, zmax);
  m_maxBoundingBox[2] = m_mapmax[2] = std::max(zmin, zmax);
}

bool ComponentPoisson2d::SetDoping(const std::string& region, const double nd,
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

void ComponentPoisson2d::AddImplant(const double x0, const double y0,
                                    const double x1, const double y1,
                                    const double peak, const double depth,
                                    const double sigma, const double lateral) {
  if (sigma <= 0.) {
    std::cerr << m_className << "::AddImplant: Straggle must be > 0.\n";
    return;
  }
  Implant implant;
  implant.p0 = {x0, y0};
  implant.p1 = {x1, y1};
  implant.peak = peak;
  implant.depth = depth;
  implant.sigma = sigma;
  implant.lateral = std::max(lateral, 0.01);
  m_implants.push_back(std::move(implant));
  m_ready = false;
}

void ComponentPoisson2d::SetDopingProfile(
    std::function<double(double, double)> f) {
  m_dopingProfile = f;
  m_ready = false;
}

void ComponentPoisson2d::SetSpaceCharge(
    std::function<double(double, double)> f) {
  m_spaceCharge = f;
  m_ready = false;
}

bool ComponentPoisson2d::AddInterfaceCharge(const double x0, const double y0,
                                            const double x1, const double y1,
                                            const double q) {
  const double dx = x1 - x0;
  const double dy = y1 - y0;
  if (dx * dx + dy * dy <= 0.) {
    std::cerr << m_className << "::AddInterfaceCharge: "
              << "Zero-length segment.\n";
    return false;
  }
  if (fabs(dx) > 1.e-12 && fabs(dy) > 1.e-12) {
    std::cerr << m_className << "::AddInterfaceCharge:\n"
              << "    Only segments parallel to the x- or y-axis are "
              << "supported for the time being.\n";
    return false;
  }
  InterfaceCharge charge;
  charge.p0 = {x0, y0};
  charge.p1 = {x1, y1};
  charge.q = q;
  m_interfaceCharges.push_back(std::move(charge));
  m_ready = false;
  return true;
}

double ComponentPoisson2d::GetDoping(const double x, const double y) const {
  const int ireg = FindRegion(x, y);
  if (ireg < 0) return 0.;
  double n = m_regions[ireg].nd - m_regions[ireg].na;
  for (const auto& implant : m_implants) {
    const double dx = implant.p1[0] - implant.p0[0];
    const double dy = implant.p1[1] - implant.p0[1];
    const double length = sqrt(dx * dx + dy * dy);
    const double ex = dx / length;
    const double ey = dy / length;
    // Coordinates along and perpendicular to the baseline.
    const double s = (x - implant.p0[0]) * ex + (y - implant.p0[1]) * ey;
    const double d = fabs((x - implant.p0[0]) * ey - (y - implant.p0[1]) * ex);
    const double arg = (d - implant.depth) / implant.sigma;
    // Lateral roll-off beyond the ends of the baseline segment.
    const double sl = implant.lateral * implant.sigma * Sqrt2;
    const double mask = 0.5 * (erf(s / sl) - erf((s - length) / sl));
    n += implant.peak * exp(-0.5 * arg * arg) * mask;
  }
  if (m_dopingProfile) n += m_dopingProfile(x, y);
  return n;
}

bool ComponentPoisson2d::SetVoltage(const std::string& label, const double v) {
  if (m_electrodes.count(label) == 0) {
    std::cerr << m_className << "::SetVoltage: Unknown electrode " << label
              << ".\n";
    return false;
  }
  m_electrodes[label].v = v;
  return true;
}

void ComponentPoisson2d::SetMeshGranularity(const double hmin,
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

void ComponentPoisson2d::SetAxisymmetric(const bool on, const char axis) {
  if (axis != 'x' && axis != 'y' && axis != 'z') {
    std::cerr << m_className << "::SetAxisymmetric:\n"
              << "    Axis must be 'x', 'y' or 'z'.\n";
    return;
  }
  m_axisymmetric = on;
  m_symmetryAxis = axis;
  m_ready = false;
}

void ComponentPoisson2d::SetMaxIterations(const unsigned int n) {
  if (n == 0) {
    std::cerr << m_className << "::SetMaxIterations: Number must be > 0.\n";
    return;
  }
  m_nMaxIterations = n;
}

void ComponentPoisson2d::SetTolerance(const double eps) {
  if (eps <= 0.) {
    std::cerr << m_className << "::SetTolerance: Tolerance must be > 0.\n";
    return;
  }
  m_tolerance = eps;
}

int ComponentPoisson2d::FindRegion(const double x, const double y) const {
  // Regions added later take precedence.
  const int n = m_regions.size();
  for (int i = n - 1; i >= 0; --i) {
    bool inside = false;
    bool edge = false;
    Polygon::Inside(m_regions[i].xv, m_regions[i].yv, x, y, inside, edge);
    if (inside || edge) return i;
  }
  return -1;
}

double ComponentPoisson2d::ChargeDensity(const double x,
                                         const double y) const {
  const int ireg = FindRegion(x, y);
  if (ireg < 0) return 0.;
  double n = 0.;
  // Doping-related space charge is only present in semiconductors.
  if (m_regions[ireg].medium->IsSemiconductor()) n += GetDoping(x, y);
  // User-defined space charge is applied in all regions.
  if (m_spaceCharge) n += m_spaceCharge(x, y);
  // Charge density in fC / cm3.
  return ElementaryCharge * n;
}

bool ComponentPoisson2d::Initialise() {
  const std::string hdr = m_className + "::Initialise:";
  if (m_regions.empty()) {
    std::cerr << hdr << " No regions are defined.\n";
    return false;
  }
  if (m_electrodes.empty()) {
    std::cerr << hdr << " No electrodes are defined.\n";
    return false;
  }
  if (m_axisymmetric) {
    // The first coordinate is the radius; it must not be negative.
    double rmin = 0.;
    for (const auto& region : m_regions) {
      for (const double r : region.xv) rmin = std::min(rmin, r);
    }
    for (const auto& electrode : m_electrodes) {
      for (const auto& segment : electrode.second.segments) {
        rmin = std::min({rmin, segment.p0[0], segment.p1[0]});
      }
    }
    if (rmin < 0.) {
      std::cerr << hdr << "\n    Negative radii are not allowed "
                << "in axisymmetric mode.\n";
      return false;
    }
  }
  ComponentFieldMap::Reset();
  m_elementLength.clear();
  m_elementIndices.clear();
  m_phiSpaceCharge.clear();
  for (auto& electrode : m_electrodes) electrode.second.nodes.clear();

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
  m_staticLoad = load;
  // Deposited charge is discarded when the mesh is rebuilt.
  m_depositedCharge.assign(nNodes, 0.);
  m_chargeDirty = false;

  // Prepare the linear solver (factorise or set up the preconditioner);
  // it is kept for the lazy computation of the weighting potentials
  // and for charge updates.
  std::cout << "    Preparing the linear solver ("
            << (m_useCudaSolver ? "CUDA" : Numerics::LinAlg::Backend())
            << " backend)...\n";
  m_solver = std::make_unique<Numerics::LinAlg::SparseSPDSolver>();
  m_solver->SetMode(m_solverMode);
  m_solver->SetUseCuda(m_useCudaSolver);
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
  // In axisymmetric mode, the map plane is the (r, axis) half-plane
  // of a solid of revolution around the chosen global axis
  // (map-x = radius, map-y = coordinate along the axis).
  if (m_axisymmetric) {
    if (m_symmetryAxis == 'x') {
      EnableRotationSymmetryX();
    } else if (m_symmetryAxis == 'y') {
      EnableRotationSymmetryY();
    } else {
      EnableRotationSymmetryZ();
    }
  }
  CombinePotentials();
  Prepare();
  std::cout << "    Initialisation finished.\n";
  return true;
}

bool ComponentPoisson2d::SolveConstrained(const std::vector<double>& g,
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

bool ComponentPoisson2d::EnsureWeightingPotential(const std::string& label) {
  std::lock_guard<std::mutex> lock(m_wpotMutex);
  if (m_wpot.count(label) > 0) return true;
  // Weighting-potential copies refer to a source electrode.
  if (m_wfieldCopies.count(label) > 0) {
    const std::string source = m_wfieldCopies[label].source;
    if (m_wpot.count(source) > 0) return true;
    if (m_electrodes.count(source) == 0) return false;
    return SolveWeightingPotential(source);
  }
  if (m_electrodes.count(label) == 0) return false;
  return SolveWeightingPotential(label);
}

bool ComponentPoisson2d::SolveWeightingPotential(const std::string& label) {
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

bool ComponentPoisson2d::RequestWeightingPotential(const std::string& label) {
  if (!m_ready) {
    std::cerr << m_className << "::RequestWeightingPotential: "
              << "Component not initialised; call Initialise first.\n";
    return false;
  }
  return EnsureWeightingPotential(label);
}

void ComponentPoisson2d::WeightingField(const double x, const double y,
                                        const double z, double& wx, double& wy,
                                        double& wz, const std::string& label) {
  EnsureWeightingPotential(label);
  ComponentFieldMap::WeightingField(x, y, z, wx, wy, wz, label);
}

double ComponentPoisson2d::WeightingPotential(const double x, const double y,
                                              const double z,
                                              const std::string& label) {
  EnsureWeightingPotential(label);
  return ComponentFieldMap::WeightingPotential(x, y, z, label);
}

std::vector<std::string> ComponentPoisson2d::GetElectrodeLabels() const {
  std::vector<std::string> labels;
  labels.reserve(m_electrodes.size() + m_wfieldCopies.size());
  for (const auto& electrode : m_electrodes) labels.push_back(electrode.first);
  for (const auto& kv : m_wfieldCopies) labels.push_back(kv.first);
  return labels;
}

bool ComponentPoisson2d::AddCharge(const double x, const double y,
                                   const double q) {
  if (!m_ready) return false;
  // Locate the mesh element (the warm-start cache makes sequential
  // deposits along a track fast).
  double t1 = 0., t2 = 0., t3 = 0., t4 = 0.;
  double jac[4][4];
  double det = 0.;
  const int imap = FindElement5(x, y, t1, t2, t3, t4, jac, det);
  if (imap < 0) return false;
  // Consistent load: assign the charge to the element nodes with the
  // shape-function values at the charge position (quadratic triangle;
  // corners 0-2, midsides 3 (0-1), 4 (0-2), 5 (1-2)).
  const auto& element = m_elements[imap];
  const std::array<double, 3> t = {t1, t2, t3};
  std::lock_guard<std::mutex> lock(m_chargeMutex);
  for (size_t a = 0; a < 3; ++a) {
    m_depositedCharge[element.emap[a]] += q * t[a] * (2. * t[a] - 1.);
  }
  m_depositedCharge[element.emap[3]] += q * 4. * t[0] * t[1];
  m_depositedCharge[element.emap[4]] += q * 4. * t[0] * t[2];
  m_depositedCharge[element.emap[5]] += q * 4. * t[1] * t[2];
  m_chargeDirty = true;
  return true;
}

void ComponentPoisson2d::ClearCharge() {
  std::lock_guard<std::mutex> lock(m_chargeMutex);
  std::fill(m_depositedCharge.begin(), m_depositedCharge.end(), 0.);
  m_chargeDirty = true;
}

double ComponentPoisson2d::GetTotalDepositedCharge() const {
  double sum = 0.;
  for (const double q : m_depositedCharge) sum += q;
  return sum;
}

bool ComponentPoisson2d::Solve() {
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

void ComponentPoisson2d::CombinePotentials() {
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

bool ComponentPoisson2d::GenerateMesh() {
  const std::string hdr = m_className + "::GenerateMesh:";
  // Determine the bounding box of the geometry.
  double xmin = m_regions.front().xv.front();
  double xmax = xmin;
  double ymin = m_regions.front().yv.front();
  double ymax = ymin;
  for (const auto& region : m_regions) {
    for (const double x : region.xv) {
      xmin = std::min(xmin, x);
      xmax = std::max(xmax, x);
    }
    for (const double y : region.yv) {
      ymin = std::min(ymin, y);
      ymax = std::max(ymax, y);
    }
  }
  // Default mesh granularity.
  double hmax = m_hmax;
  double hmin = m_hmin;
  if (hmax <= 0.) hmax = std::max(xmax - xmin, ymax - ymin) / 50.;
  if (hmin <= 0.) hmin = 0.1 * hmax;
  m_hminEff = hmin;

  // Collect the feature coordinates along each axis.
  // Electrode and implant edges attract refinement ("sharp" lines).
  std::vector<double> xf;
  std::vector<double> yf;
  std::vector<bool> xsharp;
  std::vector<bool> ysharp;
  for (const auto& region : m_regions) {
    for (const double x : region.xv) {
      xf.push_back(x);
      xsharp.push_back(false);
    }
    for (const double y : region.yv) {
      yf.push_back(y);
      ysharp.push_back(false);
    }
  }
  auto addSharp = [&](const std::array<double, 2>& p) {
    xf.push_back(p[0]);
    xsharp.push_back(true);
    yf.push_back(p[1]);
    ysharp.push_back(true);
  };
  for (const auto& electrode : m_electrodes) {
    for (const auto& segment : electrode.second.segments) {
      addSharp(segment.p0);
      addSharp(segment.p1);
    }
  }
  for (const auto& implant : m_implants) {
    addSharp(implant.p0);
    addSharp(implant.p1);
  }
  for (const auto& charge : m_interfaceCharges) {
    addSharp(charge.p0);
    addSharp(charge.p1);
  }
  const std::vector<double> xlines = MakeGridLines(xf, xsharp, hmin, hmax);
  const std::vector<double> ylines = MakeGridLines(yf, ysharp, hmin, hmax);
  const size_t nx = xlines.size();
  const size_t ny = ylines.size();
  if (nx < 2 || ny < 2) {
    std::cerr << hdr << " Grid generation failed.\n";
    return false;
  }
  if ((nx - 1) * (ny - 1) > 4000000) {
    std::cerr << hdr << "\n    Mesh would have more than 4 million cells;\n"
              << "    increase the mesh granularity.\n";
    return false;
  }

  // Create the corner nodes of the cells that are inside the geometry
  // and split each cell into two triangles.
  std::vector<int> cornerId(nx * ny, -1);
  auto getCorner = [&](const size_t i, const size_t j) {
    const size_t k = j * nx + i;
    if (cornerId[k] < 0) {
      Node node;
      node.x = xlines[i];
      node.y = ylines[j];
      node.z = 0.;
      cornerId[k] = m_nodes.size();
      m_nodes.push_back(std::move(node));
    }
    return cornerId[k];
  };
  // Midside nodes, keyed by the pair of corner nodes.
  std::map<std::pair<int, int>, int> midside;
  auto getMidside = [&](int n0, int n1) {
    if (n0 > n1) std::swap(n0, n1);
    const auto key = std::make_pair(n0, n1);
    const auto it = midside.find(key);
    if (it != midside.end()) return it->second;
    Node node;
    node.x = 0.5 * (m_nodes[n0].x + m_nodes[n1].x);
    node.y = 0.5 * (m_nodes[n0].y + m_nodes[n1].y);
    node.z = 0.;
    const int id = m_nodes.size();
    m_nodes.push_back(std::move(node));
    midside[key] = id;
    return id;
  };
  auto addTriangle = [&](const int n0, const int n1, const int n2,
                         const size_t imat) {
    Element element;
    element.matmap = imat;
    element.emap[0] = n0;
    element.emap[1] = n1;
    element.emap[2] = n2;
    element.emap[3] = getMidside(n0, n1);
    element.emap[4] = getMidside(n0, n2);
    element.emap[5] = getMidside(n1, n2);
    element.emap[6] = element.emap[7] = n2;
    m_elements.push_back(std::move(element));
    m_degenerate.push_back(true);
  };
  std::map<Medium*, size_t> matIndex;
  for (size_t k = 0; k < m_materials.size(); ++k) {
    matIndex[m_materials[k].medium] = k;
  }
  for (size_t i = 0; i + 1 < nx; ++i) {
    for (size_t j = 0; j + 1 < ny; ++j) {
      const double xc = 0.5 * (xlines[i] + xlines[i + 1]);
      const double yc = 0.5 * (ylines[j] + ylines[j + 1]);
      const int ireg = FindRegion(xc, yc);
      if (ireg < 0) continue;
      const size_t imat = matIndex[m_regions[ireg].medium];
      // Corners (counter-clockwise).
      const int ll = getCorner(i, j);
      const int lr = getCorner(i + 1, j);
      const int ur = getCorner(i + 1, j + 1);
      const int ul = getCorner(i, j + 1);
      // Alternate the diagonal in a checkerboard pattern.
      if ((i + j) % 2 == 0) {
        addTriangle(ll, lr, ur, imat);
        addTriangle(ll, ur, ul, imat);
      } else {
        addTriangle(ll, lr, ul, imat);
        addTriangle(lr, ur, ul, imat);
      }
    }
  }
  if (m_elements.empty()) {
    std::cerr << hdr << " No elements inside the geometry.\n";
    return false;
  }
  return true;
}

std::vector<double> ComponentPoisson2d::MakeGridLines(
    const std::vector<double>& features, const std::vector<bool>& sharp,
    const double hmin, const double hmax) const {
  // Sort the feature lines, merging coincident ones.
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
  // Subdivide the intervals between adjacent feature lines.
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

bool ComponentPoisson2d::FindElectrodeNodes() {
  const std::string hdr = m_className + "::FindElectrodeNodes:";
  const size_t nNodes = m_nodes.size();
  std::vector<std::string> owner(nNodes, "");
  // Index nodes by x so each short wire segment only checks nodes in its
  // bounding box.  The exact point-to-segment distance test below remains
  // authoritative; the bounding-box cut is conservative because any point
  // within tol of a segment must lie within tol of both coordinate ranges.
  // This avoids the O(number of segments * number of nodes) scan for fine
  // meshes with many small electrode segments.
  std::vector<std::pair<double, size_t>> nodesByX;
  nodesByX.reserve(nNodes);
  for (size_t i = 0; i < nNodes; ++i) nodesByX.emplace_back(m_nodes[i].x, i);
  std::sort(nodesByX.begin(), nodesByX.end());
  for (auto& electrode : m_electrodes) {
    for (const auto& segment : electrode.second.segments) {
      const double dx = segment.p1[0] - segment.p0[0];
      const double dy = segment.p1[1] - segment.p0[1];
      const double length = sqrt(dx * dx + dy * dy);
      // Nodes on grid lines coincide with the electrode segments up to
      // floating-point rounding; keep the tolerance well below the
      // minimum node spacing.
      const double tol = 1.e-4 * std::min(m_hminEff, length) + 1.e-12;
      const double xmin = std::min(segment.p0[0], segment.p1[0]) - tol;
      const double xmax = std::max(segment.p0[0], segment.p1[0]) + tol;
      const double ymin = std::min(segment.p0[1], segment.p1[1]) - tol;
      const double ymax = std::max(segment.p0[1], segment.p1[1]) + tol;
      auto node = std::lower_bound(
          nodesByX.begin(), nodesByX.end(), xmin,
          [](const auto& entry, const double value) {
            return entry.first < value;
          });
      for (; node != nodesByX.end() && node->first <= xmax; ++node) {
        const size_t i = node->second;
        if (m_nodes[i].y < ymin || m_nodes[i].y > ymax) continue;
        const double d = DistanceToSegment(m_nodes[i].x, m_nodes[i].y,
                                           segment.p0[0], segment.p0[1],
                                           segment.p1[0], segment.p1[1]);
        if (d > tol) continue;
        if (!owner[i].empty() && owner[i] != electrode.first) {
          std::cerr << hdr << "\n    Node (" << m_nodes[i].x << ", "
                    << m_nodes[i].y << ") is claimed by electrodes "
                    << owner[i] << " and " << electrode.first << ".\n";
          return false;
        }
        if (owner[i].empty()) {
          owner[i] = electrode.first;
          electrode.second.nodes.push_back(i);
        }
      }
    }
    if (electrode.second.nodes.size() < 2) {
      std::cerr << hdr << "\n    Electrode " << electrode.first
                << " does not coincide with the mesh;\n"
                << "    check that it lies inside the geometry.\n";
      return false;
    }
  }
  return true;
}

void ComponentPoisson2d::Assemble(const std::vector<bool>& fixed,
                                  std::vector<size_t>& rowStart,
                                  std::vector<int>& cols,
                                  std::vector<double>& vals,
                                  std::vector<double>& load,
                                  std::vector<Coupling>& couplings) const {
  const size_t nNodes = m_nodes.size();
  std::vector<std::vector<std::pair<int, double> > > rows(nNodes);
  // Quadrature points (midpoints of the triangle edges, in barycentric
  // coordinates) with equal weights 1/3; exact for quadratic
  // integrands (Cartesian mode).
  constexpr std::array<std::array<double, 3>, 3> qpMid = {{
      {{0.5, 0.5, 0.0}}, {{0.5, 0.0, 0.5}}, {{0.0, 0.5, 0.5}}}};
  constexpr std::array<double, 3> wqMid = {1. / 3., 1. / 3., 1. / 3.};
  // Six-point degree-4 rule, exact for the cubic integrands of the
  // axisymmetric mode (an additional factor r in the measure).
  constexpr double qa1 = 0.108103018168070;
  constexpr double qb1 = 0.445948490915965;
  constexpr double qw1 = 0.223381589678011;
  constexpr double qa2 = 0.816847572980459;
  constexpr double qb2 = 0.091576213509771;
  constexpr double qw2 = 0.109951743655322;
  constexpr std::array<std::array<double, 3>, 6> qpDeg4 = {{
      {{qa1, qb1, qb1}}, {{qb1, qa1, qb1}}, {{qb1, qb1, qa1}},
      {{qa2, qb2, qb2}}, {{qb2, qa2, qb2}}, {{qb2, qb2, qa2}}}};
  constexpr std::array<double, 6> wqDeg4 = {qw1, qw1, qw1, qw2, qw2, qw2};
  const size_t nQ = m_axisymmetric ? 6 : 3;
  for (const auto& element : m_elements) {
    const auto& n0 = m_nodes[element.emap[0]];
    const auto& n1 = m_nodes[element.emap[1]];
    const auto& n2 = m_nodes[element.emap[2]];
    const double det =
        (n1.x - n0.x) * (n2.y - n0.y) - (n2.x - n0.x) * (n1.y - n0.y);
    const double area = 0.5 * det;
    // Gradients of the barycentric coordinates (constant per element).
    const std::array<std::array<double, 2>, 3> gl = {{
        {{(n1.y - n2.y) / det, (n2.x - n1.x) / det}},
        {{(n2.y - n0.y) / det, (n0.x - n2.x) / det}},
        {{(n0.y - n1.y) / det, (n1.x - n0.x) / det}}}};
    const double eps = m_materials[element.matmap].eps * VacuumPermittivity;
    std::array<std::array<double, 6>, 6> ke{};
    std::array<double, 6> fe{};
    for (size_t iq = 0; iq < nQ; ++iq) {
      const auto& t = m_axisymmetric ? qpDeg4[iq] : qpMid[iq];
      double wq = area * (m_axisymmetric ? wqDeg4[iq] : wqMid[iq]);
      const double xq = t[0] * n0.x + t[1] * n1.x + t[2] * n2.x;
      const double yq = t[0] * n0.y + t[1] * n1.y + t[2] * n2.y;
      // Axisymmetric measure: 2 pi r dr dz.
      if (m_axisymmetric) wq *= TwoPi * xq;
      // Gradients of the quadratic shape functions at this point,
      // matching the node ordering used in Potential3:
      // corners 0-2, midsides 3 (0-1), 4 (0-2), 5 (1-2).
      std::array<std::array<double, 2>, 6> gn;
      for (size_t k = 0; k < 3; ++k) {
        gn[k][0] = (4. * t[k] - 1.) * gl[k][0];
        gn[k][1] = (4. * t[k] - 1.) * gl[k][1];
      }
      for (size_t v = 0; v < 2; ++v) {
        gn[3][v] = 4. * (t[1] * gl[0][v] + t[0] * gl[1][v]);
        gn[4][v] = 4. * (t[2] * gl[0][v] + t[0] * gl[2][v]);
        gn[5][v] = 4. * (t[2] * gl[1][v] + t[1] * gl[2][v]);
      }
      for (size_t a = 0; a < 6; ++a) {
        for (size_t b = a; b < 6; ++b) {
          ke[a][b] += wq * eps * (gn[a][0] * gn[b][0] + gn[a][1] * gn[b][1]);
        }
      }
      // Charge density at the quadrature point.
      const double rho = ChargeDensity(xq, yq);
      if (rho != 0.) {
        for (size_t a = 0; a < 3; ++a) {
          fe[a] += wq * t[a] * (2. * t[a] - 1.) * rho;
        }
        fe[3] += wq * 4. * t[0] * t[1] * rho;
        fe[4] += wq * 4. * t[0] * t[2] * rho;
        fe[5] += wq * 4. * t[1] * t[2] * rho;
      }
    }
    for (size_t a = 0; a < 6; ++a) {
      const int i = element.emap[a];
      load[i] += fe[a];
      for (size_t b = a; b < 6; ++b) {
        const int j = element.emap[b];
        rows[i].emplace_back(j, ke[a][b]);
        if (i != j) rows[j].emplace_back(i, ke[a][b]);
      }
    }
  }
  // Add the sheet-charge contributions to the load vector.
  AssembleInterfaceCharges(load);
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

void ComponentPoisson2d::AssembleInterfaceCharges(
    std::vector<double>& load) const {
  if (m_interfaceCharges.empty()) return;
  for (const auto& charge : m_interfaceCharges) {
    // Sheet charge density in fC / cm2.
    const double sigma = ElementaryCharge * charge.q;
    const double dx = charge.p1[0] - charge.p0[0];
    const double dy = charge.p1[1] - charge.p0[1];
    const double length = sqrt(dx * dx + dy * dy);
    const double tol = 1.e-4 * std::min(m_hminEff, length) + 1.e-12;
    auto onSegment = [&](const Node& node) {
      return DistanceToSegment(node.x, node.y, charge.p0[0], charge.p0[1],
                               charge.p1[0], charge.p1[1]) <= tol;
    };
    // Find the element edges lying on the segment. An edge at a material
    // interface is shared by two elements; count each edge only once.
    std::set<std::pair<int, int> > done;
    size_t nEdges = 0;
    for (const auto& element : m_elements) {
      // Edges (corner, corner, midside node).
      constexpr std::array<std::array<int, 3>, 3> edges = {{
          {{0, 1, 3}}, {{0, 2, 4}}, {{1, 2, 5}}}};
      for (const auto& edge : edges) {
        int n0 = element.emap[edge[0]];
        int n1 = element.emap[edge[1]];
        const int nm = element.emap[edge[2]];
        if (!onSegment(m_nodes[n0]) || !onSegment(m_nodes[n1])) continue;
        if (n0 > n1) std::swap(n0, n1);
        if (!done.insert(std::make_pair(n0, n1)).second) continue;
        ++nEdges;
        const double ex = m_nodes[n1].x - m_nodes[n0].x;
        const double ey = m_nodes[n1].y - m_nodes[n0].y;
        const double elen = sqrt(ex * ex + ey * ey);
        if (m_axisymmetric) {
          // Cylindrical/annular sheet: r-weighted edge integrals
          // (three-point Gauss rule, exact for the cubic integrand).
          constexpr double xg = 0.5 * 0.774596669241483;
          constexpr std::array<double, 3> xi = {0.5 - xg, 0.5, 0.5 + xg};
          constexpr std::array<double, 3> wg = {5. / 18., 8. / 18., 5. / 18.};
          for (size_t iq = 0; iq < 3; ++iq) {
            const double u = xi[iq];
            const double r = m_nodes[n0].x + u * ex;
            const double wq = sigma * elen * wg[iq] * TwoPi * r;
            load[n0] += wq * (1. - u) * (1. - 2. * u);
            load[n1] += wq * u * (2. * u - 1.);
            load[nm] += wq * 4. * u * (1. - u);
          }
        } else {
          // Consistent load of a quadratic edge with constant sheet
          // charge.
          load[n0] += sigma * elen / 6.;
          load[n1] += sigma * elen / 6.;
          load[nm] += sigma * elen * 2. / 3.;
        }
      }
    }
    if (nEdges == 0) {
      std::cerr << m_className << "::AssembleInterfaceCharges:\n"
                << "    Warning: sheet charge segment (" << charge.p0[0]
                << ", " << charge.p0[1] << ") - (" << charge.p1[0] << ", "
                << charge.p1[1] << ")\n"
                << "    does not coincide with the mesh and is ignored.\n";
    }
  }
}

void ComponentPoisson2d::Reset() {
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
