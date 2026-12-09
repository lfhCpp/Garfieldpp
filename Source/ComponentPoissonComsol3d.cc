#include "Garfield/ComponentPoissonComsol3d.hh"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <utility>

#include "Garfield/FundamentalConstants.hh"

namespace {

constexpr std::array<std::array<double, 3>, 4> kGradLambda = {{
    {{-1., -1., -1.}}, {{1., 0., 0.}}, {{0., 1., 0.}}, {{0., 0., 1.}}}};
constexpr std::array<std::array<size_t, 2>, 6> kEdges = {{
    {{0, 1}}, {{0, 2}}, {{0, 3}}, {{1, 2}}, {{1, 3}}, {{2, 3}}}};
constexpr std::array<double, 3> kGaussX = {{0.1127016653792583, 0.5,
                                             0.8872983346207417}};
constexpr std::array<double, 3> kGaussW = {{0.2777777777777778,
                                             0.4444444444444444,
                                             0.2777777777777778}};

bool Invert3x3(const double a[3][3], double& det, double inv[3][3]) {
  det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) -
        a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) +
        a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
  if (!std::isfinite(det) || std::abs(det) < 1.e-24) return false;
  const double d = 1. / det;
  inv[0][0] =  (a[1][1] * a[2][2] - a[1][2] * a[2][1]) * d;
  inv[0][1] = -(a[0][1] * a[2][2] - a[0][2] * a[2][1]) * d;
  inv[0][2] =  (a[0][1] * a[1][2] - a[0][2] * a[1][1]) * d;
  inv[1][0] = -(a[1][0] * a[2][2] - a[1][2] * a[2][0]) * d;
  inv[1][1] =  (a[0][0] * a[2][2] - a[0][2] * a[2][0]) * d;
  inv[1][2] = -(a[0][0] * a[1][2] - a[0][2] * a[1][0]) * d;
  inv[2][0] =  (a[1][0] * a[2][1] - a[1][1] * a[2][0]) * d;
  inv[2][1] = -(a[0][0] * a[2][1] - a[0][1] * a[2][0]) * d;
  inv[2][2] =  (a[0][0] * a[1][1] - a[0][1] * a[1][0]) * d;
  return true;
}

void ShapeFunctions(const std::array<double, 4>& l,
                    std::array<double, 10>& n,
                    std::array<std::array<double, 3>, 10>& grad) {
  for (size_t a = 0; a < 4; ++a) {
    n[a] = l[a] * (2. * l[a] - 1.);
    for (size_t k = 0; k < 3; ++k) {
      grad[a][k] = (4. * l[a] - 1.) * kGradLambda[a][k];
    }
  }
  for (size_t e = 0; e < 6; ++e) {
    const size_t a = kEdges[e][0], b = kEdges[e][1];
    n[4 + e] = 4. * l[a] * l[b];
    for (size_t k = 0; k < 3; ++k) {
      grad[4 + e][k] =
          4. * (l[a] * kGradLambda[b][k] + l[b] * kGradLambda[a][k]);
    }
  }
}

}  // namespace

namespace Garfield {

ComponentPoissonComsol3d::ComponentPoissonComsol3d()
    : ComponentComsol() {
  m_className = "PoissonComsol3d";
  m_is3d = true;
}

ComponentPoissonComsol3d::~ComponentPoissonComsol3d() = default;

void ComponentPoissonComsol3d::SetConductorPermittivityThreshold(
    const double eps) {
  if (!std::isfinite(eps) || eps <= 1.) {
    std::cerr << m_className
              << "::SetConductorPermittivityThreshold: threshold must be > 1.\n";
    return;
  }
  m_conductorPermittivityThreshold = eps;
  m_solver.reset();
}

void ComponentPoissonComsol3d::SetTolerance(const double eps) {
  if (!std::isfinite(eps) || eps <= 0.) {
    std::cerr << m_className << "::SetTolerance: tolerance must be > 0.\n";
    return;
  }
  m_tolerance = eps;
}

void ComponentPoissonComsol3d::SetMaxIterations(const unsigned int n) {
  if (n == 0) {
    std::cerr << m_className << "::SetMaxIterations: value must be > 0.\n";
    return;
  }
  m_maxIterations = n;
}

bool ComponentPoissonComsol3d::Initialise(const std::string& mesh,
                                           const std::string& mplist,
                                           const std::string& field,
                                           std::string unit) {
  m_solver.reset();
  m_biasPotential.clear();
  m_depositedCharge.clear();
  m_deltaPotential.clear();
  m_fixed.clear();
  m_chargeDirty = false;
  if (!ComponentComsol::Initialise(mesh, mplist, field, std::move(unit))) {
    return false;
  }
  if (m_elementType != ElementType::CurvedTetrahedron) {
    std::cerr << m_className
              << "::Initialise: Dynamic import currently requires tet2 mesh.\n";
    return false;
  }
  if (m_nodes.empty() || m_elements.empty() || m_pot.size() != m_nodes.size()) {
    std::cerr << m_className
              << "::Initialise: Imported COMSOL mesh or potential is empty.\n";
    return false;
  }
  m_biasPotential = m_pot;
  if (!BuildPoissonSystem()) return false;
  m_depositedCharge.assign(m_nodes.size(), 0.);
  m_deltaPotential.assign(m_nodes.size(), 0.);
  m_chargeDirty = true;
  return Solve();
}

bool ComponentPoissonComsol3d::Initialise(const Options& options, Medium* gas) {
  if (!std::isfinite(options.conductorPermittivityThreshold) ||
      options.conductorPermittivityThreshold <= 1. ||
      !std::isfinite(options.tolerance) || options.tolerance <= 0. ||
      options.maxIterations == 0) {
    std::cerr << m_className << "::Initialise: Invalid solver options.\n";
    return false;
  }
  m_conductorPermittivityThreshold = options.conductorPermittivityThreshold;
  m_tolerance = options.tolerance;
  m_maxIterations = options.maxIterations;
  m_useCudaSolver = options.useCuda;
  if (!Initialise(options.meshFile, options.materialFile,
                  options.biasFieldFile, options.unit)) {
    return false;
  }
  if (gas) SetGas(gas);
  return true;
}

bool ComponentPoissonComsol3d::UpdateSpaceCharge(
    const std::vector<ChargeDeposit>& charges) {
  if (!m_ready || !m_solver) return false;
  ClearCharge();
  for (const auto& charge : charges) {
    if (!std::isfinite(charge.x) || !std::isfinite(charge.y) ||
        !std::isfinite(charge.z) || !std::isfinite(charge.charge) ||
        !AddCharge(charge.x, charge.y, charge.z, charge.charge)) {
      ClearCharge();
      Solve();
      return false;
    }
  }
  if (Solve()) return true;
  ClearCharge();
  Solve();
  return false;
}

bool ComponentPoissonComsol3d::BuildPoissonSystem() {
  const auto buildStart = std::chrono::steady_clock::now();
  const size_t nNodes = m_nodes.size();
  m_fixed.assign(nNodes, false);
  std::vector<bool> active(nNodes, false);
  size_t nSolveElements = 0;
  for (const auto& element : m_elements) {
    if (element.matmap >= m_materials.size()) {
      std::cerr << m_className << "::BuildPoissonSystem: Invalid material index.\n";
      return false;
    }
    const double eps = m_materials[element.matmap].eps;
    if (!std::isfinite(eps) || eps <= 0.) {
      std::cerr << m_className
                << "::BuildPoissonSystem: Invalid relative permittivity.\n";
      return false;
    }
    if (eps >= m_conductorPermittivityThreshold) {
      for (size_t a = 0; a < 10; ++a) {
        const int node = element.emap[a];
        if (node < 0 || static_cast<size_t>(node) >= nNodes) return false;
        m_fixed[node] = true;
      }
      continue;
    }
    ++nSolveElements;
    for (size_t a = 0; a < 10; ++a) {
      const int node = element.emap[a];
      if (node < 0 || static_cast<size_t>(node) >= nNodes) return false;
      active[node] = true;
    }
  }
  if (nSolveElements == 0) {
    std::cerr << m_className
              << "::BuildPoissonSystem: No non-conductor tetrahedra to solve.\n";
    return false;
  }
  size_t nFixed = 0;
  for (size_t i = 0; i < nNodes; ++i) {
    if (!active[i]) m_fixed[i] = true;
    if (m_fixed[i]) ++nFixed;
  }
  if (nFixed == 0 || nFixed == nNodes) {
    std::cerr << m_className
              << "::BuildPoissonSystem: Invalid fixed/free node partition.\n";
    return false;
  }

  std::vector<size_t> rowStart;
  std::vector<int> cols;
  std::vector<double> vals;
  const auto assemblyStart = std::chrono::steady_clock::now();
  if (!AssembleMatrix(m_fixed, rowStart, cols, vals)) return false;
  const auto assemblyEnd = std::chrono::steady_clock::now();

  m_solver = std::make_unique<Numerics::LinAlg::SparseSPDSolver>();
  m_solver->SetMode(Numerics::LinAlg::SparseSPDSolver::Mode::Iterative);
  m_solver->SetUseCuda(m_useCudaSolver);
  m_solver->SetTolerance(m_tolerance);
  m_solver->SetMaxIterations(m_maxIterations);
  std::cout << m_className << "::BuildPoissonSystem: preparing "
            << (m_useCudaSolver ? "CUDA" : "CPU") << " sparse solver for "
            << nNodes << " nodes (" << nSolveElements
            << " non-conductor tetrahedra; " << nFixed
            << " fixed nodes)...\n";
  if (!m_solver->Compute(nNodes, rowStart, cols, vals)) {
    m_solver.reset();
    return false;
  }
  const auto computeEnd = std::chrono::steady_clock::now();
  std::cout << m_className << "::BuildPoissonSystem: assembly="
            << std::chrono::duration<double>(assemblyEnd - assemblyStart).count()
            << " s; sparse setup="
            << std::chrono::duration<double>(computeEnd - assemblyEnd).count()
            << " s; total="
            << std::chrono::duration<double>(computeEnd - buildStart).count()
            << " s.\n";
  return true;
}

bool ComponentPoissonComsol3d::AssembleMatrix(
    const std::vector<bool>& fixed, std::vector<size_t>& rowStart,
    std::vector<int>& cols, std::vector<double>& vals) {
  const size_t nNodes = m_nodes.size();
  std::vector<std::vector<std::pair<int, double>>> rows(nNodes);
  // Three-point Gauss-Legendre quadrature in each Duffy coordinate.
  // The Duffy map covers the reference tetrahedron and includes its Jacobian.
  constexpr double qfactor = 1.;
  for (const auto& element : m_elements) {
    const double epsr = m_materials[element.matmap].eps;
    if (epsr >= m_conductorPermittivityThreshold) continue;
    std::array<std::array<double, 3>, 10> xyz;
    for (size_t a = 0; a < 10; ++a) {
      const auto& node = m_nodes[element.emap[a]];
      xyz[a] = {{node.x, node.y, node.z}};
    }
    std::array<std::array<double, 10>, 10> ke{};
    for (size_t iu = 0; iu < 3; ++iu) {
      const double u = kGaussX[iu];
      for (size_t iv = 0; iv < 3; ++iv) {
        const double v = kGaussX[iv];
        for (size_t iw = 0; iw < 3; ++iw) {
          const double w = kGaussX[iw];
          const double r = u;
          const double s = (1. - u) * v;
          const double t = (1. - u) * (1. - v) * w;
          const std::array<double, 4> lambda = {{1. - r - s - t, r, s, t}};
          std::array<double, 10> shape{};
          std::array<std::array<double, 3>, 10> dshape;
          ShapeFunctions(lambda, shape, dshape);
          double jac[3][3] = {};
          for (size_t a = 0; a < 10; ++a) {
            for (size_t i = 0; i < 3; ++i) {
              for (size_t j = 0; j < 3; ++j) {
                jac[i][j] += xyz[a][i] * dshape[a][j];
              }
            }
          }
          double det = 0., inv[3][3];
          if (!Invert3x3(jac, det, inv)) {
            std::cerr << m_className
                      << "::AssembleMatrix: Degenerate curved tetrahedron.\n";
            return false;
          }
          const double wt = qfactor * kGaussW[iu] * kGaussW[iv] *
                            kGaussW[iw] * (1. - u) * (1. - u) *
                            (1. - v) * std::abs(det) *
                            m_materials[element.matmap].eps * VacuumPermittivity;
          std::array<std::array<double, 3>, 10> grad;
          for (size_t a = 0; a < 10; ++a) {
            for (size_t i = 0; i < 3; ++i) {
              grad[a][i] = 0.;
              for (size_t j = 0; j < 3; ++j) {
                grad[a][i] += inv[j][i] * dshape[a][j];
              }
            }
          }
          for (size_t a = 0; a < 10; ++a) {
            for (size_t b = a; b < 10; ++b) {
              ke[a][b] += wt * (grad[a][0] * grad[b][0] +
                                grad[a][1] * grad[b][1] +
                                grad[a][2] * grad[b][2]);
            }
          }
        }
      }
    }
    for (size_t a = 0; a < 10; ++a) {
      const int i = element.emap[a];
      if (fixed[i]) continue;
      for (size_t b = a; b < 10; ++b) {
        const int j = element.emap[b];
        if (fixed[j]) continue;
        rows[i].emplace_back(j, ke[a][b]);
        if (i != j) rows[j].emplace_back(i, ke[a][b]);
      }
    }
  }

  rowStart.assign(nNodes + 1, 0);
  cols.clear();
  vals.clear();
  for (size_t i = 0; i < nNodes; ++i) {
    if (fixed[i]) {
      cols.push_back(static_cast<int>(i));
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
      while (k < row.size() && row[k].first == j) sum += row[k++].second;
      if (sum != 0.) {
        cols.push_back(j);
        vals.push_back(sum);
      }
    }
    if (rowStart[i] == cols.size()) {
      std::cerr << m_className << "::AssembleMatrix: Isolated free node " << i
                << ".\n";
      return false;
    }
    rowStart[i + 1] = cols.size();
  }
  return true;
}

bool ComponentPoissonComsol3d::AddCharge(const double x, const double y,
                                          const double z, const double q) {
  if (!m_ready || !m_solver || !std::isfinite(q)) return false;
  double t1 = 0., t2 = 0., t3 = 0., t4 = 0.;
  double jac[4][4];
  double det = 0.;
  const int imap = FindElement13(x, y, z, t1, t2, t3, t4, jac, det);
  if (imap < 0 || static_cast<size_t>(imap) >= m_elements.size()) return false;
  const auto& element = m_elements[imap];
  if (element.matmap >= m_materials.size() ||
      m_materials[element.matmap].eps >= m_conductorPermittivityThreshold) {
    return false;
  }
  const std::array<double, 4> l = {{t1, t2, t3, t4}};
  std::lock_guard<std::mutex> lock(m_chargeMutex);
  for (size_t a = 0; a < 4; ++a) {
    m_depositedCharge[element.emap[a]] += q * l[a] * (2. * l[a] - 1.);
  }
  for (size_t e = 0; e < 6; ++e) {
    const size_t a = kEdges[e][0], b = kEdges[e][1];
    m_depositedCharge[element.emap[4 + e]] += 4. * q * l[a] * l[b];
  }
  m_chargeDirty = true;
  return true;
}

bool ComponentPoissonComsol3d::Solve() {
  if (!m_ready || !m_solver || m_biasPotential.size() != m_nodes.size()) {
    std::cerr << m_className << "::Solve: Component is not initialised.\n";
    return false;
  }
  std::lock_guard<std::mutex> lock(m_chargeMutex);
  if (!m_chargeDirty) return true;
  std::vector<double> rhs(m_nodes.size(), 0.);
  for (size_t i = 0; i < rhs.size(); ++i) {
    if (!m_fixed[i]) rhs[i] = ElementaryCharge * m_depositedCharge[i];
  }
  std::vector<double> delta;
  const auto solveStart = std::chrono::steady_clock::now();
  if (!m_solver->Solve(rhs, delta)) return false;
  const auto solveEnd = std::chrono::steady_clock::now();
  if (delta.size() != m_nodes.size()) return false;
  m_deltaPotential = std::move(delta);
  m_pot.resize(m_nodes.size());
  for (size_t i = 0; i < m_nodes.size(); ++i) {
    m_pot[i] = m_biasPotential[i] + m_deltaPotential[i];
  }
  if (!m_pot.empty()) {
    const auto mm = std::minmax_element(m_pot.begin(), m_pot.end());
    m_mapvmin = *mm.first;
    m_mapvmax = *mm.second;
  }
  m_chargeDirty = false;
  std::cout << m_className << "::Solve: linear solve="
            << std::chrono::duration<double>(solveEnd - solveStart).count()
            << " s.\n";
  return true;
}

void ComponentPoissonComsol3d::ClearCharge() {
  std::lock_guard<std::mutex> lock(m_chargeMutex);
  std::fill(m_depositedCharge.begin(), m_depositedCharge.end(), 0.);
  m_chargeDirty = true;
}

double ComponentPoissonComsol3d::GetTotalDepositedCharge() const {
  std::lock_guard<std::mutex> lock(m_chargeMutex);
  double q = 0.;
  for (const double v : m_depositedCharge) q += v;
  return q;
}

size_t ComponentPoissonComsol3d::GetNumberOfFixedNodes() const {
  return std::count(m_fixed.begin(), m_fixed.end(), true);
}

double ComponentPoissonComsol3d::GetMaximumFixedNodePerturbation() const {
  double maximum = 0.;
  for (size_t i = 0; i < m_fixed.size() && i < m_deltaPotential.size(); ++i) {
    if (m_fixed[i]) maximum = std::max(maximum, std::abs(m_deltaPotential[i]));
  }
  return maximum;
}

double ComponentPoissonComsol3d::GetMaximumFreeNodePerturbation() const {
  double maximum = 0.;
  for (size_t i = 0; i < m_fixed.size() && i < m_deltaPotential.size(); ++i) {
    if (!m_fixed[i]) maximum = std::max(maximum, std::abs(m_deltaPotential[i]));
  }
  return maximum;
}

bool ComponentPoissonComsol3d::GetBiasWeakResidual(
    double& l2Residual, double& l2BoundaryLoad,
    double& relativeResidual) const {
  const size_t nNodes = m_nodes.size();
  if (nNodes == 0 || m_biasPotential.size() != nNodes ||
      m_fixed.size() != nNodes) {
    return false;
  }
  std::vector<double> residual(nNodes, 0.);
  std::vector<double> boundaryLoad(nNodes, 0.);
  for (const auto& element : m_elements) {
    if (element.matmap >= m_materials.size()) return false;
    const double epsr = m_materials[element.matmap].eps;
    if (!std::isfinite(epsr) || epsr <= 0.) return false;
    if (epsr >= m_conductorPermittivityThreshold) continue;
    std::array<std::array<double, 3>, 10> xyz;
    std::array<double, 10> potential{};
    std::array<bool, 10> fixed{};
    for (size_t a = 0; a < 10; ++a) {
      const int index = element.emap[a];
      if (index < 0 || static_cast<size_t>(index) >= nNodes) return false;
      const size_t i = static_cast<size_t>(index);
      xyz[a] = {{m_nodes[i].x, m_nodes[i].y, m_nodes[i].z}};
      potential[a] = m_biasPotential[i];
      fixed[a] = m_fixed[i];
    }
    for (size_t iu = 0; iu < 3; ++iu) {
      const double u = kGaussX[iu];
      for (size_t iv = 0; iv < 3; ++iv) {
        const double v = kGaussX[iv];
        for (size_t iw = 0; iw < 3; ++iw) {
          const double w = kGaussX[iw];
          const double r = u;
          const double s = (1. - u) * v;
          const double t = (1. - u) * (1. - v) * w;
          const std::array<double, 4> lambda = {{1. - r - s - t, r, s, t}};
          std::array<double, 10> shape{};
          std::array<std::array<double, 3>, 10> dshape;
          ShapeFunctions(lambda, shape, dshape);
          double jac[3][3] = {};
          for (size_t a = 0; a < 10; ++a) {
            for (size_t i = 0; i < 3; ++i) {
              for (size_t j = 0; j < 3; ++j) {
                jac[i][j] += xyz[a][i] * dshape[a][j];
              }
            }
          }
          double det = 0., inv[3][3];
          if (!Invert3x3(jac, det, inv)) return false;
          const double wt = kGaussW[iu] * kGaussW[iv] * kGaussW[iw] *
                            (1. - u) * (1. - u) * (1. - v) * std::abs(det) *
                            epsr * VacuumPermittivity;
          std::array<std::array<double, 3>, 10> grad{};
          for (size_t a = 0; a < 10; ++a) {
            for (size_t i = 0; i < 3; ++i) {
              for (size_t j = 0; j < 3; ++j) {
                grad[a][i] += inv[j][i] * dshape[a][j];
              }
            }
          }
          for (size_t a = 0; a < 10; ++a) {
            const int nodeA = element.emap[a];
            if (m_fixed[nodeA]) continue;
            for (size_t b = 0; b < 10; ++b) {
              const double kab = wt * (grad[a][0] * grad[b][0] +
                                       grad[a][1] * grad[b][1] +
                                       grad[a][2] * grad[b][2]);
              residual[nodeA] += kab * potential[b];
              if (fixed[b]) boundaryLoad[nodeA] += kab * potential[b];
            }
          }
        }
      }
    }
  }
  double residual2 = 0., boundary2 = 0.;
  for (size_t i = 0; i < nNodes; ++i) {
    if (m_fixed[i]) continue;
    residual2 += residual[i] * residual[i];
    boundary2 += boundaryLoad[i] * boundaryLoad[i];
  }
  l2Residual = std::sqrt(residual2);
  l2BoundaryLoad = std::sqrt(boundary2);
  relativeResidual = l2BoundaryLoad > 0. ? l2Residual / l2BoundaryLoad
                                         : std::numeric_limits<double>::infinity();
  return std::isfinite(l2Residual) && std::isfinite(l2BoundaryLoad) &&
         std::isfinite(relativeResidual);
}

}  // namespace Garfield
