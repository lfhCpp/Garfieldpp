#include "Garfield/ComponentGrid.hh"

#if defined(_OPENMP)
#include <omp.h>
#endif

#include <TFile.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <bitset>
#include <chrono>
#include <cmath>
#include <fstream>
#include <future>
#include <iostream>
#include <limits>
#include <set>
#include <string>
#include <thread>

#include "Garfield/Exceptions.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/Medium.hh"
#include "Garfield/Utilities.hh"

namespace {

void PrintError(const std::string& fcn, const std::size_t line,
                const std::string& par) {
  std::cerr << fcn << ": Error reading line " << line << ".\n"
            << "    Could not read " << par << ".\n";
}

void PrintProgress(const double f) {
  if (f < 0.) return;
  constexpr std::size_t width = 70;
  const std::size_t n = static_cast<std::size_t>(std::floor(width * f));
  std::string bar = "[";
  if (n < 1) {
    bar += std::string(width, ' ');
  } else if (n >= width) {
    bar += std::string(width, '=');
  } else {
    bar += std::string(n, '=') + ">" + std::string(width - n - 1, ' ');
  }
  bar += "]";
  std::cout << bar << "\r" << std::flush;
}

bool IsComment(const std::string& line) {
  if (line.empty()) return false;
  if (line[0] == '#') return true;
  if (line.size() > 1 && (line[0] == '/' && line[1] == '/')) return true;
  return false;
}

}  // namespace

namespace Garfield {

ComponentGrid::ComponentGrid() : Component("Grid") {}

void ComponentGrid::SetMedium(Medium* medium) {
  if (!medium) throw Exception("sensor can't be nullptr");
  m_medium = medium;
}

void ComponentGrid::ElectricField(const double x, const double y,
                                  const double z, double& ex, double& ey,
                                  double& ez, double& p, Medium*& m,
                                  int& status) {
  m = nullptr;
  status = 0;

  // Make sure the field map has been loaded.
  if (m_efields.empty()) throw Exception("Map not available");

  status = 0;
  bool active = true;
  if (!GetField(x, y, z, m_efields, ex, ey, ez, p, active)) {
    status = -11;
    return;
  }
  if (!active) {
    status = -5;
    return;
  }
  m = m_medium;
  if (!m) status = -5;
}

void ComponentGrid::ElectricField(const double x, const double y,
                                  const double z, double& ex, double& ey,
                                  double& ez, Medium*& m, int& status) {
  double v = 0.;
  ElectricField(x, y, z, ex, ey, ez, v, m, status);
}

void ComponentGrid::SetUniformElectricField(const double ex, const double ey,
                                            const double ez) {
  if (!m_hasMesh) throw Exception("Mesh not set");

  // Initialiser les champs
  Initialise(m_efields);

  m_hasPotential = false;
  m_active.assign(m_nX[0], std::vector<std::vector<bool>>(
                               m_nX[1], std::vector<bool>(m_nX[2], true)));

  for (std::size_t i = 0; i < m_nX[0]; ++i) {
    for (std::size_t j = 0; j < m_nX[1]; ++j) {
      for (std::size_t k = 0; k < m_nX[2]; ++k) {
        m_efields[i][j][k].fx = ex;
        m_efields[i][j][k].fy = ey;
        m_efields[i][j][k].fz = ez;
      }
    }
  }
}

void ComponentGrid::WeightingField(const double x, const double y,
                                   const double z, double& wx, double& wy,
                                   double& wz, const std::string& /*label*/) {
  wx = wy = wz = 0.;
  if (m_wfields.empty()) return;
  const double xx = x - m_wFieldOffset[0];
  const double yy = y - m_wFieldOffset[1];
  const double zz = z - m_wFieldOffset[2];
  double wp = 0.;
  bool active = true;
  GetField(xx, yy, zz, m_wfields, wx, wy, wz, wp, active);
}

double ComponentGrid::WeightingPotential(const double x, const double y,
                                         const double z,
                                         const std::string& /*label*/) {
  if (m_wfields.empty()) return 0.;
  const double xx = x - m_wFieldOffset[0];
  const double yy = y - m_wFieldOffset[1];
  const double zz = z - m_wFieldOffset[2];
  double wx = 0., wy = 0., wz = 0.;
  double wp = 0.;
  bool active = true;
  if (!GetField(xx, yy, zz, m_wfields, wx, wy, wz, wp, active)) return 0.;
  return wp;
}

void ComponentGrid::DelayedWeightingField(const double x, const double y,
                                          const double z, const double t,
                                          double& wx, double& wy, double& wz,
                                          const std::string& /*label*/) {
  wx = wy = wz = 0.;
  if (m_wdtimes.empty()) return;
  // Assume no weighting field for times outside the range of available maps.
  if (t < m_wdtimes.front() || t > m_wdtimes.back()) return;

  const double xx = x - m_wFieldOffset[0];
  const double yy = y - m_wFieldOffset[1];
  const double zz = z - m_wFieldOffset[2];

  const auto it1 = std::upper_bound(m_wdtimes.cbegin(), m_wdtimes.cend(), t);
  const auto it0 = std::prev(it1);

  const double dt = t - *it0;
  double wp = 0.;
  const std::size_t i0 = it0 - m_wdtimes.cbegin();
  double wx0 = 0., wy0 = 0., wz0 = 0.;
  bool active = true;
  if (!GetField(xx, yy, zz, m_wdfields[i0], wx0, wy0, wz0, wp, active)) return;

  if (dt < Small || it1 == m_wdtimes.cend()) {
    wx = wx0;
    wy = wy0;
    wz = wz0;
    return;
  }
  const std::size_t i1 = it1 - m_wdtimes.cbegin();
  double wx1 = 0., wy1 = 0., wz1 = 0.;
  if (!GetField(xx, yy, zz, m_wdfields[i1], wx1, wy1, wz1, wp, active)) return;

  const double f1 = dt / (*it1 - *it0);
  const double f0 = 1. - f1;
  wx = f0 * wx0 + f1 * wx1;
  wy = f0 * wy0 + f1 * wy1;
  wz = f0 * wz0 + f1 * wz1;
}

double ComponentGrid::DelayedWeightingPotential(const double x, const double y,
                                                const double z, const double t,
                                                const std::string& /*label*/) {
  if (m_wdtimes.empty()) return 0.;
  // Outside the range of the available maps?
  if (t < m_wdtimes.front() || t > m_wdtimes.back()) return 0.;

  const double xx = x - m_wFieldOffset[0];
  const double yy = y - m_wFieldOffset[1];
  const double zz = z - m_wFieldOffset[2];

  const auto it1 = std::upper_bound(m_wdtimes.cbegin(), m_wdtimes.cend(), t);
  const auto it0 = std::prev(it1);

  const double dt = t - *it0;
  const std::size_t i0 = it0 - m_wdtimes.cbegin();
  double wp0 = 0., wx0 = 0., wy0 = 0., wz0 = 0.;
  bool active = true;
  if (!GetField(xx, yy, zz, m_wdfields[i0], wx0, wy0, wz0, wp0, active))
    return 0.;

  if (dt < Small || it1 == m_wdtimes.cend()) return wp0;

  const std::size_t i1 = it1 - m_wdtimes.cbegin();
  double wp1 = 0., wx1 = 0., wy1 = 0., wz1 = 0.;
  if (!GetField(xx, yy, zz, m_wdfields[i1], wx1, wy1, wz1, wp1, active))
    return 0.;

  const double f1 = dt / (*it1 - *it0);
  const double f0 = 1. - f1;
  return f0 * wp0 + f1 * wp1;
}

void ComponentGrid::DelayedWeightingPotentials(const double x, const double y,
                                              const double z,
                                              const std::string& /*label*/,
                                              std::vector<double>& dwp) {
  // The point is the same for every time slice, so it is located once and
  // only the potential is interpolated for each map (the field components,
  // which GetField would also compute, are not needed here).
  dwp.assign(m_wdtimes.size(), 0.);
  if (m_wdtimes.empty()) return;
  Stencil s;
  if (!Locate(x - m_wFieldOffset[0], y - m_wFieldOffset[1],
              z - m_wFieldOffset[2], s)) {
    return;
  }
  const std::size_t nt = m_wdtimes.size();
  for (std::size_t i = 0; i < nt; ++i) {
    dwp[i] = Interpolate(m_wdfields[i], s);
  }
}

void ComponentGrid::SetWeightingFieldOffset(const double x, const double y,
                                            const double z) {
  m_wFieldOffset = {x, y, z};
}

void ComponentGrid::MagneticField(const double x, const double y,
                                  const double z, double& bx, double& by,
                                  double& bz, int& status) {
  status = 0;
  if (m_bfields.empty()) {
    return Component::MagneticField(x, y, z, bx, by, bz, status);
  }

  double p = 0.;
  bool active = true;
  if (!GetField(x, y, z, m_bfields, bx, by, bz, p, active)) {
    status = -11;
  }
}

bool ComponentGrid::HasMagneticField() const {
  return m_bfields.empty() ? Component::HasMagneticField() : true;
}

double ComponentGrid::StepSizeHint(const double x, const double y,
                                   const double z) {
  double r = 0.;
  if (m_coordinates == Coordinates::Cylindrical) {
    r = sqrt(x * x + y * y);
  } else if (m_coordinates == Coordinates::CylindricalY) {
    const double dx = x - m_x0;
    const double dz = z - m_z0;
    r = sqrt(dx * dx + dz * dz);
  }
  double dmin = std::numeric_limits<double>::max();
  for (size_t i = 0; i < 3; ++i) {
    if (m_nX[i] < 2 || !(m_sX[i] > 0.)) continue;
    double d = 1. / m_sX[i];
    // Azimuthal spacing of a cylindrical mesh.
    if (m_coordinates == Coordinates::Cylindrical && i == 1) d *= r;
    if (d > 0.) dmin = std::min(dmin, d);
  }
  return dmin < std::numeric_limits<double>::max() ? dmin : -1.;
}

Medium* ComponentGrid::GetMedium(const double x, const double y,
                                 const double z) {
  // Make sure the field map has been loaded.
  if (m_efields.empty()) throw Exception("Map not available");

  std::array<double, 3> xx = {x, y, z};
  if (m_coordinates == Coordinates::Cylindrical) {
    if (fabs(x) > Small || fabs(y) > Small) {
      xx[0] = sqrt(x * x + y * y);
      xx[1] = atan2(y, x);
    }
  } else if (m_coordinates == Coordinates::CylindricalY) {
    const double dx = x - m_x0;
    const double dz = z - m_z0;
    xx[0] = std::sqrt(dx * dx + dz * dz);
    xx[1] = y;
    xx[2] = 0.;
  }
  for (size_t i = 0; i < 3; ++i) {
    const Symmetry sym = m_symmetries.GetSymmetries(i);
    if (sym.Has(Symmetry::Type::Periodic) || sym.Has(Symmetry::Type::Mirror))
      continue;
    if (xx[i] < m_xMin[i] || xx[i] > m_xMax[i]) return nullptr;
  }
  if (m_active.empty()) return m_medium;
  for (size_t i = 0; i < 3; ++i) {
    bool mirrored = false;
    Symmetry sym = m_symmetries.GetSymmetries(i);
    xx[i] = Reduce(xx[i], m_xMin[i], m_xMax[i], sym, mirrored);
  }
  // Get the indices.
  const double sx = (xx[0] - m_xMin[0]) * m_sX[0];
  const double sy = (xx[1] - m_xMin[1]) * m_sX[1];
  const double sz = (xx[2] - m_xMin[2]) * m_sX[2];
  const std::size_t i0 = static_cast<std::size_t>(std::floor(sx));
  const std::size_t j0 = static_cast<std::size_t>(std::floor(sy));
  const std::size_t k0 = static_cast<std::size_t>(std::floor(sz));
  const std::size_t i1 = std::min(i0 + 1, m_nX[0] - 1);
  const std::size_t j1 = std::min(j0 + 1, m_nX[1] - 1);
  const std::size_t k1 = std::min(k0 + 1, m_nX[2] - 1);
  if (m_active[i0][j0][k0] && m_active[i0][j0][k1] && m_active[i0][j1][k0] &&
      m_active[i0][j1][k1] && m_active[i1][j0][k0] && m_active[i1][j0][k1] &&
      m_active[i1][j1][k0] && m_active[i1][j1][k1]) {
    return m_medium;
  }
  return nullptr;
}

bool ComponentGrid::SetMesh(const std::size_t nx, const std::size_t ny,
                            const std::size_t nz, const double xmin,
                            const double xmax, const double ymin,
                            const double ymax, const double zmin,
                            const double zmax) {
  Reset();
  if (nx == 0 || ny == 0 || nz == 0)
    throw Exception("Number of mesh elements must be positive");
  if (xmin >= xmax) throw Exception("Invalid x range");
  if (ymin >= ymax) throw Exception("Invalid y range");
  if (zmin >= zmax) throw Exception("Invalid z range");
  if ((m_coordinates == Coordinates::Cylindrical ||
       m_coordinates == Coordinates::CylindricalY) && xmin < 0.)
    throw Exception("Radial coordinates must be >= 0");
  m_nX[0] = nx;
  m_nX[1] = ny;
  m_nX[2] = nz;
  m_xMin[0] = xmin;
  m_xMin[1] = ymin;
  m_xMin[2] = zmin;
  m_xMax[0] = xmax;
  m_xMax[1] = ymax;
  m_xMax[2] = zmax;
  constexpr double tol = 1.e-10;
  for (size_t i = 0; i < 3; ++i) {
    if (m_xMax[i] - m_xMin[i] > tol) {
      m_sX[i] = std::max(m_nX[i] - 1., 1.) / (m_xMax[i] - m_xMin[i]);
    } else {
      m_sX[i] = 0.;
    }
  }
  if (m_coordinates == Coordinates::Cylindrical) {
    if (fabs(m_xMax[1] - m_xMin[1] - Garfield::TwoPi) < tol) {
      if (!m_symmetries.Has(Symmetry::Type::PeriodicY)) {
        std::cerr << m_className << "::SetMesh: Enabling theta periodicity.\n";
      }
      m_symmetries.Activate(Symmetry::Type::PeriodicY);
      m_symmetries.Deactivate(Symmetry::Type::MirrorY);
    }
  }
  m_hasMesh = true;
  m_dV = m_sX[0] * m_sX[1] * m_sX[2];
  return true;
}

bool ComponentGrid::GetMesh(std::size_t& nx, std::size_t& ny, std::size_t& nz,
                            double& xmin, double& xmax, double& ymin,
                            double& ymax, double& zmin, double& zmax) const {
  if (!m_hasMesh) return false;
  nx = m_nX[0];
  ny = m_nX[1];
  nz = m_nX[2];
  xmin = m_xMin[0];
  ymin = m_xMin[1];
  zmin = m_xMin[2];
  xmax = m_xMax[0];
  ymax = m_xMax[1];
  zmax = m_xMax[2];
  return true;
}

void ComponentGrid::SetCylindricalCoordinates() {
  if (m_xMin[0] < 0. || m_xMax[0] < 0.)
    throw Exception("Invalid mesh limits. Radial coordinate must be >= 0");
  if (m_symmetries.Has(Symmetry::Type::PeriodicY) ||
      m_symmetries.Has(Symmetry::Type::MirrorY)) {
    const double s = m_xMax[1] - m_xMin[1];
    if (std::abs(TwoPi - s * int(TwoPi / s)) > 1.e-4) {
      std::cerr << m_className << "::SetCylindricalCoordinates:\n"
                << "    Angular range does not divide 2 pi.\n"
                << "    Switching off periodicity.\n";
      m_symmetries.Deactivate(Symmetry::Type::PeriodicY);
      m_symmetries.Deactivate(Symmetry::Type::MirrorY);
    }
  }
  m_coordinates = Coordinates::Cylindrical;
}

void ComponentGrid::SetCylindricalYCoordinates() {
  if (m_xMin[0] < 0. || m_xMax[0] < 0.)
    throw Exception("Invalid mesh limits. Radial coordinate must be >= 0");
  m_coordinates = Coordinates::CylindricalY;
}

void ComponentGrid::UpdateCentre(const double x0, const double z0) {
  m_x0 = x0;
  m_z0 = z0;
}

bool ComponentGrid::FillFromComponent(Component* src) {
  if (!src) {
    std::cerr << m_className << "::FillFromComponent: source is nullptr.\n";
    return false;
  }
  if (!m_hasMesh) throw Exception("Mesh not set");
  Initialise(m_efields);
  const double dr = m_nX[0] > 1
                        ? (m_xMax[0] - m_xMin[0]) / double(m_nX[0] - 1)
                        : 0.;
  const double dy = m_nX[1] > 1
                        ? (m_xMax[1] - m_xMin[1]) / double(m_nX[1] - 1)
                        : 0.;
  const std::size_t nr = m_nX[0];
  std::cout << m_className << "::FillFromComponent: Filling grid.\n";
  PrintProgress(0.);

  std::atomic<std::size_t> nDone{0};

  auto fillSlices = [&](std::size_t iBegin, std::size_t iEnd) {
#if defined(_OPENMP)
    omp_set_num_threads(1);
#endif
    for (std::size_t i = iBegin; i < iEnd; ++i) {
      const double r = m_xMin[0] + i * dr;
      for (std::size_t j = 0; j < m_nX[1]; ++j) {
        const double y = m_xMin[1] + j * dy;
        double ex = 0., ey = 0., ez = 0., v = 0.;
        Medium* med = nullptr;
        int status = 0;
        src->ElectricField(m_x0 + r, y, m_z0, ex, ey, ez, v, med, status);
        auto& node = m_efields[i][j][0];
        node.fx = ex;
        node.fy = ey;
        node.fz = 0.;
        node.v  = v;
      }
      ++nDone;
    }
  };

  if (m_nThreads <= 1) {
    for (std::size_t i = 0; i < nr; ++i) {
      fillSlices(i, i + 1);
      PrintProgress(double(nDone.load()) / double(nr));
    }
  } else {
    const std::size_t nT = std::min<std::size_t>(m_nThreads, nr);
    const std::size_t chunk = (nr + nT - 1) / nT;
    std::vector<std::future<void>> futures;
    futures.reserve(nT);
    for (std::size_t t = 0; t < nT; ++t) {
      const std::size_t begin = t * chunk;
      const std::size_t end = std::min(begin + chunk, nr);
      if (begin >= end) continue;
      futures.emplace_back(
          std::async(std::launch::async, fillSlices, begin, end));
    }
    // Poll progress from the main thread while workers run.
    for (;;) {
      std::this_thread::sleep_for(std::chrono::milliseconds(100));
      const std::size_t done = nDone.load();
      PrintProgress(double(done) / double(nr));
      if (done >= nr) break;
    }
    for (auto& f : futures) f.get();
    PrintProgress(1.);
  }
  std::cout << "\n";
  return true;
}

void ComponentGrid::EnableMultithreading(const unsigned nThreads) {
  const unsigned maxThreads = std::thread::hardware_concurrency();
  if (nThreads > maxThreads) {
    std::cerr << m_className << "::EnableMultithreading:\n    "
              << "Requested " << nThreads << " threads but hardware supports "
              << maxThreads << ". Using " << maxThreads << ".\n";
    m_nThreads = maxThreads;
  } else if (nThreads < 1) {
    m_nThreads = maxThreads > 0 ? maxThreads : 1;
  } else {
    m_nThreads = nThreads;
  }
}

bool ComponentGrid::LoadElectricField(const std::string& fname,
                                      const std::string& fmt, const bool withP,
                                      const bool withFlag, const double scaleX,
                                      const double scaleE,
                                      const double scaleP) {
  m_efields.clear();
  m_hasPotential = false;
  m_active.assign(m_nX[0], std::vector<std::vector<bool>>(
                               m_nX[1], std::vector<bool>(m_nX[2], true)));
  // Read the file.
  m_pMin = withP ? +1. : 0.;
  m_pMax = withP ? -1. : 0.;
  if (!LoadData(fname, fmt, withP, withFlag, scaleX, scaleE, scaleP,
                m_efields)) {
    m_efields.clear();
    return false;
  }
  if (withP) m_hasPotential = true;
  return true;
}

bool ComponentGrid::LoadWeightingField(const std::string& fname,
                                       const std::string& fmt, const bool withP,
                                       const double scaleX, const double scaleE,
                                       const double scaleP) {
  // Read the file.
  if (!LoadData(fname, fmt, withP, false, scaleX, scaleE, scaleP, m_wfields)) {
    m_wfields.clear();
    return false;
  }
  return true;
}

bool ComponentGrid::LoadWeightingField(const std::string& fname,
                                       const std::string& fmt, const double t,
                                       const bool withP, const double scaleX,
                                       const double scaleE,
                                       const double scaleP) {
  std::vector<std::vector<std::vector<Node>>> wfield;
  // Read the file.
  if (!LoadData(fname, fmt, withP, false, scaleX, scaleE, scaleP, wfield)) {
    return false;
  }
  if (m_wdtimes.empty() || t > m_wdtimes.back()) {
    m_wdtimes.push_back(t);
    m_wdfields.push_back(std::move(wfield));
  } else {
    const auto it = std::upper_bound(m_wdtimes.begin(), m_wdtimes.end(), t);
    const auto n = std::distance(m_wdtimes.begin(), it);
    m_wdtimes.insert(it, t);
    m_wdfields.insert(m_wdfields.begin() + n, std::move(wfield));
  }
  return true;
}

bool ComponentGrid::LoadMagneticField(const std::string& fname,
                                      const std::string& fmt,
                                      const double scaleX,
                                      const double scaleB) {
  // Read the file.
  if (!LoadData(fname, fmt, false, false, scaleX, scaleB, 1., m_bfields)) {
    m_bfields.clear();
    return false;
  }
  return true;
}

bool ComponentGrid::SaveElectricField(Component* cmp,
                                      const std::string& filename,
                                      const std::string& format) {
  if (!cmp) throw Exception("cmp is nullptr");
  if (!m_hasMesh) throw Exception("Mesh not set");
  const auto fmt = GetFormat(format);
  if (fmt == Format::Unknown)
    throw Exception("Unknown format (" + format + ")");
  std::ofstream outfile;
  outfile.open(filename, std::ios::out);
  if (!outfile) throw Exception("Could not open file " + filename);
  std::cout << m_className << "::SaveElectricField:\n"
            << "    Exporting field/potential to " << filename << ".\n"
            << "    Be patient...\n";
  PrintProgress(0.);
  outfile << "# XMIN = " << m_xMin[0] << ", XMAX = " << m_xMax[0]
          << ", NX = " << m_nX[0] << "\n";
  outfile << "# YMIN = " << m_xMin[1] << ", YMAX = " << m_xMax[1]
          << ", NY = " << m_nX[1] << "\n";
  outfile << "# ZMIN = " << m_xMin[2] << ", ZMAX = " << m_xMax[2]
          << ", NZ = " << m_nX[2] << "\n";

  const std::size_t nValues = m_nX[0] * m_nX[1] * m_nX[2];
  const std::size_t nPrint =
      std::pow(10, static_cast<std::size_t>(
                       std::max(std::floor(std::log10(nValues)) - 1, 1.)));
  std::size_t nLines = 0;
  Medium* medium = nullptr;
  int status = 0;
  const double dx = (m_xMax[0] - m_xMin[0]) / std::max(m_nX[0] - 1., 1.);
  const double dy = (m_xMax[1] - m_xMin[1]) / std::max(m_nX[1] - 1., 1.);
  const double dz = (m_xMax[2] - m_xMin[2]) / std::max(m_nX[2] - 1., 1.);
  for (std::size_t i = 0; i < m_nX[0]; ++i) {
    const double x = m_xMin[0] + i * dx;
    for (std::size_t j = 0; j < m_nX[1]; ++j) {
      const double y = m_xMin[1] + j * dy;
      for (std::size_t k = 0; k < m_nX[2]; ++k) {
        const double z = m_xMin[2] + k * dz;
        if (fmt == Format::XY) {
          outfile << x << "  " << y << "  ";
        } else if (fmt == Format::XZ) {
          outfile << x << "  " << z << "  ";
        } else if (fmt == Format::XYZ) {
          outfile << x << "  " << y << "  " << z << "  ";
        } else if (fmt == Format::IJ) {
          outfile << i << "  " << j << "  ";
        } else if (fmt == Format::IK) {
          outfile << i << "  " << k << "  ";
        } else if (fmt == Format::IJK) {
          outfile << i << "  " << j << "  " << k << "  ";
        } else if (fmt == Format::YXZ) {
          outfile << y << "  " << x << "  " << z << "  ";
        }
        if (m_coordinates == Coordinates::Cylindrical) {
          const double ct = cos(y);
          const double st = sin(y);
          double ex = 0., ey = 0., ez = 0., v = 0.;
          cmp->ElectricField(x * ct, x * st, z, ex, ey, ez, v, medium, status);
          const double er = +ex * ct + ey * st;
          const double et = -ex * st + ey * ct;
          outfile << er << "  " << et << "  " << ez << "  " << v << "\n";
        } else {
          double ex = 0., ey = 0., ez = 0., v = 0.;
          cmp->ElectricField(x, y, z, ex, ey, ez, v, medium, status);
          outfile << ex << "  " << ey << "  " << ez << "  " << v << "\n";
        }
        ++nLines;
        if (nLines % nPrint == 0) PrintProgress(double(nLines) / nValues);
      }
    }
  }
  outfile.close();
  std::cout << std::endl << m_className << "::SaveElectricField: Done.\n";
  return true;
}

bool ComponentGrid::SaveElectricFieldROOT(Component* cmp,
                                          const std::string& filename,
                                          const std::string& format) {
  if (!cmp) throw Exception("cmp is nullptr");
  if (!m_hasMesh) throw Exception("Mesh not set");
  const auto fmt = GetFormat(format);
  if (fmt == Format::Unknown)
    throw Exception("Unknown format (" + format + ")");
  std::ofstream outfile;
  outfile.open(filename, std::ios::out);
  if (!outfile) throw Exception("Could not open file " + filename);
  std::cout << m_className << "::SaveElectricField:\n"
            << "    Exporting field/potential to " << filename << ".\n"
            << "    Be patient...\n";

  TFile f(filename.c_str(), "RECREATE");

  // Header metadata tree
  TTree header("header", "Grid metadata");
  double xmin = m_xMin[0], xmax = m_xMax[0];
  double ymin = m_xMin[1], ymax = m_xMax[1];
  double zmin = m_xMin[2], zmax = m_xMax[2];
  int nx = m_nX[0], ny = m_nX[1], nz = m_nX[2];

  header.Branch("xmin", &xmin);
  header.Branch("xmax", &xmax);
  header.Branch("nx", &nx);
  header.Branch("ymin", &ymin);
  header.Branch("ymax", &ymax);
  header.Branch("ny", &ny);
  header.Branch("zmin", &zmin);
  header.Branch("zmax", &zmax);
  header.Branch("nz", &nz);
  header.Fill();

  PrintProgress(0.);
  TTree tree("field", "Electric Field Grid");

  double x, y, z, ex, ey, ez, er, et, v;
  int iS, jS, kS;

  if (fmt == Format::XY) {
    tree.Branch("x", &x);
    tree.Branch("y", &y);
  } else if (fmt == Format::XZ) {
    tree.Branch("x", &x);
    tree.Branch("z", &z);
  } else if (fmt == Format::XYZ) {
    tree.Branch("x", &x);
    tree.Branch("y", &y);
    tree.Branch("z", &z);
  } else if (fmt == Format::IJ) {
    tree.Branch("i", &iS);
    tree.Branch("j", &jS);
  } else if (fmt == Format::IK) {
    tree.Branch("i", &iS);
    tree.Branch("k", &kS);
  } else if (fmt == Format::IJK) {
    tree.Branch("i", &iS);
    tree.Branch("j", &jS);
    tree.Branch("k", &kS);
  } else if (fmt == Format::YXZ) {
    tree.Branch("x", &x);
    tree.Branch("y", &y);
    tree.Branch("z", &z);
  }
  if (m_coordinates == Coordinates::Cylindrical) {
    tree.Branch("er", &er);
    tree.Branch("et", &et);
    tree.Branch("ez", &ez);
    tree.Branch("v", &v);
  } else {
    tree.Branch("ex", &ex);
    tree.Branch("ey", &ey);
    tree.Branch("ez", &ez);
    tree.Branch("v", &v);
  }

  const std::size_t nValues = m_nX[0] * m_nX[1] * m_nX[2];
  const std::size_t nPrint =
      std::pow(10, static_cast<std::size_t>(
                       std::max(std::floor(std::log10(nValues)) - 1, 1.)));
  std::size_t nLines = 0;
  Medium* medium = nullptr;
  int status = 0;
  const double dx = (m_xMax[0] - m_xMin[0]) / std::max(m_nX[0] - 1., 1.);
  const double dy = (m_xMax[1] - m_xMin[1]) / std::max(m_nX[1] - 1., 1.);
  const double dz = (m_xMax[2] - m_xMin[2]) / std::max(m_nX[2] - 1., 1.);
  for (std::size_t i = 0; i < m_nX[0]; ++i) {
    iS = i;
    x = m_xMin[0] + i * dx;
    for (std::size_t j = 0; j < m_nX[1]; ++j) {
      jS = j;
      y = m_xMin[1] + j * dy;
      for (std::size_t k = 0; k < m_nX[2]; ++k) {
        kS = k;
        z = m_xMin[2] + k * dz;
        if (m_coordinates == Coordinates::Cylindrical) {
          const double ct = cos(y);
          const double st = sin(y);
          ex = 0.;
          ey = 0.;
          ez = 0.;
          v = 0.;
          cmp->ElectricField(x * ct, x * st, z, ex, ey, ez, v, medium, status);
          er = +ex * ct + ey * st;
          et = -ex * st + ey * ct;
          outfile << er << "  " << et << "  " << ez << "  " << v << "\n";
        } else {
          ex = 0.;
          ey = 0.;
          ez = 0.;
          v = 0.;
          cmp->ElectricField(x, y, z, ex, ey, ez, v, medium, status);
          outfile << ex << "  " << ey << "  " << ez << "  " << v << "\n";
        }
        tree.Fill();
        ++nLines;
        if (nLines % nPrint == 0) PrintProgress(double(nLines) / nValues);
      }
    }
  }
  header.Write();
  tree.Write();
  f.Close();
  std::cout << std::endl << m_className << "::SaveElectricField: Done.\n";
  return true;
}

bool ComponentGrid::SaveElectricField(Component* cmp) {
  if (!cmp) throw Exception("cmp is nullptr");
  if (!m_hasMesh) throw Exception("Mesh not set");

  Initialise(m_efields);

  std::cout << m_className << "::SaveElectricField:\n"
            << "    Saving field/potential.\n"
            << "    Be patient...\n";
  PrintProgress(0.);

  const std::size_t nValues = m_nX[0] * m_nX[1] * m_nX[2];
  const std::size_t nPrint =
      std::pow(10, static_cast<std::size_t>(
                       std::max(std::floor(std::log10(nValues)) - 1, 1.)));
  std::size_t nLines = 0;
  Medium* medium = nullptr;
  int status = 0;
  const double dx = (m_xMax[0] - m_xMin[0]) / std::max(m_nX[0] - 1., 1.);
  const double dy = (m_xMax[1] - m_xMin[1]) / std::max(m_nX[1] - 1., 1.);
  const double dz = (m_xMax[2] - m_xMin[2]) / std::max(m_nX[2] - 1., 1.);
  for (std::size_t i = 0; i < m_nX[0]; ++i) {
    const double x = m_xMin[0] + i * dx;
    for (std::size_t j = 0; j < m_nX[1]; ++j) {
      const double y = m_xMin[1] + j * dy;
      for (std::size_t k = 0; k < m_nX[2]; ++k) {
        const double z = m_xMin[2] + k * dz;
        double ex = 0., ey = 0., ez = 0., v = 0.;
        if (m_coordinates == Coordinates::Cylindrical) {
          const double ct = cos(y);
          const double st = sin(y);
          cmp->ElectricField(x * ct, x * st, z, ex, ey, ez, v, medium, status);
        } else {
          cmp->ElectricField(x, y, z, ex, ey, ez, v, medium, status);
        }
        m_efields[i][j][k].fx = ex;
        m_efields[i][j][k].fy = ey;
        m_efields[i][j][k].fz = ez;
        m_efields[i][j][k].v = v;

        ++nLines;
        if (nLines % nPrint == 0) PrintProgress(double(nLines) / nValues);
      }
    }
  }
  std::cout << std::endl << m_className << "::SaveElectricField: Done.\n";
  return true;
}

bool ComponentGrid::AddElectricField(ComponentGrid* cmp, const double scale,
                                     const double xShift, const double yShift,
                                     const double zShift) {
  if (!cmp) throw Exception("cmp is nullptr");
  if (!m_hasMesh) {
    std::cerr << m_className << "::AddElectricField: Taking mesh from input\n";

    std::size_t nx, ny, nz;
    double xmin, xmax, ymin;
    double ymax, zmin, zmax;
    cmp->GetMesh(nx, ny, nz, xmin, xmax, ymin, ymax, zmin, zmax);
    SetMesh(nx, ny, nz, xmin, xmax, ymin, ymax, zmin, zmax);
  }

  if (m_efields.empty()) Initialise(m_efields);

  if (m_debug)
    std::cout << m_className << "::AddElectricField:\n"
              << "    Copying field/potential.\n";

  std::vector<std::vector<std::vector<Node>>> efieldsCopy;
  cmp->GetFieldOnGrid(efieldsCopy);

  for (size_t i = 0; i < m_nX[0]; ++i) {
    for (size_t j = 0; j < m_nX[1]; ++j) {
      for (size_t k = 0; k < m_nX[2]; ++k) {
        const double dx = (m_xMax[0] - m_xMin[0]) / std::max(m_nX[0] - 1., 1.);
        const double dy = (m_xMax[1] - m_xMin[1]) / std::max(m_nX[1] - 1., 1.);
        const double dz = (m_xMax[2] - m_xMin[2]) / std::max(m_nX[2] - 1., 1.);
        const double x = m_xMin[0] + i * dx - xShift;
        const double y = m_xMin[1] + j * dy - yShift;
        const double z = m_xMin[2] + k * dz - zShift;

        std::size_t iCopy, jCopy, kCopy;
        const bool inArea = cmp->GetNodeIndex(x, y, z, iCopy, jCopy, kCopy);
        if (!inArea) continue;

        m_efields[i][j][k].fx += efieldsCopy[iCopy][jCopy][kCopy].fx * scale;
        m_efields[i][j][k].fy += efieldsCopy[iCopy][jCopy][kCopy].fy * scale;
        m_efields[i][j][k].fz += efieldsCopy[iCopy][jCopy][kCopy].fz * scale;
        m_efields[i][j][k].v += efieldsCopy[iCopy][jCopy][kCopy].v * scale;
      }
    }
  }

  if (m_debug)
    std::cout << std::endl << m_className << "::AddElectricField: Done.\n";
  return true;
}

bool ComponentGrid::AddElectricField(Component* cmp, const double scale) {
  if (!cmp) throw Exception("cmp is nullptr");

  if (m_efields.empty()) Initialise(m_efields);

  double spacing;
  std::array<double, 3> coords;
  std::array<size_t, 3> indices;
  double ex, ey, ez, v;
  Garfield::Medium* m;
  int stat;

  for (size_t i = 0; i < m_nX[0]; ++i) {
    for (size_t j = 0; j < m_nX[1]; ++j) {
      for (size_t k = 0; k < m_nX[2]; ++k) {
        indices = {i, j, k};
        for (int l = 0; l < 3; ++l) {
          spacing = (m_xMax[l] - m_xMin[l]) / std::max(m_nX[l] - 1., 1.);
          coords[l] = m_xMin[l] + indices[l] * spacing;
        }
        cmp->ElectricField(coords[0], coords[1], coords[2], ex, ey, ez, v, m,
                           stat);

        m_efields[i][j][k].fx = ex * scale;
        m_efields[i][j][k].fy = ey * scale;
        m_efields[i][j][k].fz = ez * scale;
        m_efields[i][j][k].v = v * scale;
      }
    }
  }

  if (m_debug)
    std::cout << std::endl << m_className << "::AddElectricField: Done.\n";
  return true;
}

bool ComponentGrid::SaveWeightingField(Component* cmp, const std::string& id,
                                       const std::string& filename,
                                       const std::string& format) {
  if (!cmp) throw Exception("cmp is nullptr");
  if (!m_hasMesh) throw Exception("Mesh not set");
  const auto fmt = GetFormat(format);
  if (fmt == Format::Unknown)
    throw Exception("Unknown format (" + format + ")");
  std::ofstream outfile;
  outfile.open(filename, std::ios::out);
  if (!outfile) throw Exception("Could not open file " + filename);
  std::cout << m_className << "::SaveWeightingField:\n"
            << "    Exporting field/potential to " << filename << ".\n"
            << "    Be patient...\n";
  PrintProgress(0.);
  outfile << "# XMIN = " << m_xMin[0] << ", XMAX = " << m_xMax[0]
          << ", NX = " << m_nX[0] << "\n";
  outfile << "# YMIN = " << m_xMin[1] << ", YMAX = " << m_xMax[1]
          << ", NY = " << m_nX[1] << "\n";
  outfile << "# ZMIN = " << m_xMin[2] << ", ZMAX = " << m_xMax[2]
          << ", NZ = " << m_nX[2] << "\n";
  const std::size_t nValues = m_nX[0] * m_nX[1] * m_nX[2];
  const std::size_t nPrint =
      std::pow(10, static_cast<std::size_t>(
                       std::max(std::floor(std::log10(nValues)) - 1, 1.)));
  std::size_t nLines = 0;
  const double dx = (m_xMax[0] - m_xMin[0]) / std::max(m_nX[0] - 1., 1.);
  const double dy = (m_xMax[1] - m_xMin[1]) / std::max(m_nX[1] - 1., 1.);
  const double dz = (m_xMax[2] - m_xMin[2]) / std::max(m_nX[2] - 1., 1.);
  for (std::size_t i = 0; i < m_nX[0]; ++i) {
    const double x = m_xMin[0] + i * dx;
    for (std::size_t j = 0; j < m_nX[1]; ++j) {
      const double y = m_xMin[1] + j * dy;
      for (std::size_t k = 0; k < m_nX[2]; ++k) {
        const double z = m_xMin[2] + k * dz;
        if (fmt == Format::XY) {
          outfile << x << "  " << y << "  ";
        } else if (fmt == Format::XZ) {
          outfile << x << "  " << z << "  ";
        } else if (fmt == Format::XYZ) {
          outfile << x << "  " << y << "  " << z << "  ";
        } else if (fmt == Format::IJ) {
          outfile << i << "  " << j << "  ";
        } else if (fmt == Format::IK) {
          outfile << i << "  " << k << "  ";
        } else if (fmt == Format::IJK) {
          outfile << i << "  " << j << "  " << k << "  ";
        } else if (fmt == Format::YXZ) {
          outfile << y << "  " << x << "  " << z << "  ";
        }
        if (m_coordinates == Coordinates::Cylindrical) {
          const double ct = cos(y);
          const double st = sin(y);
          double wx = 0., wy = 0., wz = 0.;
          cmp->WeightingField(x * ct, x * st, z, wx, wy, wz, id);
          const double v = cmp->WeightingPotential(x * ct, x * st, z, id);
          const double wr = +wx * ct + wy * st;
          const double wt = -wx * st + wy * ct;
          outfile << wr << "  " << wt << "  " << wz << "  " << v << "\n";
        } else {
          double wx = 0., wy = 0., wz = 0.;
          cmp->WeightingField(x, y, z, wx, wy, wz, id);
          const double v = cmp->WeightingPotential(x, y, z, id);
          outfile << wx << "  " << wy << "  " << wz << "  " << v << "\n";
        }
        ++nLines;
        if (nLines % nPrint == 0) PrintProgress(double(nLines) / nValues);
      }
    }
  }
  outfile.close();
  std::cout << std::endl << m_className << "::SaveWeightingField: Done.\n";
  return true;
}

bool ComponentGrid::LoadMesh(const std::string& filename, std::string format,
                             const double scaleX) {
  const auto fmt = GetFormat(format);
  if (fmt == Format::Unknown)
    throw Exception("Unknown format (" + format + ")");

  // Keep track of which mesh parameters we have found.
  std::bitset<9> found;
  found.reset();
  double xmin = 0., ymin = 0., zmin = 0.;
  double xmax = 0., ymax = 0., zmax = 0.;
  std::size_t nx = 0, ny = 0, nz = 0;
  bool cylindrical = (m_coordinates == Coordinates::Cylindrical);
  // Parse the comment lines in the file.

  bool isRoot = (filename.find(".root") != std::string::npos);

  if (isRoot) {
    TFile file(filename.c_str(), "READ");
    if (file.IsZombie())
      throw Exception("Could not open ROOT file " + filename);

    TTree* header = (TTree*)file.Get("header");
    if (!header) throw Exception("Tree 'header' not found");

    header->SetBranchAddress("xmin", &xmin);
    header->SetBranchAddress("xmax", &xmax);
    header->SetBranchAddress("ymin", &ymin);
    header->SetBranchAddress("ymax", &ymax);
    header->SetBranchAddress("zmin", &zmin);
    header->SetBranchAddress("zmax", &zmax);
    header->SetBranchAddress("nx", &nx);
    header->SetBranchAddress("ny", &ny);
    header->SetBranchAddress("nz", &nz);

    header->GetEntry(0);

    return SetMesh(nx, ny, nz, xmin, xmax, ymin, ymax, zmin, zmax);
  }

  std::ifstream infile(filename);
  if (!infile) throw Exception("Could not open file " + filename);
  std::string line;
  std::size_t nLines = 0;
  // Read the file line by line.
  while (std::getline(infile, line)) {
    ++nLines;
    // Strip white space from the beginning of the line.
    ltrim(line);
    // Skip empty lines.
    if (line.empty()) continue;
    // Skip lines that are not comments.
    if (!IsComment(line)) continue;
    std::size_t pos0 = 0;
    std::size_t pos1 = line.find("=", pos0);
    while (pos1 != std::string::npos) {
      std::string key = line.substr(pos0, pos1 - pos0);
      std::transform(key.begin(), key.end(), key.begin(), toupper);
      const std::size_t pos2 = line.find_first_of(",;", pos1 + 1);
      std::istringstream val(line.substr(pos1 + 1, pos2 - pos1 - 1));
      if (key.find("XMIN") != std::string::npos) {
        val >> xmin;
        found.set(0);
      } else if (key.find("YMIN") != std::string::npos) {
        val >> ymin;
        found.set(1);
      } else if (key.find("ZMIN") != std::string::npos) {
        val >> zmin;
        found.set(2);
      } else if (key.find("XMAX") != std::string::npos) {
        val >> xmax;
        found.set(3);
      } else if (key.find("YMAX") != std::string::npos) {
        val >> ymax;
        found.set(4);
      } else if (key.find("ZMAX") != std::string::npos) {
        val >> zmax;
        found.set(5);
      } else if (key.find("NX") != std::string::npos) {
        val >> nx;
        found.set(6);
      } else if (key.find("NY") != std::string::npos) {
        val >> ny;
        found.set(7);
      } else if (key.find("NZ") != std::string::npos) {
        val >> nz;
        found.set(8);
      } else if (key.find("CYLINDRICAL") != std::string::npos) {
        cylindrical = true;
      }
      if (pos2 == std::string::npos) break;
      pos0 = pos2 + 1;
      pos1 = line.find("=", pos0);
    }
  }
  infile.close();

  if (fmt == Format::XY || fmt == Format::IJ) {
    // Try to complement missing information on the z-range.
    if (!found[8]) {
      nz = 1;
      found.set(8);
    }
    if (!found[2]) {
      if (found[0] || found[1] || found[3] || found[4] || found[5]) {
        zmin = -std::max(
            {fabs(xmin), fabs(xmax), fabs(ymin), fabs(ymax), fabs(zmax)});
      } else {
        zmin = -100.;
      }
      found.set(2);
    }
    if (!found[5]) {
      zmax = std::max(
          {fabs(xmin), fabs(xmax), fabs(ymin), fabs(ymax), fabs(zmin)});
      found.set(5);
    }
  } else if (fmt == Format::XZ || fmt == Format::IK) {
    // Try to complement missing information on the y/theta-range.
    if (!found[7]) {
      ny = 1;
      found.set(7);
    }
    if (cylindrical) {
      if (!found[1]) ymin = -Pi;
      if (!found[4]) ymax = +Pi;
      found.set(1);
      found.set(4);
    } else {
      if (!found[1]) {
        if (found[0] || found[2] || found[3] || found[4] || found[5]) {
          ymin = -std::max(
              {fabs(xmin), fabs(xmax), fabs(zmin), fabs(zmax), fabs(ymax)});
        } else {
          ymin = -100.;
        }
        found.set(1);
      }
      if (!found[4]) {
        ymax = std::max(
            {fabs(xmin), fabs(xmax), fabs(zmin), fabs(zmax), fabs(ymin)});
        found.set(4);
      }
    }
  }
  if (found.all()) {
    if (cylindrical && xmin < 0.)
      throw Exception("Radial coordinate must be >= 0");
    std::cout << m_className << "::LoadMesh:\n";
    std::printf("%12.6f < x [cm] < %12.6f, %5lu points\n", xmin, xmax, nx);
    std::printf("%12.6f < y [cm] < %12.6f, %5lu points\n", ymin, ymax, ny);
    std::printf("%12.6f < z [cm] < %12.6f, %5lu points\n", zmin, zmax, nz);
    if (cylindrical) {
      m_coordinates = Coordinates::Cylindrical;
    } else {
      m_coordinates = Coordinates::Cartesian;
    }
    return SetMesh(nx, ny, nz, xmin, xmax, ymin, ymax, zmin, zmax);
  }
  if ((fmt == Format::IJ || fmt == Format::IJK || fmt == Format::IK) &&
      !(found[0] && found[3]))
    throw Exception("x-limits not found");
  if ((fmt == Format::IJ || fmt == Format::IJK) && !(found[1] && found[4]))
    throw Exception("y-limits not found");
  if ((fmt == Format::IK || fmt == Format::IJK) && !(found[2] && found[5]))
    throw Exception("z-limits not found");

  std::size_t nValues = 0;
  infile.open(filename, std::ios::in);
  if (!infile) throw Exception("Could not open file " + filename);

  if (!found[0]) xmin = std::numeric_limits<double>::max();
  if (!found[1]) ymin = std::numeric_limits<double>::max();
  if (!found[2]) zmin = std::numeric_limits<double>::max();
  if (!found[3]) xmax = std::numeric_limits<double>::min();
  if (!found[4]) ymax = std::numeric_limits<double>::min();
  if (!found[5]) zmax = std::numeric_limits<double>::min();
  constexpr double tol = 1.e-10;
  auto cmp = [](double x, double y) {
    return x < y - tol * (std::fabs(x) + std::fabs(y));
  };
  std::set<double, decltype(cmp)> xLines(cmp);
  std::set<double, decltype(cmp)> yLines(cmp);
  std::set<double, decltype(cmp)> zLines(cmp);
  nLines = 0;
  bool bad = false;
  // Read the file line by line.
  while (std::getline(infile, line)) {
    ++nLines;
    // Strip white space from the beginning of the line.
    ltrim(line);
    // Skip empty lines.
    if (line.empty()) continue;
    // Skip comments.
    if (IsComment(line)) continue;
    std::istringstream data(line);
    if (fmt == Format::XY) {
      double x, y;
      data >> x >> y;
      if (data.fail()) {
        PrintError(m_className + "::LoadMesh", nLines, "coordinates");
        bad = true;
        break;
      }
      x *= scaleX;
      y *= scaleX;
      if (!found[0]) xmin = std::min(x, xmin);
      if (!found[1]) ymin = std::min(y, ymin);
      if (!found[3]) xmax = std::max(x, xmax);
      if (!found[4]) ymax = std::max(y, ymax);
      xLines.insert(x);
      yLines.insert(y);
    } else if (fmt == Format::XZ) {
      double x, z;
      data >> x >> z;
      if (data.fail()) {
        PrintError(m_className + "::LoadMesh", nLines, "coordinates");
        bad = true;
        break;
      }
      x *= scaleX;
      z *= scaleX;
      if (!found[0]) xmin = std::min(x, xmin);
      if (!found[2]) zmin = std::min(z, zmin);
      if (!found[3]) xmax = std::max(x, xmax);
      if (!found[5]) zmax = std::max(z, zmax);
      xLines.insert(x);
      zLines.insert(z);
    } else if (fmt == Format::XYZ) {
      double x, y, z;
      data >> x >> y >> z;
      if (data.fail()) {
        PrintError(m_className + "::LoadMesh", nLines, "coordinates");
        bad = true;
        break;
      }
      x *= scaleX;
      y *= scaleX;
      z *= scaleX;
      if (!found[0]) xmin = std::min(x, xmin);
      if (!found[1]) ymin = std::min(y, ymin);
      if (!found[2]) zmin = std::min(z, zmin);
      if (!found[3]) xmax = std::max(x, xmax);
      if (!found[4]) ymax = std::max(y, ymax);
      if (!found[5]) zmax = std::max(z, zmax);
      xLines.insert(x);
      yLines.insert(y);
      zLines.insert(z);
    } else if (fmt == Format::IJ) {
      std::size_t i = 0, j = 0;
      data >> i >> j;
      if (data.fail()) {
        PrintError(m_className + "::LoadMesh", nLines, "indices");
        bad = true;
        break;
      }
      if (!found[6]) nx = std::max(nx, i);
      if (!found[7]) ny = std::max(ny, j);
    } else if (fmt == Format::IK) {
      std::size_t i = 0, k = 0;
      data >> i >> k;
      if (data.fail()) {
        PrintError(m_className + "::LoadMesh", nLines, "indices");
        bad = true;
        break;
      }
      if (!found[6]) nx = std::max(nx, i);
      if (!found[8]) nz = std::max(nz, k);
    } else if (fmt == Format::IJK) {
      std::size_t i = 0, j = 0, k = 0;
      data >> i >> j >> k;
      if (data.fail()) {
        PrintError(m_className + "::LoadMesh", nLines, "indices");
        bad = true;
        break;
      }
      if (!found[6]) nx = std::max(nx, i);
      if (!found[7]) ny = std::max(ny, j);
      if (!found[8]) nz = std::max(nz, k);
    } else if (fmt == Format::YXZ) {
      double x, y, z;
      data >> y >> x >> z;
      if (data.fail()) {
        PrintError(m_className + "::LoadMesh", nLines, "coordinates");
        bad = true;
        break;
      }
      x *= scaleX;
      y *= scaleX;
      z *= scaleX;
      if (!found[0]) xmin = std::min(x, xmin);
      if (!found[1]) ymin = std::min(y, ymin);
      if (!found[2]) zmin = std::min(z, zmin);
      if (!found[3]) xmax = std::max(x, xmax);
      if (!found[4]) ymax = std::max(y, ymax);
      if (!found[5]) zmax = std::max(z, zmax);
      xLines.insert(x);
      yLines.insert(y);
      zLines.insert(z);
    }
    ++nValues;
  }
  infile.close();
  if (bad) return false;

  if (fmt == Format::XY || fmt == Format::XYZ || fmt == Format::XZ ||
      fmt == Format::YXZ) {
    if (!found[6]) nx = xLines.size();
    if (!found[7]) ny = yLines.size();
    if (!found[8]) nz = zLines.size();
  }

  if (cylindrical && xmin < 0.)
    throw Exception("Radial coordinate must be >= 0");
  std::cout << m_className << "::LoadMesh:\n";
  if (cylindrical) {
    std::printf("%12.6f < r [cm] < %12.6f, %5lu points\n", xmin, xmax, nx);
    std::printf("%12.6f < theta  < %12.6f, %5lu points\n", ymin, ymax, ny);
  } else {
    std::printf("%12.6f < x [cm] < %12.6f, %5lu points\n", xmin, xmax, nx);
    std::printf("%12.6f < y [cm] < %12.6f, %5lu points\n", ymin, ymax, ny);
  }
  std::printf("%12.6f < z [cm] < %12.6f, %5lu points\n", zmin, zmax, nz);
  std::size_t nExpected = nx;
  if (fmt == Format::XZ || fmt == Format::IK) {
    nExpected *= nz;
  } else {
    nExpected *= ny;
  }
  if (fmt == Format::XYZ || fmt == Format::IJK || fmt == Format::YXZ) {
    nExpected *= nz;
  }
  if (nExpected != nValues) {
    std::cerr << m_className << "::LoadMesh:\n"
              << "   Warning: Expected " << nExpected << " lines, read "
              << nValues << ".\n";
  }
  if (cylindrical) {
    m_coordinates = Coordinates::Cylindrical;
  } else {
    m_coordinates = Coordinates::Cartesian;
  }
  return SetMesh(nx, ny, nz, xmin, xmax, ymin, ymax, zmin, zmax);
}

bool ComponentGrid::LoadData(
    const std::string& filename, std::string format, const bool withPotential,
    const bool withFlag, const double scaleX, const double scaleF,
    const double scaleP, std::vector<std::vector<std::vector<Node>>>& fields) {
  if (!m_hasMesh) {
    if (!LoadMesh(filename, format, scaleX)) throw Exception("Mesh not set");
  }

  const auto fmt = GetFormat(format);
  if (fmt == Format::Unknown)
    throw Exception("Unknown format (" + format + ")");

  // Set up the grid.
  Initialise(fields);

  std::size_t nValues = 0;
  // Keep track of which elements have been read.
  std::vector<std::vector<std::vector<bool>>> isSet(
      m_nX[0], std::vector<std::vector<bool>>(
                   m_nX[1], std::vector<bool>(m_nX[2], false)));

  std::ifstream infile(filename);
  if (!infile) {
    std::cerr << m_className << "::LoadData:\n"
              << "    Could not open file " << filename << ".\n";
    return false;
  }

  bool isRoot = (filename.find(".root") != std::string::npos);

  if (!isRoot) {
    std::string line;
    std::size_t nLines = 0;
    bool bad = false;
    // Read the file line by line.
    while (std::getline(infile, line)) {
      ++nLines;
      // Strip white space from beginning of line.
      ltrim(line);
      // Skip empty lines.
      if (line.empty()) continue;
      // Skip comments.
      if (IsComment(line)) continue;
      std::size_t i = 0;
      std::size_t j = 0;
      std::size_t k = 0;
      double fx = 0.;
      double fy = 0.;
      double fz = 0.;
      double p = 0.;
      std::istringstream data(line);
      if (fmt == Format::XY) {
        double x, y;
        data >> x >> y;
        if (data.fail()) {
          PrintError(m_className + "::LoadData", nLines, "coordinates");
          bad = true;
          break;
        }
        x *= scaleX;
        y *= scaleX;
        if (m_nX[0] > 1) {
          const double u = std::round((x - m_xMin[0]) * m_sX[0]);
          i = u < 0. ? 0 : static_cast<std::size_t>(u);
          if (i >= m_nX[0]) i = m_nX[0] - 1;
        }
        if (m_nX[1] > 1) {
          const double v = std::round((y - m_xMin[1]) * m_sX[1]);
          j = v < 0. ? 0 : static_cast<std::size_t>(v);
          if (j >= m_nX[1]) j = m_nX[1] - 1;
        }
      } else if (fmt == Format::XZ) {
        double x, z;
        data >> x >> z;
        if (data.fail()) {
          PrintError(m_className + "::LoadData", nLines, "coordinates");
          bad = true;
          break;
        }
        x *= scaleX;
        z *= scaleX;
        if (m_nX[0] > 1) {
          const double u = std::round((x - m_xMin[0]) * m_sX[0]);
          i = u < 0. ? 0 : static_cast<std::size_t>(u);
          if (i >= m_nX[0]) i = m_nX[0] - 1;
        }
        if (m_nX[2] > 1) {
          const double v = std::round((z - m_xMin[2]) * m_sX[2]);
          k = v < 0. ? 0 : static_cast<std::size_t>(v);
          if (j >= m_nX[1]) j = m_nX[1] - 1;
        }
      } else if (fmt == Format::XYZ) {
        double x, y, z;
        data >> x >> y >> z;
        if (data.fail()) {
          PrintError(m_className + "::LoadData", nLines, "coordinates");
          bad = true;
          break;
        }
        x *= scaleX;
        y *= scaleX;
        z *= scaleX;

        if (m_nX[0] > 1) {
          const double u = std::round((x - m_xMin[0]) * m_sX[0]);
          i = u < 0. ? 0 : static_cast<std::size_t>(u);
          if (i >= m_nX[0]) i = m_nX[0] - 1;
        }
        if (m_nX[1] > 1) {
          const double v = std::round((y - m_xMin[1]) * m_sX[1]);
          j = v < 0. ? 0 : static_cast<std::size_t>(v);
          if (j >= m_nX[1]) j = m_nX[1] - 1;
        }
        if (m_nX[2] > 1) {
          const double w = std::round((z - m_xMin[2]) * m_sX[2]);
          k = w < 0. ? 0 : static_cast<std::size_t>(w);
          if (k >= m_nX[2]) k = m_nX[2] - 1;
        }
      } else if (fmt == Format::IJ) {
        data >> i >> j;
        if (data.fail()) {
          PrintError(m_className + "::LoadData", nLines, "indices");
          bad = true;
          break;
        }
      } else if (fmt == Format::IJK) {
        data >> i >> j >> k;
        if (data.fail()) {
          PrintError(m_className + "::LoadData", nLines, "indices");
          bad = true;
          break;
        }
      } else if (fmt == Format::YXZ) {
        double x, y, z;
        data >> y >> x >> z;
        if (data.fail()) {
          PrintError(m_className + "::LoadData", nLines, "coordinates");
          bad = true;
          break;
        }
        x *= scaleX;
        y *= scaleX;
        z *= scaleX;
        if (m_nX[0] > 1) {
          const double u = std::round((x - m_xMin[0]) * m_sX[0]);
          i = u < 0. ? 0 : static_cast<std::size_t>(u);
          if (i >= m_nX[0]) i = m_nX[0] - 1;
        }
        if (m_nX[1] > 1) {
          const double v = std::round((y - m_xMin[1]) * m_sX[1]);
          j = v < 0. ? 0 : static_cast<std::size_t>(v);
          if (j >= m_nX[1]) j = m_nX[1] - 1;
        }
        if (m_nX[2] > 1) {
          const double w = std::round((z - m_xMin[2]) * m_sX[2]);
          k = w < 0. ? 0 : static_cast<std::size_t>(w);
          if (k >= m_nX[2]) k = m_nX[2] - 1;
        }
      }
      // Check the indices.
      if (i >= m_nX[0] || j >= m_nX[1] || k >= m_nX[2]) {
        std::cerr << m_className << "::LoadData:\n"
                  << "    Error reading line " << nLines << ".\n"
                  << "    Index (" << i << ", " << j << ", " << k
                  << ") out of range.\n";
        continue;
      }
      if (isSet[i][j][k]) {
        std::cerr << m_className << "::LoadData:\n"
                  << "    Error reading line " << nLines << ".\n"
                  << "    Node (" << i << ", " << j << ", " << k
                  << ") has already been set.\n";
        continue;
      }
      // Get the field values.
      if (fmt == Format::XY || fmt == Format::IJ) {
        // Two-dimensional map.
        fz = 0.;
        data >> fx >> fy;
      } else if (fmt == Format::XZ || fmt == Format::IK) {
        // Two-dimensional map.
        fy = 0.;
        data >> fx >> fz;
      } else if (fmt == Format::YXZ) {
        data >> fy >> fx >> fz;
      } else {
        data >> fx >> fy >> fz;
      }
      if (data.fail()) {
        PrintError(m_className + "::LoadData", nLines, "field components");
        bad = true;
        break;
      }
      fx *= scaleF;
      fy *= scaleF;
      fz *= scaleF;
      if (withPotential) {
        data >> p;
        if (data.fail()) {
          PrintError(m_className + "::LoadData", nLines, "potential");
          bad = true;
          break;
        }
        p *= scaleP;
        if (m_pMin > m_pMax) {
          // First value.
          m_pMin = p;
          m_pMax = p;
        } else {
          if (p < m_pMin) m_pMin = p;
          if (p > m_pMax) m_pMax = p;
        }
      }
      int flag = 0;
      if (withFlag) {
        data >> flag;
        if (data.fail()) {
          PrintError(m_className + "::LoadData", nLines, "region");
          bad = true;
          break;
        }
      }
      const bool isActive = flag == 0 ? false : true;
      if (fmt == Format::XY || fmt == Format::IJ) {
        // Two-dimensional map.
        for (std::size_t kk = 0; kk < m_nX[2]; ++kk) {
          fields[i][j][kk].fx = fx;
          fields[i][j][kk].fy = fy;
          fields[i][j][kk].fz = fz;
          fields[i][j][kk].v = p;
          if (withFlag) m_active[i][j][kk] = isActive;
          isSet[i][j][kk] = true;
        }
      } else if (fmt == Format::XZ || fmt == Format::IK) {
        // Two-dimensional map.
        for (std::size_t jj = 0; jj < m_nX[1]; ++jj) {
          fields[i][jj][k].fx = fx;
          fields[i][jj][k].fy = fy;
          fields[i][jj][k].fz = fz;
          fields[i][jj][k].v = p;
          if (withFlag) m_active[i][jj][k] = isActive;
          isSet[i][jj][k] = true;
        }
      } else {
        fields[i][j][k].fx = fx;
        fields[i][j][k].fy = fy;
        fields[i][j][k].fz = fz;
        fields[i][j][k].v = p;
        isSet[i][j][k] = true;
      }
      ++nValues;
    }
    infile.close();
    if (bad) return false;
  } else {
    TFile file(filename.c_str(), "READ");
    if (file.IsZombie()) {
      std::cerr << m_className
                << "::LoadElectricField: Could not open ROOT file " << filename
                << "\n";
      return false;
    }

    TTree* tree = (TTree*)file.Get("field");
    if (!tree) {
      std::cerr << m_className
                << "::LoadElectricField: Tree 'field' not found.\n";
      return false;
    }

    double x, y, z, ex, ey, ez, er, et, p;
    int iS, jS, kS;

    if (fmt == Format::XY) {
      tree->SetBranchAddress("x", &x);
      tree->SetBranchAddress("y", &y);
    } else if (fmt == Format::XZ) {
      tree->SetBranchAddress("x", &x);
      tree->SetBranchAddress("z", &z);
    } else if (fmt == Format::XYZ || fmt == Format::YXZ) {
      tree->SetBranchAddress("x", &x);
      tree->SetBranchAddress("y", &y);
      tree->SetBranchAddress("z", &z);
    } else if (fmt == Format::IJ) {
      tree->SetBranchAddress("i", &iS);
      tree->SetBranchAddress("j", &jS);
    } else if (fmt == Format::IK) {
      tree->SetBranchAddress("i", &iS);
      tree->SetBranchAddress("k", &kS);
    } else if (fmt == Format::IJK) {
      tree->SetBranchAddress("i", &iS);
      tree->SetBranchAddress("j", &jS);
      tree->SetBranchAddress("k", &kS);
    }

    if (m_coordinates == Coordinates::Cylindrical) {
      tree->SetBranchAddress("er", &er);
      tree->SetBranchAddress("et", &et);
      tree->SetBranchAddress("ez", &ez);
    } else {
      tree->SetBranchAddress("ex", &ex);
      tree->SetBranchAddress("ey", &ey);
    }
    tree->SetBranchAddress("ez", &ez);
    tree->SetBranchAddress("v", &p);

    std::size_t i = 0;
    std::size_t j = 0;
    std::size_t k = 0;

    const Long64_t nEntries = tree->GetEntries();
    for (Long64_t iEntries = 0; iEntries < nEntries; ++iEntries) {
      tree->GetEntry(iEntries);
      if (fmt == Format::XY) {
        x *= scaleX;
        y *= scaleX;
        if (m_nX[0] > 1) {
          const double u = std::round((x - m_xMin[0]) * m_sX[0]);
          i = u < 0. ? 0 : static_cast<std::size_t>(u);
          if (i >= m_nX[0]) i = m_nX[0] - 1;
        }
        if (m_nX[1] > 1) {
          const double v = std::round((y - m_xMin[1]) * m_sX[1]);
          j = v < 0. ? 0 : static_cast<std::size_t>(v);
          if (j >= m_nX[1]) j = m_nX[1] - 1;
        }
      } else if (fmt == Format::XZ) {
        x *= scaleX;
        z *= scaleX;
        if (m_nX[0] > 1) {
          const double u = std::round((x - m_xMin[0]) * m_sX[0]);
          i = u < 0. ? 0 : static_cast<std::size_t>(u);
          if (i >= m_nX[0]) i = m_nX[0] - 1;
        }
        if (m_nX[2] > 1) {
          const double v = std::round((z - m_xMin[2]) * m_sX[2]);
          k = v < 0. ? 0 : static_cast<std::size_t>(v);
          if (j >= m_nX[1]) j = m_nX[1] - 1;
        }
      } else if (fmt == Format::XYZ || fmt == Format::YXZ) {
        x *= scaleX;
        y *= scaleX;
        z *= scaleX;
        if (m_nX[0] > 1) {
          const double u = std::round((x - m_xMin[0]) * m_sX[0]);
          i = u < 0. ? 0 : static_cast<std::size_t>(u);
          if (i >= m_nX[0]) i = m_nX[0] - 1;
        }
        if (m_nX[1] > 1) {
          const double v = std::round((y - m_xMin[1]) * m_sX[1]);
          j = v < 0. ? 0 : static_cast<std::size_t>(v);
          if (j >= m_nX[1]) j = m_nX[1] - 1;
        }
        if (m_nX[2] > 1) {
          const double w = std::round((z - m_xMin[2]) * m_sX[2]);
          k = w < 0. ? 0 : static_cast<std::size_t>(w);
          if (k >= m_nX[2]) k = m_nX[2] - 1;
        }
      }
      // Check the indices.
      if (i >= m_nX[0] || j >= m_nX[1] || k >= m_nX[2]) {
        std::cerr << m_className << "::LoadData:\n"
                  << "    Error reading entry " << iEntries << ".\n"
                  << "    Index (" << i << ", " << j << ", " << k
                  << ") out of range.\n";
        continue;
      }
      if (isSet[i][j][k]) {
        std::cerr << m_className << "::LoadData:\n"
                  << "    Error reading entry " << iEntries << ".\n"
                  << "    Node (" << i << ", " << j << ", " << k
                  << ") has already been set.\n";
        continue;
      }
      ex *= scaleF;
      ey *= scaleF;
      ez *= scaleF;

      if (withPotential) {
        p *= scaleP;
        if (m_pMin > m_pMax) {
          // First value.
          m_pMin = p;
          m_pMax = p;
        } else {
          if (p < m_pMin) m_pMin = p;
          if (p > m_pMax) m_pMax = p;
        }
      }
      // TO-DO: flag option
      if (fmt == Format::XY || fmt == Format::IJ) {
        // Two-dimensional map.
        for (std::size_t kk = 0; kk < m_nX[2]; ++kk) {
          fields[i][j][kk].fx = ex;
          fields[i][j][kk].fy = ey;
          fields[i][j][kk].fz = ez;
          fields[i][j][kk].v = p;
          isSet[i][j][kk] = true;
        }
      } else if (fmt == Format::XZ || fmt == Format::IK) {
        // Two-dimensional map.
        for (std::size_t jj = 0; jj < m_nX[1]; ++jj) {
          fields[i][jj][k].fx = ex;
          fields[i][jj][k].fy = ey;
          fields[i][jj][k].fz = ez;
          fields[i][jj][k].v = p;
          isSet[i][jj][k] = true;
        }
      } else {
        fields[i][j][k].fx = ex;
        fields[i][j][k].fy = ey;
        fields[i][j][k].fz = ex;
        fields[i][j][k].v = p;
        isSet[i][j][k] = true;
      }
      ++nValues;
    }
    file.Close();
  }
  std::cout << m_className << "::LoadData:\n"
            << "    Read " << nValues << " values from " << filename << ".\n";
  std::size_t nExpected = m_nX[0];
  if (fmt == Format::XY || fmt == Format::IJ) {
    nExpected *= m_nX[1];
  } else if (fmt == Format::XZ || fmt == Format::IK) {
    nExpected *= m_nX[2];
  } else {
    nExpected *= m_nX[1] * m_nX[2];
  }
  if (nExpected != nValues) {
    std::cerr << m_className << "::LoadData:\n"
              << "   Expected " << nExpected << " values.\n";
  }
  return true;
}

bool ComponentGrid::GetBoundingBox(double& xmin, double& ymin, double& zmin,
                                   double& xmax, double& ymax, double& zmax) {
  if (m_efields.empty() && m_wfields.empty() && m_bfields.empty()) {
    return false;
  }
  if (m_coordinates == Coordinates::Cylindrical) {
    const double rmax = m_xMax[0];
    xmin = -rmax;
    ymin = -rmax;
    xmax = +rmax;
    ymax = +rmax;
    zmin = (m_symmetries.Has(Symmetry::Type::PeriodicZ) ||
            m_symmetries.Has(Symmetry::Type::MirrorZ))
               ? -INFINITY
               : m_xMin[2];
    zmax = (m_symmetries.Has(Symmetry::Type::PeriodicZ) ||
            m_symmetries.Has(Symmetry::Type::MirrorZ))
               ? +INFINITY
               : m_xMax[2];
    return true;
  }
  if (m_coordinates == Coordinates::CylindricalY) {
    const double rmax = m_xMax[0];
    xmin = m_x0 - rmax;
    xmax = m_x0 + rmax;
    ymin = m_xMin[1];
    ymax = m_xMax[1];
    zmin = m_z0 - rmax;
    zmax = m_z0 + rmax;
    return true;
  }
  if (m_symmetries.Has(Symmetry::Type::PeriodicX) ||
      m_symmetries.Has(Symmetry::Type::MirrorX)) {
    xmin = -INFINITY;
    xmax = +INFINITY;
  } else {
    xmin = m_xMin[0];
    xmax = m_xMax[0];
  }

  if (m_symmetries.Has(Symmetry::Type::PeriodicY) ||
      m_symmetries.Has(Symmetry::Type::MirrorY)) {
    ymin = -INFINITY;
    ymax = +INFINITY;
  } else {
    ymin = m_xMin[1];
    ymax = m_xMax[1];
  }

  if (m_symmetries.Has(Symmetry::Type::PeriodicZ) ||
      m_symmetries.Has(Symmetry::Type::MirrorZ)) {
    zmin = -INFINITY;
    zmax = +INFINITY;
  } else {
    zmin = m_xMin[2];
    zmax = m_xMax[2];
  }
  return true;
}

bool ComponentGrid::GetElementaryCell(double& xmin, double& ymin, double& zmin,
                                      double& xmax, double& ymax,
                                      double& zmax) {
  if (m_efields.empty() && m_wfields.empty() && m_bfields.empty()) {
    return false;
  }
  if (m_coordinates == Coordinates::Cylindrical) {
    const double rmax = m_xMax[0];
    xmin = -rmax;
    ymin = -rmax;
    xmax = +rmax;
    ymax = +rmax;
  } else if (m_coordinates == Coordinates::CylindricalY) {
    const double rmax = m_xMax[0];
    xmin = m_x0 - rmax;
    xmax = m_x0 + rmax;
    ymin = m_xMin[1];
    ymax = m_xMax[1];
  } else {
    xmin = m_xMin[0];
    xmax = m_xMax[0];
    ymin = m_xMin[1];
    ymax = m_xMax[1];
  }
  zmin = m_xMin[2];
  zmax = m_xMax[2];
  return true;
}

bool ComponentGrid::GetVoltageRange(double& vmin, double& vmax) {
  if (m_efields.empty()) return false;
  vmin = m_pMin;
  vmax = m_pMax;
  return true;
}

bool ComponentGrid::GetElectricFieldRange(double& exmin, double& exmax,
                                          double& eymin, double& eymax,
                                          double& ezmin, double& ezmax) {
  if (m_efields.empty()) throw Exception("Map not available");

  exmin = exmax = m_efields[0][0][0].fx;
  eymin = eymax = m_efields[0][0][0].fy;
  ezmin = ezmax = m_efields[0][0][0].fz;
  for (std::size_t i = 0; i < m_nX[0]; ++i) {
    for (std::size_t j = 0; j < m_nX[1]; ++j) {
      for (std::size_t k = 0; k < m_nX[2]; ++k) {
        const Node& node = m_efields[i][j][k];
        if (node.fx < exmin) exmin = node.fx;
        if (node.fx > exmax) exmax = node.fx;
        if (node.fy < eymin) eymin = node.fy;
        if (node.fy > eymax) eymax = node.fy;
        if (node.fz < ezmin) ezmin = node.fz;
        if (node.fz > ezmax) ezmax = node.fz;
      }
    }
  }
  return true;
}

bool ComponentGrid::Locate(const double xi, const double yi, const double zi,
                           Stencil& s) {
  if (!m_hasMesh) {
    std::cerr << m_className << "::Locate: Mesh is not set.\n";
    return false;
  }

  // Reduce the point to the basic cell (in case of periodicity) and
  // check if it is inside the mesh.
  std::array<double, 3> xx = {xi, yi, zi};
  if (m_coordinates == Coordinates::Cylindrical) {
    if (fabs(xi) > Small || fabs(yi) > Small) {
      s.theta = atan2(yi, xi);
      xx[0] = sqrt(xi * xi + yi * yi);
      xx[1] = s.theta;
    }
  } else if (m_coordinates == Coordinates::CylindricalY) {
    const double dx = xi - m_x0;
    const double dz = zi - m_z0;
    if (fabs(dx) > Small || fabs(dz) > Small) {
      s.thetaXZ = std::atan2(dz, dx);
    }
    xx[0] = std::sqrt(dx * dx + dz * dz);
    xx[1] = yi;
    xx[2] = 0.;
  }
  for (size_t i = 0; i < 3; ++i) {
    Symmetry sym = m_symmetries.GetSymmetries(i);
    xx[i] = Reduce(xx[i], m_xMin[i], m_xMax[i], sym, s.mirrored[i]);
    if (xx[i] < m_xMin[i] || xx[i] > m_xMax[i]) return false;
  }
  // Get the indices.
  const double sx = (xx[0] - m_xMin[0]) * m_sX[0];
  const double sy = (xx[1] - m_xMin[1]) * m_sX[1];
  const double sz = (xx[2] - m_xMin[2]) * m_sX[2];
  s.i0 = static_cast<std::size_t>(std::floor(sx));
  s.j0 = static_cast<std::size_t>(std::floor(sy));
  s.k0 = static_cast<std::size_t>(std::floor(sz));
  s.ux = sx - s.i0;
  s.uy = sy - s.j0;
  s.uz = sz - s.k0;
  s.i1 = std::min(s.i0 + 1, m_nX[0] - 1);
  s.j1 = std::min(s.j0 + 1, m_nX[1] - 1);
  s.k1 = std::min(s.k0 + 1, m_nX[2] - 1);
  if (!m_active.empty()) {
    s.active =
        m_active[s.i0][s.j0][s.k0] && m_active[s.i0][s.j0][s.k1] &&
        m_active[s.i0][s.j1][s.k0] && m_active[s.i0][s.j1][s.k1] &&
        m_active[s.i1][s.j0][s.k0] && m_active[s.i1][s.j0][s.k1] &&
        m_active[s.i1][s.j1][s.k0] && m_active[s.i1][s.j1][s.k1];
  }
  return true;
}

double ComponentGrid::Interpolate(
    const std::vector<std::vector<std::vector<Node>>>& field,
    const Stencil& s) {
  const double vx = 1. - s.ux;
  const double vy = 1. - s.uy;
  const double vz = 1. - s.uz;
  const double v00 =
      field[s.i0][s.j0][s.k0].v * vx + field[s.i1][s.j0][s.k0].v * s.ux;
  const double v10 =
      field[s.i0][s.j1][s.k0].v * vx + field[s.i1][s.j1][s.k0].v * s.ux;
  const double v01 =
      field[s.i0][s.j0][s.k1].v * vx + field[s.i1][s.j0][s.k1].v * s.ux;
  const double v11 =
      field[s.i0][s.j1][s.k1].v * vx + field[s.i1][s.j1][s.k1].v * s.ux;
  return (v00 * vy + v10 * s.uy) * vz + (v01 * vy + v11 * s.uy) * s.uz;
}

bool ComponentGrid::GetField(
    const double xi, const double yi, const double zi,
    const std::vector<std::vector<std::vector<Node>>>& field, double& fx,
    double& fy, double& fz, double& p, bool& active) {
  Stencil s;
  if (!Locate(xi, yi, zi, s)) return false;
  active = s.active;
  const std::size_t i0 = s.i0, i1 = s.i1;
  const std::size_t j0 = s.j0, j1 = s.j1;
  const std::size_t k0 = s.k0, k1 = s.k1;
  const double ux = s.ux, uy = s.uy, uz = s.uz;
  const double vx = 1. - ux, vy = 1. - uy, vz = 1. - uz;
  const auto& mirrored = s.mirrored;
  const double theta = s.theta;
  const double theta_xz = s.thetaXZ;
  const Node& n000 = field[i0][j0][k0];
  const Node& n100 = field[i1][j0][k0];
  const Node& n010 = field[i0][j1][k0];
  const Node& n110 = field[i1][j1][k0];
  const Node& n001 = field[i0][j0][k1];
  const Node& n101 = field[i1][j0][k1];
  const Node& n011 = field[i0][j1][k1];
  const Node& n111 = field[i1][j1][k1];

  if (m_debug) {
    std::cout << m_className << "::GetField: Determining field at (" << xi
              << ", " << yi << ", " << zi << ").\n"
              << "    X: " << i0 << " (" << ux << ") - " << i1 << " (" << vx
              << ").\n"
              << "    Y: " << j0 << " (" << uy << ") - " << j1 << " (" << vy
              << ").\n"
              << "    Z: " << k0 << " (" << uz << ") - " << k1 << " (" << vz
              << ").\n";
  }
  fx = ((n000.fx * vx + n100.fx * ux) * vy +
        (n010.fx * vx + n110.fx * ux) * uy) *
           vz +
       ((n001.fx * vx + n101.fx * ux) * vy +
        (n011.fx * vx + n111.fx * ux) * uy) *
           uz;
  fy = ((n000.fy * vx + n100.fy * ux) * vy +
        (n010.fy * vx + n110.fy * ux) * uy) *
           vz +
       ((n001.fy * vx + n101.fy * ux) * vy +
        (n011.fy * vx + n111.fy * ux) * uy) *
           uz;
  fz = ((n000.fz * vx + n100.fz * ux) * vy +
        (n010.fz * vx + n110.fz * ux) * uy) *
           vz +
       ((n001.fz * vx + n101.fz * ux) * vy +
        (n011.fz * vx + n111.fz * ux) * uy) *
           uz;
  p = ((n000.v * vx + n100.v * ux) * vy + (n010.v * vx + n110.v * ux) * uy) *
          vz +
      ((n001.v * vx + n101.v * ux) * vy + (n011.v * vx + n111.v * ux) * uy) *
          uz;
  if (mirrored[0]) fx = -fx;
  if (mirrored[1]) fy = -fy;
  if (mirrored[2]) fz = -fz;
  if (m_coordinates == Coordinates::Cylindrical) {
    const double ct = cos(theta);
    const double st = sin(theta);
    const double fr = fx;
    const double ft = fy;
    fx = ct * fr - st * ft;
    fy = st * fr + ct * ft;
  } else if (m_coordinates == Coordinates::CylindricalY) {
    const double Er = fx;
    const double ct = std::cos(theta_xz);
    const double st = std::sin(theta_xz);
    fx = ct * Er;
    fz = st * Er;
    // fy = Ey is unchanged
  }
  return true;
}

bool ComponentGrid::GetElectricField(const std::size_t i, const std::size_t j,
                                     const std::size_t k, double& v, double& ex,
                                     double& ey, double& ez) const {
  v = ex = ey = ez = 0.;
  if (m_efields.empty()) {
    if (!m_hasMesh) throw Exception("Mesh not set");
    throw Exception("Map not available");
    return false;
  }
  if (i >= m_nX[0] || j >= m_nX[1] || k >= m_nX[2]) {
    std::cerr << m_className << "::GetElectricField: Index out of range.\n";
    return false;
  }
  const Node& node = m_efields[i][j][k];
  v = node.v;
  ex = node.fx;
  ey = node.fy;
  ez = node.fz;
  return true;
}

void ComponentGrid::ComputeField(
    const size_t maxIt, const double omega, const double tol,
    const std::array<std::array<double, 3>, 2> BCx,
    const std::array<std::array<double, 3>, 2> BCy,
    const std::array<std::array<double, 3>, 2> BCz) {
  // Use Gauss-Seidel algorithm with SOR to solve Poisson equation.
  // Dirichlet and Neuman BC can be applied

  // Initialise the charge density map if not already done (no SCS)
  if (m_chargeDensity.empty()) {
    m_chargeDensity.resize(m_nX[0],
                           std::vector<std::vector<double>>(
                               m_nX[1], std::vector<double>(m_nX[2], 0.)));
  }
  // Initialise the electric field if not already done
  Initialise(m_efields);

  // Define righ hand side b := - rho/eps
  const double eps = m_medium->GetDielectricConstant();
  std::vector<std::vector<std::vector<double>>> b(
      m_nX[0], std::vector<std::vector<double>>(
                   m_nX[1], std::vector<double>(m_nX[2], 0.0)));
  for (size_t i = 0; i < m_nX[0]; ++i) {
    for (size_t j = 0; j < m_nX[1]; ++j) {
      for (size_t k = 0; k < m_nX[2]; ++k) {
        b[i][j][k] = -m_chargeDensity[i][j][k] / (eps * VacuumPermittivity);
      }
    }
  }

  // Define laplacian coefficients of central difference approximation
  const double A = m_sX[0] * m_sX[0];
  const double B = m_sX[1] * m_sX[1];
  const double C = m_sX[2] * m_sX[2];
  const double K = -2 * (A + B + C);

  // Get infinity norm of b (without bounderies) and prevent future 0 divison
  double bInfNorm = 0.0;
  for (size_t i = 1; i < m_nX[0] - 1; ++i)
    for (size_t j = 1; j < m_nX[1] - 1; ++j)
      for (size_t k = 1; k < m_nX[2] - 1; ++k)
        bInfNorm = std::max(bInfNorm, std::abs(b[i][j][k]));
  if (bInfNorm == 0.0) bInfNorm = 1.0;

  // Define the infinity norm of the residu |r|_inf := |Ax - b|_inf
  auto rInfNorm = [&](const auto& arr) {
    double rmax = 0.0;
    for (size_t i = 1; i < m_nX[0] - 1; ++i) {
      for (size_t j = 1; j < m_nX[1] - 1; ++j) {
        for (size_t k = 1; k < m_nX[2] - 1; ++k) {
          double r = A * (arr[i - 1][j][k].v + arr[i + 1][j][k].v) +
                     B * (arr[i][j - 1][k].v + arr[i][j + 1][k].v) +
                     C * (arr[i][j][k - 1].v + arr[i][j][k + 1].v) +
                     K * arr[i][j][k].v - b[i][j][k];
          rmax = std::max(rmax, std::abs(r));
        }
      }
    }
    return rmax;
  };

  auto ApplyBoundaryConditions = [&]() {
    // Faces yz at x_min and x_max
    for (size_t j = 0; j < m_nX[1]; ++j) {
      for (size_t k = 0; k < m_nX[2]; ++k) {
        // Xmin
        m_efields[0][j][k].v =
            (BCx[0][2] / m_sX[0] + BCx[0][1] * m_efields[1][j][k].v) /
            (BCx[0][0] / m_sX[0] + BCx[0][1]);
        // Xmax
        m_efields[m_nX[0] - 1][j][k].v =
            (BCx[1][2] / m_sX[0] + BCx[1][1] * m_efields[m_nX[0] - 2][j][k].v) /
            (BCx[1][0] / m_sX[0] + BCx[1][1]);
      }
    }

    // Faces xz at y_min and y_max
    for (size_t i = 0; i < m_nX[0]; ++i) {
      for (size_t k = 0; k < m_nX[2]; ++k) {
        // Ymin
        m_efields[i][0][k].v =
            (BCy[0][2] / m_sX[1] + BCy[0][1] * m_efields[i][1][k].v) /
            (BCy[0][0] / m_sX[1] + BCy[0][1]);
        // Ymax
        m_efields[i][m_nX[1] - 1][k].v =
            (BCy[1][2] / m_sX[1] + BCy[1][1] * m_efields[i][m_nX[1] - 2][k].v) /
            (BCy[1][0] / m_sX[1] + BCy[1][1]);
      }
    }

    // Faces xy at z_min and z_max
    for (size_t i = 0; i < m_nX[0]; ++i) {
      for (size_t j = 0; j < m_nX[1]; ++j) {
        // Zmin
        m_efields[i][j][0].v =
            (BCz[0][2] / m_sX[2] + BCz[0][1] * m_efields[i][j][1].v) /
            (BCz[0][0] / m_sX[2] + BCz[0][1]);
        // Zmax
        m_efields[i][j][m_nX[2] - 1].v =
            (BCz[1][2] / m_sX[2] + BCz[1][1] * m_efields[i][j][m_nX[2] - 2].v) /
            (BCz[1][0] / m_sX[2] + BCz[1][1]);
      }
    }
  };

  ApplyBoundaryConditions();

  // Start the convergence
  for (size_t it = 0; it < maxIt; ++it) {
    for (size_t i = 1; i < m_nX[0] - 1; ++i) {
      for (size_t j = 1; j < m_nX[1] - 1; ++j) {
        for (size_t k = 1; k < m_nX[2] - 1; ++k) {
          const double tau =
              A * (m_efields[i - 1][j][k].v + m_efields[i + 1][j][k].v) +
              B * (m_efields[i][j - 1][k].v + m_efields[i][j + 1][k].v) +
              C * (m_efields[i][j][k - 1].v + m_efields[i][j][k + 1].v);

          const double vijk = (b[i][j][k] - tau) / K;
          m_efields[i][j][k].v =
              (vijk - m_efields[i][j][k].v) * omega + m_efields[i][j][k].v;
        }
      }
    }

    ApplyBoundaryConditions();

    // Test for end of convergence
    if ((rInfNorm(m_efields) / bInfNorm) < tol) {
      // Compute E = - grad(V)
      for (size_t i = 0; i < m_nX[0]; ++i) {
        for (size_t j = 0; j < m_nX[1]; ++j) {
          for (size_t k = 0; k < m_nX[2]; ++k) {
            // d/dx phi
            if (i == 0) {
              // Left boundary
              m_efields[i][j][k].fx =
                  -(-3 * m_efields[i][j][k].v + 4 * m_efields[i + 1][j][k].v -
                    m_efields[i + 2][j][k].v) *
                  m_sX[0] / 2.0;
            } else if (i == m_nX[0] - 1) {
              // Right boundary
              m_efields[i][j][k].fx =
                  -(3 * m_efields[i][j][k].v - 4 * m_efields[i - 1][j][k].v +
                    m_efields[i - 2][j][k].v) *
                  m_sX[0] / 2.0;
            } else {
              m_efields[i][j][k].fx =
                  -(m_efields[i + 1][j][k].v - m_efields[i - 1][j][k].v) *
                  m_sX[0] / 2.0;
            }
            // d/dy phi
            if (j == 0) {
              // Left boundary
              m_efields[i][j][k].fy =
                  -(-3 * m_efields[i][j][k].v + 4 * m_efields[i][j + 1][k].v -
                    m_efields[i][j + 2][k].v) *
                  m_sX[1] / 2.0;
            } else if (j == m_nX[1] - 1) {
              // Right boundary
              m_efields[i][j][k].fy =
                  -(3 * m_efields[i][j][k].v - 4 * m_efields[i][j - 1][k].v +
                    m_efields[i][j - 2][k].v) *
                  m_sX[1] / 2.0;
            } else {
              m_efields[i][j][k].fy =
                  -(m_efields[i][j + 1][k].v - m_efields[i][j - 1][k].v) *
                  m_sX[1] / 2.0;
            }
            // d/dz phi
            if (k == 0) {
              // Left boundary
              m_efields[i][j][k].fz =
                  -(-3 * m_efields[i][j][k].v + 4 * m_efields[i][j][k + 1].v -
                    m_efields[i][j][k + 2].v) *
                  m_sX[2] / 2.0;
            } else if (k == m_nX[2] - 1) {
              // Right boundary
              m_efields[i][j][k].fz =
                  -(3 * m_efields[i][j][k].v - 4 * m_efields[i][j][k - 1].v +
                    m_efields[i][j][k - 2].v) *
                  m_sX[2] / 2.0;
            } else {
              m_efields[i][j][k].fz =
                  -(m_efields[i][j][k + 1].v - m_efields[i][j][k - 1].v) *
                  m_sX[2] / 2.0;
            }
          }
        }
      }
      return;
    }
  }

  std::cerr << m_className << "::ComputeField:\n"
            << "    Convergence not reached after " << maxIt
            << " iterations.\n";
  // Compute E = - grad(V)
  for (size_t i = 1; i < m_nX[0] - 1; ++i) {
    for (size_t j = 1; j < m_nX[1] - 1; ++j) {
      for (size_t k = 1; k < m_nX[2] - 1; ++k) {
        m_efields[i][j][k].fx =
            -(m_efields[i + 1][j][k].v - m_efields[i - 1][j][k].v) * m_sX[0] /
            2.0;
        m_efields[i][j][k].fy =
            -(m_efields[i][j + 1][k].v - m_efields[i][j - 1][k].v) * m_sX[1] /
            2.0;
        m_efields[i][j][k].fz =
            -(m_efields[i][j][k + 1].v - m_efields[i][j][k - 1].v) * m_sX[2] /
            2.0;
      }
    }
  }
  // X boundaries
  for (size_t j = 0; j < m_nX[1]; ++j) {
    for (size_t k = 0; k < m_nX[2]; ++k) {
      // Left boundary (i = 0)
      m_efields[0][j][k].fx =
          -(m_efields[1][j][k].v - m_efields[0][j][k].v) * m_sX[0];
      // Right boundary (i = nX-1)
      m_efields[m_nX[0] - 1][j][k].fx =
          -(m_efields[m_nX[0] - 1][j][k].v - m_efields[m_nX[0] - 2][j][k].v) *
          m_sX[0];
    }
  }
  // Y boundaries
  for (size_t i = 0; i < m_nX[0]; ++i) {
    for (size_t k = 0; k < m_nX[2]; ++k) {
      m_efields[i][0][k].fy =
          -(m_efields[i][1][k].v - m_efields[i][0][k].v) * m_sX[1];
      m_efields[i][m_nX[1] - 1][k].fy =
          -(m_efields[i][m_nX[1] - 1][k].v - m_efields[i][m_nX[1] - 2][k].v) *
          m_sX[1];
    }
  }
  // Z boundaries
  for (size_t i = 0; i < m_nX[0]; ++i) {
    for (size_t j = 0; j < m_nX[1]; ++j) {
      m_efields[i][j][0].fz =
          -(m_efields[i][j][1].v - m_efields[i][j][0].v) * m_sX[2];
      m_efields[i][j][m_nX[2] - 1].fz =
          -(m_efields[i][j][m_nX[2] - 1].v - m_efields[i][j][m_nX[2] - 2].v) *
          m_sX[2];
    }
  }

  return;
}

void ComponentGrid::Print() {
  std::cout << m_className << "::Print:\n";
  if (!m_hasMesh) {
    std::cout << "    Mesh not set.\n";
    return;
  }
  std::printf("    %15.8f < x [cm] < %15.8f, %10lu nodes\n", m_xMin[0],
              m_xMax[0], m_nX[0]);
  std::printf("    %15.8f < y [cm] < %15.8f, %10lu nodes\n", m_xMin[1],
              m_xMax[1], m_nX[1]);
  std::printf("    %15.8f < z [cm] < %15.8f, %10lu nodes\n", m_xMin[2],
              m_xMax[2], m_nX[2]);
  if (m_efields.empty() && m_bfields.empty() && m_wfields.empty() &&
      m_wdfields.empty() && m_eAttachment.empty() && m_hAttachment.empty() &&
      m_eMobility.empty() && m_hMobility.empty() && m_eVelocity.empty() &&
      m_hVelocity.empty()) {
    std::cout << "    Available data: None.\n";
    return;
  }
  std::cout << "    Available data:\n";
  if (!m_efields.empty()) std::cout << "      Electric field.\n";
  if (!m_bfields.empty()) std::cout << "      Magnetic field.\n";
  if (!m_wfields.empty()) std::cout << "      Weighting field.\n";
  if (!m_wdfields.empty()) {
    std::cout << "      Delayed weighting field.\n";
  }
  if (!m_eVelocity.empty()) {
    std::cout << "      Electron drift velocity.\n";
  }
  if (!m_hVelocity.empty()) {
    std::cout << "      Hole drift velocity.\n";
  }
  if (!m_eAttachment.empty()) {
    std::cout << "      Electron attachment coefficient.\n";
  }
  if (!m_hAttachment.empty()) {
    std::cout << "      Hole attachment coefficient.\n";
  }
  if (!m_eMobility.empty()) {
    std::cout << "      Electron Mobility coefficient.\n";
  }
  if (!m_hMobility.empty()) {
    std::cout << "      Hole Mobility coefficient.\n";
  }
}

void ComponentGrid::Reset() {
  m_efields.clear();
  m_bfields.clear();
  m_wfields.clear();
  m_eAttachment.clear();
  m_hAttachment.clear();
  m_eMobility.clear();
  m_hMobility.clear();
  m_eVelocity.clear();
  m_hVelocity.clear();
  m_ionDensity.clear();
  m_negativeIonDensity.clear();
  m_electronDensity.clear();
  m_holeDensity.clear();
  m_chargeDensity.clear();

  m_wdfields.clear();
  m_wdtimes.clear();

  m_active.clear();

  m_nX.fill(1);
  m_xMin.fill(0.);
  m_xMax.fill(0.);
  m_sX[0] = m_sX[1] = m_sX[2] = 0.;
  m_pMin = m_pMax = 0.;
  m_medium = nullptr;

  m_hasMesh = false;
  m_hasPotential = false;

  m_wFieldOffset.fill(0.);
}

void ComponentGrid::ClearFields() {
  m_efields.clear();
  m_bfields.clear();
  m_wfields.clear();
  m_eAttachment.clear();
  m_hAttachment.clear();
  m_eMobility.clear();
  m_hMobility.clear();
  m_eVelocity.clear();
  m_hVelocity.clear();
  m_ionDensity.clear();
  m_negativeIonDensity.clear();
  m_electronDensity.clear();
  m_holeDensity.clear();
  m_chargeDensity.clear();

  m_wdfields.clear();
  m_wdtimes.clear();

  m_wFieldOffset.fill(0.);
}

void ComponentGrid::UpdatePeriodicity() {
  // Check for conflicts.
  for (size_t i = 0; i < 3; ++i) {
    const Symmetry sym = m_symmetries.GetSymmetries(i);
    if (sym.Has(Symmetry::Type::Periodic) && sym.Has(Symmetry::Type::Mirror)) {
      std::cerr << m_className << "::UpdatePeriodicity:\n"
                << "    Both simple and mirror periodicity requested. Reset.\n";
      m_symmetries.Deactivate(static_cast<Symmetry::Type>(
          static_cast<std::size_t>(Symmetry::Type::PeriodicX) << i));
      m_symmetries.Deactivate(static_cast<Symmetry::Type>(
          static_cast<std::size_t>(Symmetry::Type::MirrorX) << i));
    }
  }

  if (m_symmetries.Has(Symmetry::Type::Axial)) {
    std::cerr << m_className << "::UpdatePeriodicity:\n"
              << "    Axial symmetry is not supported. Reset.\n";
    m_symmetries.Deactivate(Symmetry::Type::Axial);
  }

  if (m_symmetries.Has(Symmetry::Type::Rotation)) {
    std::cerr << m_className << "::UpdatePeriodicity:\n"
              << "    Rotation symmetry is not supported. Reset.\n";
    m_symmetries.Deactivate(Symmetry::Type::Rotation);
  }
}

double ComponentGrid::Reduce(const double xin, const double xmin,
                             const double xmax, const Symmetry sym,
                             bool& mirrored) const {
  // In case of periodicity, reduce the coordinate to the basic cell.
  double x = xin;
  const double lx = xmax - xmin;
  if (sym.Has(Symmetry::Type::Periodic)) {
    x = xmin + fmod(x - xmin, lx);
    if (x < xmin) x += lx;
  } else if (sym.Has(Symmetry::Type::Mirror)) {
    double xNew = xmin + fmod(x - xmin, lx);
    if (xNew < xmin) xNew += lx;
    const int nx = int(floor(0.5 + (xNew - x) / lx));
    if (nx != 2 * (nx / 2)) {
      xNew = xmin + xmax - xNew;
      mirrored = true;
    }
    x = xNew;
  }
  return x;
}

void ComponentGrid::Initialise(
    std::vector<std::vector<std::vector<Node>>>& fields) {
  fields.resize(m_nX[0]);
  for (std::size_t i = 0; i < m_nX[0]; ++i) {
    fields[i].resize(m_nX[1]);
    for (std::size_t j = 0; j < m_nX[1]; ++j) {
      fields[i][j].resize(m_nX[2]);
      for (std::size_t k = 0; k < m_nX[2]; ++k) {
        fields[i][j][k].fx = 0.;
        fields[i][j][k].fy = 0.;
        fields[i][j][k].fz = 0.;
        fields[i][j][k].v = 0.;
      }
    }
  }
}

bool ComponentGrid::LoadElectronVelocity(const std::string& fname,
                                         const std::string& fmt,
                                         const double scaleX,
                                         const double scaleV) {
  // Read the file.
  if (!LoadData(fname, fmt, false, false, scaleX, scaleV, 1., m_eVelocity)) {
    return false;
  }
  return true;
}

bool ComponentGrid::LoadHoleVelocity(const std::string& fname,
                                     const std::string& fmt,
                                     const double scaleX, const double scaleV) {
  // Read the file.
  if (!LoadData(fname, fmt, false, false, scaleX, scaleV, 1., m_hVelocity)) {
    return false;
  }
  return true;
}

void ComponentGrid::AddParticle(
    const double xi, const double yi, const double zi, const double weight,
    std::vector<std::vector<std::vector<double>>>& grid) {
  if (!m_hasMesh) {
    std::cerr << m_className << "::AddParticle: Mesh not set.\n";
    return;
  }

  // Initialize the grid if needed.
  if (grid.empty()) {
    grid.resize(m_nX[0], std::vector<std::vector<double>>(
                             m_nX[1], std::vector<double>(m_nX[2], 0.)));
  }

  // Reduce the point to the basic cell (in case of periodicity) and
  // check if it is inside the mesh.
  std::array<double, 3> Xs;
  std::array<double, 3> xx = {xi, yi, zi};
  // Reduce the point to the basic cell (in case of periodicity) and
  // check if it is inside the mesh.
  for (std::size_t i = 0; i != 3; ++i) {
    bool Mirrored = false;
    Symmetry sym = m_symmetries.GetSymmetries(i);
    Xs[i] = Reduce(xx[i], m_xMin[i], m_xMax[i], sym, Mirrored);
    if (Xs[i] < m_xMin[i] || Xs[i] > m_xMax[i])
      throw Exception("Particle is outside the mesh");
  }

  // Get the indices of the surrounding cube.
  const double sx = (Xs[0] - m_xMin[0]) * m_sX[0];
  const double sy = (Xs[1] - m_xMin[1]) * m_sX[1];
  const double sz = (Xs[2] - m_xMin[2]) * m_sX[2];
  const std::size_t i0 = static_cast<std::size_t>(std::floor(sx));
  const std::size_t j0 = static_cast<std::size_t>(std::floor(sy));
  const std::size_t k0 = static_cast<std::size_t>(std::floor(sz));
  const std::size_t i1 = std::min(i0 + 1, m_nX[0] - 1);
  const std::size_t j1 = std::min(j0 + 1, m_nX[1] - 1);
  const std::size_t k1 = std::min(k0 + 1, m_nX[2] - 1);

  // (x - X_i) / dx
  const double ux = sx - i0;
  const double uy = sy - j0;
  const double uz = sz - k0;
  const double vx = 1. - ux;
  const double vy = 1. - uy;
  const double vz = 1. - uz;

  grid[i0][j0][k0] += weight * (vx * vy * vz);  // 000
  grid[i1][j0][k0] += weight * (ux * vy * vz);  // 100
  grid[i0][j1][k0] += weight * (vx * uy * vz);  // 010
  grid[i1][j1][k0] += weight * (ux * uy * vz);  // 110
  grid[i0][j0][k1] += weight * (vx * vy * uz);  // 001
  grid[i1][j0][k1] += weight * (ux * vy * uz);  // 101
  grid[i0][j1][k1] += weight * (vx * uy * uz);  // 011
  grid[i1][j1][k1] += weight * (ux * uy * uz);  // 111
}

void ComponentGrid::AddIon(const double x, const double y, const double z,
                           const double w) {
  AddParticle(x, y, z, w * m_dV, m_ionDensity);  // Add to ion density
  AddParticle(x, y, z, w * ElementaryCharge * m_dV,
              m_chargeDensity);  // Add to charge density
}

void ComponentGrid::AddNegativeIon(const double x, const double y,
                                   const double z, const double w) {
  AddParticle(x, y, z, w * m_dV,
              m_negativeIonDensity);  // Add to negative ion density
  AddParticle(x, y, z, w * -ElementaryCharge * m_dV,
              m_chargeDensity);  // Add to charge density
}

void ComponentGrid::AddElectron(const double x, const double y, const double z,
                                const double w) {
  AddParticle(x, y, z, w * m_dV, m_electronDensity);  // Add to electron density
  AddParticle(x, y, z, w * -ElementaryCharge * m_dV,
              m_chargeDensity);  // Add to charge density
}

void ComponentGrid::AddHole(const double x, const double y, const double z,
                            const double w) {
  AddParticle(x, y, z, w * m_dV, m_holeDensity);  // Add to hole density
  AddParticle(x, y, z, w * ElementaryCharge * m_dV,
              m_chargeDensity);  // Add to charge density
}

bool ComponentGrid::ElectronVelocity(const double x, const double y,
                                     const double z, double& vx, double& vy,
                                     double& vz) {
  if (m_eVelocity.empty()) throw Exception("Map not available");
  double p = 0.;
  bool active = true;
  return GetField(x, y, z, m_eVelocity, vx, vy, vz, p, active);
}

bool ComponentGrid::HoleVelocity(const double x, const double y, const double z,
                                 double& vx, double& vy, double& vz) {
  if (m_hVelocity.empty()) throw Exception("Map not available");
  double p = 0.;
  bool active = true;
  return GetField(x, y, z, m_hVelocity, vx, vy, vz, p, active);
}

bool ComponentGrid::LoadElectronAttachment(const std::string& fname,
                                           const std::string& fmt,
                                           const std::size_t col,
                                           const double scaleX) {
  // Read the file.
  return LoadData(fname, fmt, scaleX, m_eAttachment, col);
}

bool ComponentGrid::LoadHoleAttachment(const std::string& fname,
                                       const std::string& fmt,
                                       const std::size_t col,
                                       const double scaleX) {
  // Read the file.
  return LoadData(fname, fmt, scaleX, m_hAttachment, col);
}

bool ComponentGrid::LoadData(const std::string& filename, std::string format,
                             const double scaleX,
                             std::vector<std::vector<std::vector<double>>>& tab,
                             const std::size_t col) {
  if (!m_hasMesh) {
    if (!LoadMesh(filename, format, scaleX)) throw Exception("Mesh not set");
  }

  const auto fmt = GetFormat(format);
  if (fmt == Format::Unknown)
    throw Exception("Unknown format (" + format + ")");
  // Check the column index.
  std::size_t offset = 0;
  if (fmt == Format::XY || fmt == Format::IJ) {
    if (col < 2)
      throw Exception("Unexpected column index (" + std::to_string(col) + ")");
    offset = 2;
  } else {
    if (col < 3)
      throw Exception("Unexpected column index (" + std::to_string(col) + ")");
    offset = 3;
  }

  // Set up the grid.
  tab.assign(m_nX[0], std::vector<std::vector<double>>(
                          m_nX[1], std::vector<double>(m_nX[2], 0.)));

  std::size_t nValues = 0;
  // Keep track of which elements have been read.
  std::vector<std::vector<std::vector<bool>>> isSet(
      m_nX[0], std::vector<std::vector<bool>>(
                   m_nX[1], std::vector<bool>(m_nX[2], false)));

  std::ifstream infile(filename);
  if (!infile) throw Exception("Could not open file " + filename);

  std::string line;
  std::size_t nLines = 0;
  bool bad = false;
  // Read the file line by line.
  while (std::getline(infile, line)) {
    ++nLines;
    // Strip white space from beginning of line.
    ltrim(line);
    // Skip empty lines.
    if (line.empty()) continue;
    // Skip comments.
    if (IsComment(line)) continue;
    std::size_t i = 0;
    std::size_t j = 0;
    std::size_t k = 0;
    double val = 0;
    std::istringstream data(line);
    if (fmt == Format::XY) {
      double x, y;
      data >> x >> y;
      if (data.fail()) {
        PrintError(m_className + "::LoadData", nLines, "coordinates");
        bad = true;
        break;
      }
      x *= scaleX;
      y *= scaleX;
      if (m_nX[0] > 1) {
        const double u = std::round((x - m_xMin[0]) * m_sX[0]);
        i = u < 0. ? 0 : static_cast<std::size_t>(u);
        if (i >= m_nX[0]) i = m_nX[0] - 1;
      }
      if (m_nX[1] > 1) {
        const double v = std::round((y - m_xMin[1]) * m_sX[1]);
        j = v < 0. ? 0 : static_cast<std::size_t>(v);
        if (j >= m_nX[1]) j = m_nX[1] - 1;
      }
    } else if (fmt == Format::XYZ) {
      double x, y, z;
      data >> x >> y >> z;
      if (data.fail()) {
        PrintError(m_className + "::LoadData", nLines, "coordinates");
        bad = true;
        break;
      }
      x *= scaleX;
      y *= scaleX;
      z *= scaleX;
      if (m_nX[0] > 1) {
        const double u = std::round((x - m_xMin[0]) * m_sX[0]);
        i = u < 0. ? 0 : static_cast<std::size_t>(u);
        if (i >= m_nX[0]) i = m_nX[0] - 1;
      }
      if (m_nX[1] > 1) {
        const double v = std::round((y - m_xMin[1]) * m_sX[1]);
        j = v < 0. ? 0 : static_cast<std::size_t>(v);
        if (j >= m_nX[1]) j = m_nX[1] - 1;
      }
      if (m_nX[2] > 1) {
        const double w = std::round((z - m_xMin[2]) * m_sX[2]);
        k = w < 0. ? 0 : static_cast<std::size_t>(w);
        if (k >= m_nX[2]) k = m_nX[2] - 1;
      }
    } else if (fmt == Format::IJ) {
      data >> i >> j;
      if (data.fail()) {
        PrintError(m_className + "::LoadData", nLines, "indices");
        bad = true;
        break;
      }
    } else if (fmt == Format::IJK) {
      data >> i >> j >> k;
      if (data.fail()) {
        PrintError(m_className + "::LoadData", nLines, "indices");
        bad = true;
        break;
      }
    } else if (fmt == Format::YXZ) {
      double x, y, z;
      data >> y >> x >> z;
      if (data.fail()) {
        PrintError(m_className + "::LoadData", nLines, "coordinates");
        bad = true;
        break;
      }
      x *= scaleX;
      y *= scaleX;
      z *= scaleX;
      if (m_nX[0] > 1) {
        const double u = std::round((x - m_xMin[0]) * m_sX[0]);
        i = u < 0. ? 0 : static_cast<std::size_t>(u);
        if (i >= m_nX[0]) i = m_nX[0] - 1;
      }
      if (m_nX[1] > 1) {
        const double v = std::round((y - m_xMin[1]) * m_sX[1]);
        j = v < 0. ? 0 : static_cast<std::size_t>(v);
        if (j >= m_nX[1]) j = m_nX[1] - 1;
      }
      if (m_nX[2] > 1) {
        const double w = std::round((z - m_xMin[2]) * m_sX[2]);
        k = w < 0. ? 0 : static_cast<std::size_t>(w);
        if (k >= m_nX[2]) k = m_nX[2] - 1;
      }
    }
    // Check the indices.
    if (i >= m_nX[0] || j >= m_nX[1] || k >= m_nX[2]) {
      std::cerr << m_className << "::LoadData:\n"
                << "    Error reading line " << nLines << ".\n"
                << "    Index (" << i << ", " << j << ", " << k
                << ") out of range.\n";
      continue;
    }
    if (isSet[i][j][k]) {
      std::cerr << m_className << "::LoadData:\n"
                << "    Error reading line " << nLines << ".\n"
                << "    Node (" << i << ", " << j << ", " << k
                << ") has already been set.\n";
      continue;
    }

    // Skip to the requested column.
    for (std::size_t ii = 0; ii < col - offset; ++ii) {
      double dummy = 0.;
      data >> dummy;
      if (data.fail()) {
        PrintError(m_className + "::LoadData", nLines,
                   "column " + std::to_string(offset + ii));
        break;
      }
    }
    if (data.fail()) {
      bad = true;
      break;
    }
    data >> val;

    if (data.fail()) {
      PrintError(m_className + "::LoadData", nLines,
                 "column " + std::to_string(col));
      bad = true;
      break;
    }

    if (fmt == Format::XY || fmt == Format::IJ) {
      // Two-dimensional map
      for (std::size_t kk = 0; kk < m_nX[2]; ++kk) {
        tab[i][j][kk] = val;
        isSet[i][j][kk] = true;
      }
    } else {
      tab[i][j][k] = val;
      isSet[i][j][k] = true;
    }
    ++nValues;
  }
  infile.close();
  if (bad) return false;
  std::cout << m_className << "::LoadData:\n"
            << "    Read " << nValues << " values from " << filename << ".\n";
  std::size_t nExpected = m_nX[0] * m_nX[1];
  if (fmt == Format::XYZ || fmt == Format::IJK || fmt == Format::YXZ) {
    nExpected *= m_nX[2];
  }
  if (nExpected != nValues) {
    std::cerr << m_className << "::LoadData:\n"
              << "   Expected " << nExpected << " values.\n";
  }
  return true;
}

bool ComponentGrid::GetData(
    const std::array<double, 3>& xi,
    const std::vector<std::vector<std::vector<double>>>& tab, double& val) {
  if (!m_hasMesh) {
    std::cerr << m_className << "::GetData: Mesh is not set.\n";
    return false;
  }
  // Reduce the point to the basic cell (in case of periodicity) and
  // check if it is inside the mesh.
  std::array<double, 3> xr;
  for (std::size_t i = 0; i != 3; ++i) {
    bool Mirrored = false;
    Symmetry sym = m_symmetries.GetSymmetries(i);
    xr[i] = Reduce(xi[i], m_xMin[i], m_xMax[i], sym, Mirrored);
    if (xr[i] < m_xMin[i] || xr[i] > m_xMax[i]) return false;
  }

  // Get the indices.
  const double sx = (xr[0] - m_xMin[0]) * m_sX[0];
  const double sy = (xr[1] - m_xMin[1]) * m_sX[1];
  const double sz = (xr[2] - m_xMin[2]) * m_sX[2];
  const std::size_t i0 = static_cast<std::size_t>(std::floor(sx));
  const std::size_t j0 = static_cast<std::size_t>(std::floor(sy));
  const std::size_t k0 = static_cast<std::size_t>(std::floor(sz));
  const double ux = sx - i0;
  const double uy = sy - j0;
  const double uz = sz - k0;
  const std::size_t i1 = std::min(i0 + 1, m_nX[0] - 1);
  const std::size_t j1 = std::min(j0 + 1, m_nX[1] - 1);
  const std::size_t k1 = std::min(k0 + 1, m_nX[2] - 1);
  const double vx = 1. - ux;
  const double vy = 1. - uy;
  const double vz = 1. - uz;
  const double n000 = tab[i0][j0][k0];
  const double n100 = tab[i1][j0][k0];
  const double n010 = tab[i0][j1][k0];
  const double n110 = tab[i1][j1][k0];
  const double n001 = tab[i0][j0][k1];
  const double n101 = tab[i1][j0][k1];
  const double n011 = tab[i0][j1][k1];
  const double n111 = tab[i1][j1][k1];

  if (m_debug) {
    std::cout << m_className << "::GetData: Interpolating at (" << xi[0] << ", "
              << xi[1] << ", " << xi[2] << ").\n"
              << "    X: " << i0 << " (" << ux << ") - " << i1 << " (" << vx
              << ").\n"
              << "    Y: " << j0 << " (" << uy << ") - " << j1 << " (" << vy
              << ").\n"
              << "    Z: " << k0 << " (" << uz << ") - " << k1 << " (" << vz
              << ").\n";
  }
  val = ((n000 * vx + n100 * ux) * vy + (n010 * vx + n110 * ux) * uy) * vz +
        ((n001 * vx + n101 * ux) * vy + (n011 * vx + n111 * ux) * uy) * uz;

  return true;
}

bool ComponentGrid::ElectronAttachment(const double x, const double y,
                                       const double z, double& att) {
  // Make sure the map has been loaded.
  if (m_eAttachment.empty()) throw Exception("Map not available");
  return GetData({x, y, z}, m_eAttachment, att);
}

bool ComponentGrid::HoleAttachment(const double x, const double y,
                                   const double z, double& att) {
  // Make sure the map has been loaded.
  if (m_hAttachment.empty()) throw Exception("Map not available");
  return GetData({x, y, z}, m_hAttachment, att);
}

bool ComponentGrid::ElectronMobility(const double x, const double y,
                                     const double z, double& mu) {
  // Make sure the map has been loaded.
  if (m_eMobility.empty()) throw Exception("Map not available");
  return GetData({x, y, z}, m_eMobility, mu);
}

bool ComponentGrid::HoleMobility(const double x, const double y, const double z,
                                 double& mu) {
  // Make sure the map has been loaded.
  if (m_hMobility.empty()) throw Exception("Map not available");
  return GetData({x, y, z}, m_hMobility, mu);
}

bool ComponentGrid::IonDensity(const double x, const double y, const double z,
                               double& rho) {
  // Make sure the map has been loaded.
  if (m_ionDensity.empty()) throw Exception("Map not available");
  return GetData({x, y, z}, m_ionDensity, rho);
}

bool ComponentGrid::NegativeIonDensity(const double x, const double y,
                                       const double z, double& rho) {
  // Make sure the map has been loaded.
  if (m_negativeIonDensity.empty()) throw Exception("Map not available");
  return GetData({x, y, z}, m_negativeIonDensity, rho);
}

bool ComponentGrid::ElectronDensity(const double x, const double y,
                                    const double z, double& rho) {
  // Make sure the map has been loaded.
  if (m_electronDensity.empty()) throw Exception("Map not available");
  return GetData({x, y, z}, m_electronDensity, rho);
}

bool ComponentGrid::HoleDensity(const double x, const double y, const double z,
                                double& rho) {
  // Make sure the map has been loaded.
  if (m_holeDensity.empty()) throw Exception("Map not available");
  return GetData({x, y, z}, m_holeDensity, rho);
}

bool ComponentGrid::ChargeDensity(const double x, const double y,
                                  const double z, double& q) {
  // Make sure the map has been loaded.
  if (m_chargeDensity.empty()) throw Exception("Map not available");
  return GetData({x, y, z}, m_chargeDensity, q);
}

ComponentGrid::Format ComponentGrid::GetFormat(std::string format) {
  std::transform(format.begin(), format.end(), format.begin(), toupper);
  if (format == "XY") {
    return Format::XY;
  } else if (format == "XZ") {
    return Format::XZ;
  } else if (format == "XYZ") {
    return Format::XYZ;
  } else if (format == "IJ") {
    return Format::IJ;
  } else if (format == "IK") {
    return Format::IK;
  } else if (format == "IJK") {
    return Format::IJK;
  } else if (format == "YXZ") {
    return Format::YXZ;
  }
  return Format::Unknown;
}

bool ComponentGrid::GetNodeIndex(double x, const double y, const double z,
                                 std::size_t& i, std::size_t& j,
                                 std::size_t& k) {
  if (x < m_xMin[0] || y < m_xMin[1] || z < m_xMin[2]) return false;
  if (x > m_xMax[0] || y > m_xMax[1] || z > m_xMax[2]) return false;

  if (m_nX[0] > 1) {
    const double u = std::round((x - m_xMin[0]) * m_sX[0]);
    i = u < 0. ? 0 : static_cast<std::size_t>(u);
    if (i >= m_nX[0]) i = m_nX[0] - 1;
  }
  if (m_nX[1] > 1) {
    const double v = std::round((y - m_xMin[1]) * m_sX[1]);
    j = v < 0. ? 0 : static_cast<std::size_t>(v);
    if (j >= m_nX[1]) j = m_nX[1] - 1;
  }
  if (m_nX[2] > 1) {
    const double w = std::round((z - m_xMin[2]) * m_sX[2]);
    k = w < 0. ? 0 : static_cast<std::size_t>(w);
    if (k >= m_nX[2]) k = m_nX[2] - 1;
  }
  return true;
}

}  // namespace Garfield
