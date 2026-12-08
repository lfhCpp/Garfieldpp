#include "Garfield/TrackBichsel.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

#include "Garfield/Exceptions.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumSilicon.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/Utilities.hh"

namespace {
/// Subshells of silicon: binding energy [eV], occupancy, fluorescence yield.
/// Taken from Heed's `shelllist_solid.dat`, which uses the band gap (1.12 eV)
/// rather than an atomic value for the valence shell. Note that the K edge,
/// 1839 eV, is the same value the energy grid in Initialise is anchored to.
struct Subshell {
  double energy;
  int nElectrons;
  double fluorescence;
};

constexpr std::array<Subshell, 5> Shells = {{
    {1839., 2, 0.05},    // K   (1s)
    {149.7, 2, 3.e-5},   // L1  (2s)
    {99.8, 2, 3.7e-4},   // L2  (2p1/2)
    {99.2, 4, 3.8e-4},   // L3  (2p3/2)
    {1.12, 4, 0.}        // valence
}};
/// Index of the valence shell, which does not relax.
constexpr int iValence = 4;

/// Direction at a polar angle theta with respect to (dx, dy, dz),
/// with a uniformly distributed azimuth.
void RotateDirection(const double dx, const double dy, const double dz,
                     const double theta, double& ux, double& uy, double& uz) {
  // Build a unit vector perpendicular to the reference direction.
  double e1x = 0., e1y = 0., e1z = 0.;
  if (fabs(dx) < 0.5) {
    e1x = 1.;
  } else {
    e1y = 1.;
  }
  const double dot = e1x * dx + e1y * dy + e1z * dz;
  e1x -= dot * dx;
  e1y -= dot * dy;
  e1z -= dot * dz;
  const double norm = sqrt(e1x * e1x + e1y * e1y + e1z * e1z);
  if (norm < 1.e-12) {
    Garfield::RndmDirection(ux, uy, uz);
    return;
  }
  e1x /= norm;
  e1y /= norm;
  e1z /= norm;
  // Complete the basis.
  const double e2x = dy * e1z - dz * e1y;
  const double e2y = dz * e1x - dx * e1z;
  const double e2z = dx * e1y - dy * e1x;
  const double phi = Garfield::TwoPi * Garfield::RndmUniform();
  const double st = sin(theta);
  const double ct = cos(theta);
  const double cp = cos(phi);
  const double sp = sin(phi);
  ux = st * (cp * e1x + sp * e2x) + ct * dx;
  uy = st * (cp * e1y + sp * e2y) + ct * dy;
  uz = st * (cp * e1z + sp * e2z) + ct * dz;
}

bool IsComment(const std::string& line) {
  if (line.empty()) return false;
  if (line[0] == '#') return true;
  if (line.size() > 1 && (line[0] == '/' && line[1] == '/')) return true;
  return false;
}

}  // namespace

namespace Garfield {

TrackBichsel::TrackBichsel() : Track("Bichsel"), m_speed(SpeedOfLight) {
  Initialise();
}

TrackBichsel::TrackBichsel(Sensor* sensor) : TrackBichsel() {
  if (!sensor) throw Exception("sensor is nullptr");
  m_sensor = sensor;
}

bool TrackBichsel::Initialise() {
  std::cout << m_className << "::Initialize:\n";
  // Reset the tables.
  m_E.fill(0.);
  m_dfdE.fill(0.);
  m_eps1.fill(0.);
  m_eps2.fill(0.);
  m_int.fill(0.);
  m_k1.fill(0.);

  MediumSilicon si;
  m_density = si.GetNumberDensity();
  // Conversion from loss function to oscillator strength density.
  m_conv = ElectronMass /
           (2 * Pi2 * FineStructureConstant * pow(HbarC, 3) * m_density);
  // Number of bins for each factor of 2 in energy
  constexpr std::size_t n2 = 64;
  const double u = log(2.) / n2;
  const double um = exp(u);
  constexpr double kEdge = 1839.;
  // Anchor the grid such that the K edge coincides with a bin boundary, an
  // integer number of octaves above the first bin (which is then close to,
  // but not exactly, 1.5 eV). This reproduces the energy grid on which
  // heps.tab, macom.tab and emerc.tab are tabulated.
  const double ken = std::floor(log(kEdge / 1.5) / (u * n2));
  m_E[0] = kEdge / pow(2, ken);
  if (m_debug) std::cout << "  Bin       Energy [eV]\n";
  for (size_t j = 0; j < NEnergyBins; ++j) {
    m_E[j + 1] = m_E[j] * um;
    if (!m_debug) continue;
    if ((j + 1) % 50 == 0) std::printf(" %4zu %16.8f\n", j + 1, m_E[j]);
  }

  // Read in the complex dielectric function (epsilon). This is used
  // for the cross section of small momentum transfer excitations.
  std::string path = "";
  auto installdir = std::getenv("GARFIELD_INSTALL");
  if (!installdir)
    throw Exception("Environment variable GARFIELD_INSTALL not set");
  path = std::string(installdir) + "/share/Garfield/Data/";
  std::ifstream infile;
  std::cout << "    Reading dielectric function.\n";
  infile.open(path + "heps.tab", std::ios::in);
  if (!infile) throw Exception("Could not open heps.tab");
  bool ok = true;
  for (std::string line; std::getline(infile, line);) {
    ltrim(line);
    // Skip comments and empty lines.
    if (IsComment(line)) continue;
    std::istringstream data(line);
    size_t j;
    double energy, eps1, eps2, lossFunction;
    data >> j >> energy >> eps1 >> eps2 >> lossFunction;
    if (j < 1 || j > NEnergyBins) {
      std::cerr << "    Index out of range.\n";
      ok = false;
      break;
    }
    --j;
    m_eps1[j] = eps1;
    m_eps2[j] = eps2;
    m_dfdE[j] = lossFunction * m_conv * m_E[j];
  }
  infile.close();
  if (!ok) throw Exception("Error reading dielectric function");

  // Read in a table of the generalized oscillator strength density
  // integrated over the momentum transfer K, corresponding to the
  // function A(E) in Equation (2.11) in (Bichsel, 1988).
  // These values are used for calculating the cross section for
  // longitudinal excitations of K and L shell electrons
  // with large momentum transfer.
  std::cout << "    Reading K and L shell calculations.\n";
  infile.open(path + "macom.tab", std::ios::in);
  if (!infile) throw Exception("Could not open macom.tab");
  for (std::string line; std::getline(infile, line);) {
    ltrim(line);
    if (IsComment(line)) continue;
    std::istringstream data(line);
    size_t j;
    double energy, val;
    data >> j >> energy >> val;
    if (j < 1 || j > NEnergyBins) {
      std::cerr << "    Index out of range.\n";
      ok = false;
      break;
    }
    --j;
    m_int[j] = val;
  }
  infile.close();
  if (!ok) throw Exception("Error reading K/L shell data");

  // Read in a table of the generalized oscillator strength density
  // for M shell electrons integrated over the momentum transfer K.
  // Based on equations in the appendix in Emerson et al.,
  // Phys. Rev. B 7 (1973), 1798 (DOI 10.1103/PhysRevB.7.1798)
  std::cout << "    Reading M shell calculations.\n";
  infile.open(path + "emerc.tab", std::ios::in);
  if (!infile) throw Exception("Could not open emerc.tab");
  for (std::string line; std::getline(infile, line);) {
    ltrim(line);
    if (IsComment(line)) continue;
    std::istringstream data(line);
    size_t j;
    double energy, a, k1;
    data >> j >> energy >> a >> k1;
    if (j < 1 || j > NEnergyBins) {
      std::cerr << "    Index out of range.\n";
      ok = false;
      break;
    }
    --j;
    m_int[j] = a;
    m_k1[j] = k1;
    if (!m_debug) continue;
    if (j < 19 || j > 30) continue;
    std::printf(" %4zu %11.2f %11.2f %12.6f %12.6f\n", j + 1, m_E[j], energy,
                m_int[j], m_k1[j]);
  }
  infile.close();
  if (!ok) throw Exception("Error reading M shell data");

  double s0 = 0.;
  double s1 = 0.;
  double avI = 0.;
  for (size_t j = 0; j < NEnergyBins; ++j) {
    const auto logE = log(m_E[j]);
    const double dE = m_E[j + 1] - m_E[j];
    s0 += m_dfdE[j] * dE;
    s1 += m_dfdE[j] * dE * m_E[j];
    avI += m_dfdE[j] * dE * logE;
  }
  if (m_debug) {
    std::printf("    S0  = %15.5f\n", s0);
    std::printf("    S1  = %15.5f\n", s1);
    std::printf("    lnI = %15.5f\n", avI);
  }
  m_initialised = true;
  return true;
}

bool TrackBichsel::ComputeCrossSection() {
  if (!m_initialised) throw Exception("Not initialised");

  const double bg = GetBetaGamma();
  if (m_debug) {
    std::cerr << m_className << "::ComputeCrossSection:\n"
              << "    Calculating differential cross-section for bg = " << bg
              << ".\n";
  }
  const double gamma = sqrt(bg * bg + 1.);
  // Prefactors in Bhabha formula.
  const double g1 = (gamma - 1.) * (gamma - 1.) / (gamma * gamma);
  const double g2 = (2. * gamma - 1.) / (gamma * gamma);

  const double ek = GetKineticEnergy();
  const double rm = ElectronMass / m_mass;
  // Maximum energy transfer.
  double emax = 2 * ElectronMass * bg * bg;
  if (m_isElectron) {
    emax = 0.5 * ek;
  } else {
    emax = 2 * ElectronMass * bg * bg / (1. + 2 * gamma * rm + rm * rm);
  }
  if (m_debug) std::printf("    Max. energy transfer: %12.4f eV\n", emax);
  const double betaSq = bg * bg / (1. + bg * bg);
  m_speed = SpeedOfLight * sqrt(betaSq);
  constexpr size_t nTerms = 3;
  std::array<double, nTerms + 1> m0;
  std::array<double, nTerms + 1> m1;
  std::array<double, nTerms + 1> m2;
  m0.fill(0.);
  m1.fill(0.);
  m2.fill(0.);

  std::array<std::array<double, NEnergyBins>, nTerms + 1> cs;
  std::vector<double> cdf(NEnergyBins, 0.);

  const auto betaSqOverEmax = betaSq / emax;
  const auto twoMeBetaSq = 2 * ElectronMass * betaSq;

  size_t jmax = 0;
  for (size_t j = 0; j < NEnergyBins; ++j) {
    if (m_E[j] > emax) break;
    jmax = j + 1;
    const auto e2 = m_E[j] * m_E[j];
    double q1 = RydbergEnergy;
    // CCS-33, 39 & 47
    if (m_E[j] < 11.9) {
      q1 = m_k1[j] * m_k1[j] * RydbergEnergy;
    } else if (m_E[j] < 100.) {
      constexpr double k1 = 0.025;
      q1 = k1 * k1 * RydbergEnergy;
    }
    const auto qmin = e2 / twoMeBetaSq;
    if (m_E[j] < 11.9 && q1 <= qmin) {
      cs[0][j] = 0.;
    } else {
      cs[0][j] = m_E[j] * m_dfdE[j] * log(q1 / qmin);
    }
    // Fano Eq. (47).
    auto b1 = 1. - betaSq * m_eps1[j];
    if (b1 == 0.) b1 = 1.e-20;
    const auto b2 = betaSq * m_eps2[j];
    const auto g = m_E[j] * m_dfdE[j] * (-0.5) * log(b1 * b1 + b2 * b2);
    auto theta = atan(b2 / b1);
    if (theta < 0.) theta += Pi;
    const auto epsSq = m_eps1[j] * m_eps1[j] + m_eps2[j] * m_eps2[j];
    const auto h = m_conv * e2 * (betaSq - m_eps1[j] / epsSq) * theta;
    cs[1][j] = g + h;
    // The integral was over d(lnK) rather than d(lnQ)
    cs[2][j] = 2 * m_int[j];
    if (m_isElectron) {
      // Uehling Eq. (9).
      const double u = m_E[j] / (ek - m_E[j]);
      const double v = m_E[j] / ek;
      cs[2][j] *= (1. + u * u + g1 * v * v - g2 * u);
    } else {
      // Uehling Eq. (2).
      cs[2][j] *= (1. - m_E[j] * betaSqOverEmax);
    }
    cs[3][j] = 0.;
    cs[nTerms][j] = 0.;
    const double dE = m_E[j + 1] - m_E[j];
    for (size_t k = 0; k < nTerms; ++k) {
      m0[k] += cs[k][j] * dE / e2;
      m1[k] += cs[k][j] * dE / m_E[j];
      m2[k] += cs[k][j] * dE;
      cs[nTerms][j] += cs[k][j];
    }
    m0[nTerms] += cs[nTerms][j] * dE / e2;
    m1[nTerms] += cs[nTerms][j] * dE / m_E[j];
    m2[nTerms] += cs[nTerms][j] * dE;
    cs[nTerms][j] /= e2;
    if (!m_debug) continue;
    if ((j + 1) % 10 != 0) continue;
    std::printf(" %4zu %9.1f %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f\n", j + 1,
                m_E[j], m_dfdE[j], g, h, cs[0][j], cs[1][j], cs[2][j]);
  }
  if (jmax == 0) {
    std::cerr << m_className << "::ComputeCrossSection:\n    Maximum energy "
              << "transfer (" << emax << " eV) is below the first bin of the "
              << "energy grid (" << m_E[0] << " eV).\n";
    return false;
  }
  if (jmax < NEnergyBins) cdf.resize(jmax);
  if (m_debug) {
    printf("  M0: %15.4f %15.4f %15.4f %15.4f\n", m0[0], m0[1], m0[2], m0[3]);
    printf("  M1: %15.4f %15.4f %15.4f %15.4f\n", m1[0], m1[1], m1[2], m1[3]);
    printf("  M2: %15.4f %15.4f %15.4f %15.4f\n", m2[0], m2[1], m2[2], m2[3]);
  }
  // Calculate the cumulative differential cross-section, using the same
  // quadrature as the moments above (the cross-section in bin j applies over
  // the interval [E_j, E_j+1]). The cumulative distribution through bin j is
  // labelled with E_j, so that the total is identical to M0 by construction.
  cdf[0] = cs[nTerms][0] * (m_E[1] - m_E[0]);
  for (size_t j = 1; j < jmax; ++j) {
    const double dE = m_E[j + 1] - m_E[j];
    cdf[j] = cdf[j - 1] + cs[nTerms][j] * dE;
  }

  constexpr double ary = BohrRadius * RydbergEnergy;
  constexpr double prefactor = 8 * Pi * ary * ary / ElectronMass;
  const double dec = m_q * m_q * m_density * prefactor / betaSq;
  m_imfp = m0.back() * dec;
  m_dEdx = m1.back() * dec;
  // Calculate the residual cross-section.
  double integral = cdf.back();
  if (emax > m_E.back()) {
    const double e1 = m_E.back();
    // Bichsel, FSR-99 (subroutine SPTS in covlib.for).
    constexpr double sbb = 720.;
    const double bbb = 1. - sbb * betaSqOverEmax;
    const double rm0 = bbb * ((1. / e1 - 1. / emax) +
                              2 * (1. / (e1 * e1) - 1. / (emax * emax))) -
                       betaSqOverEmax * log(emax / e1);
    // Corresponding contribution to the first moment (subroutine HPART).
    // Without it the stopping power loses the entire relativistic rise.
    double rm1 = bbb * log(emax / e1) + sbb * (1. / e1 - 1. / emax) -
                 betaSq * (1. - e1 / emax);
    if (m_isElectron) {
      // FSR-143 and Uehling Eq. (9).
      const double lg = log(emax) - log(ek - e1);
      rm1 = log(emax / e1) + lg - 1. / (1. - e1 / ek) + 2. +
            g1 * (0.125 - 0.5 * (e1 / ek) * (e1 / ek)) + g2 * lg;
    }
    if (m_debug) {
      std::printf("    Residual M0 = %15.5f\n", rm0 * 14. * dec);
      std::printf("    Residual M1 = %15.5f\n", rm1 * 14. * dec);
    }
    m_imfp += rm0 * 14. * dec;
    m_dEdx += rm1 * 14. * dec;
    m0.back() += rm0;
    m1.back() += rm1;
    integral += 14. * rm0;
  }
  if (m_debug) {
    std::printf("    M0 = %12.4f cm-1      ... inverse mean free path\n",
                m_imfp);
    std::printf("    M1 = %12.4f keV/cm    ... dE/dx\n", m_dEdx * 1.e-3);
    std::printf("    M2 = %12.4f keV2/cm\n", m2.back() * dec * 1.e-6);
  }
  const double scale = 1. / integral;
  for (size_t j = 0; j < jmax; ++j) {
    cdf[j] *= scale;
    if (!m_debug) continue;
    if ((j + 1) % 20 != 0) continue;
    std::printf(" %4zu %9.1f %15.6f\n", j + 1, m_E[j], cdf[j]);
  }
  // Keep the cumulative distribution on the energy grid and invert it when
  // sampling. Pre-inverting it on a grid of equal probability steps, as was
  // done before, cannot resolve the high-energy tail: the last step spans
  // everything from the last per-mille of the distribution up to the end of
  // the grid, more than a decade in energy.
  m_cdf.swap(cdf);
  m_emax = emax;
  m_betaSq = betaSq;
  return true;
}

int TrackBichsel::SampleShell(const double e) const {
  // Share the collision out over the subshells that the transfer can ionise,
  // in proportion to their occupancy. For a transfer well above the binding
  // energy all electrons are equivalent, so this is the correct weight; close
  // to a threshold it overstates the shell that is just opening, but there the
  // cross-section is dominated by the distant term anyway.
  int nTotal = 0;
  for (const auto& shell : Shells) {
    if (e > shell.energy) nTotal += shell.nElectrons;
  }
  if (nTotal == 0) return -1;
  int k = static_cast<int>(RndmUniform() * nTotal);
  for (size_t i = 0; i < Shells.size(); ++i) {
    if (e <= Shells[i].energy) continue;
    k -= Shells[i].nElectrons;
    if (k < 0) return static_cast<int>(i);
  }
  return -1;
}

double TrackBichsel::SampleAngle(const double e) const {
  // Kinematics of a collision with a free electron at rest. This is the right
  // relation for the close collisions that produce energetic delta electrons;
  // for the soft, distant collisions that make up most of the spectrum it is
  // not, but there it returns close to 90 degrees, which is also what a dipole
  // excitation by a fast particle gives.
  if (e <= 0. || m_emax <= 0.) return HalfPi;
  constexpr double twoMe = 2 * ElectronMass;
  double cosSq = (e / m_emax) * ((m_emax + twoMe) / (e + twoMe));
  if (cosSq > 1.) cosSq = 1.;
  return acos(sqrt(cosSq));
}

void TrackBichsel::Relax(const int shell, std::vector<Electron>& electrons,
                         std::vector<Photon>& photons) const {
  // A hole in the valence band does not relax any further.
  if (shell < 0 || shell >= iValence) return;
  // The hole is filled from the next shell out: K holes from the L shell,
  // L holes from the valence band.
  const int next = shell == 0 ? 3 : iValence;
  const double eb = Shells[shell].energy;
  const double en = Shells[next].energy;
  if (RndmUniform() < Shells[shell].fluorescence) {
    // Radiative transition. For the K shell this is the Si K-alpha line at
    // 1839 - 99.2 = 1740 eV.
    Photon photon;
    photon.e = eb - en;
    RndmDirection(photon.dx, photon.dy, photon.dz);
    photons.push_back(photon);
    Relax(next, electrons, photons);
  } else {
    // Auger transition: one electron fills the hole, a second is ejected,
    // leaving two holes in the shell above.
    Electron electron;
    electron.e = eb - 2 * en;
    RndmDirection(electron.dx, electron.dy, electron.dz);
    electrons.push_back(electron);
    Relax(next, electrons, photons);
    Relax(next, electrons, photons);
  }
}

double TrackBichsel::SampleEnergyTransfer() const {
  if (m_cdf.empty()) return 0.;
  const double u = RndmUniform();
  if (u >= m_cdf.back()) {
    // Above the tabulated range the target electrons are effectively free, so
    // the cross-section is the one used for the residual moments. Sample the
    // 1/E^2 dependence by inversion and apply the spin factor by rejection.
    const double e1 = m_E.back();
    const double a = 1. / e1;
    const double b = 1. / m_emax;
    for (size_t i = 0; i < 100; ++i) {
      const double e = 1. / (a - RndmUniform() * (a - b));
      if (RndmUniform() < 1. - m_betaSq * e / m_emax) return e;
    }
    return e1;
  }
  // Locate the interval. Because u is below the last entry, there is always
  // an entry above it and the iterator cannot be the end.
  const auto it1 = std::upper_bound(m_cdf.cbegin(), m_cdf.cend(), u);
  if (it1 == m_cdf.cbegin()) return m_E.front();
  const auto it0 = std::prev(it1);
  const double x0 = *it0;
  const double x1 = *it1;
  const size_t j = it0 - m_cdf.cbegin();
  const double f = x1 > x0 ? (u - x0) / (x1 - x0) : 0.;
  return m_E[j] + f * (m_E[j + 1] - m_E[j]);
}

bool TrackBichsel::NewTrack(const double x0, const double y0, const double z0,
                            const double t0, const double dx0, const double dy0,
                            const double dz0) {
  // Make sure a sensor has been defined.
  if (!m_sensor) throw Exception("Sensor is not defined");
  // Reset the list of clusters.
  m_clusters.clear();
  // If not yet done, compute the cross-section table.
  if (m_isChanged) {
    if (!ComputeCrossSection())
      throw Exception("Could not calculate cross-section table");
    m_isChanged = false;
  }

  // Make sure we are inside a medium.
  Medium* medium = m_sensor->GetMedium(x0, y0, z0);
  if (!medium || !medium->IsIonisable())
    throw Exception("No ionisable medium at initial position");

  // Check if the medium is silicon.
  if (medium->GetName() != "Si") throw Exception("Medium is not silicon");

  // Normalise the direction vector.
  double dx = dx0, dy = dy0, dz = dz0;
  const double d = sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0);
  if (d < Small) {
    // In case of a null vector, choose a random direction.
    RndmDirection(dx, dy, dz);
  } else {
    dx = dx0 / d;
    dy = dy0 / d;
    dz = dz0 / d;
  }
  const double dt = m_speed > 0. ? 1. / m_speed : 0.;

  double x = x0;
  double y = y0;
  double z = z0;
  double t = t0;
  const double mfp = 1. / m_imfp;
  double ekin = GetKineticEnergy();
  while (ekin > 0.) {
    const double step = -log(RndmUniformPos()) * mfp;
    x += dx * step;
    y += dy * step;
    z += dz * step;
    t += dt * step;

    medium = m_sensor->GetMedium(x, y, z);
    if (!medium || !medium->IsIonisable() || medium->GetName() != "Si") {
      if (m_debug) {
        std::cout << m_className << "::NewTrack: Particle left the medium.\n";
      }
      break;
    }

    Cluster cluster;
    cluster.x = x;
    cluster.y = y;
    cluster.z = z;
    cluster.t = t;
    cluster.energy = SampleEnergyTransfer();
    if (m_useSecondaries) {
      cluster.shell = SampleShell(cluster.energy);
      if (cluster.shell >= 0) {
        // Electron ejected from the shell.
        Electron electron;
        electron.e = cluster.energy - Shells[cluster.shell].energy;
        RotateDirection(dx, dy, dz, SampleAngle(electron.e), electron.dx,
                        electron.dy, electron.dz);
        cluster.electrons.push_back(electron);
        // Relaxation of the hole it leaves behind.
        Relax(cluster.shell, cluster.electrons, cluster.photons);
        // All secondaries start at the point of the collision.
        for (auto& e : cluster.electrons) {
          e.x = x;
          e.y = y;
          e.z = z;
          e.t = t;
        }
        for (auto& p : cluster.photons) {
          p.x = x;
          p.y = y;
          p.z = z;
          p.t = t;
        }
      }
    }
    ekin -= cluster.energy;
    m_clusters.push_back(std::move(cluster));
  }
  return true;
}

double TrackBichsel::GetClusterDensity() {
  if (m_isChanged) {
    if (!ComputeCrossSection()) return 0.;
    m_isChanged = false;
  }
  return m_imfp;
}

double TrackBichsel::GetStoppingPower() {
  if (m_isChanged) {
    if (!ComputeCrossSection()) return 0.;
    m_isChanged = false;
  }
  return m_dEdx;
}

}  // namespace Garfield
