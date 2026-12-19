#include "Garfield/AvalancheMicroscopic.hh"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <future>
#include <iomanip>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

#include "Garfield/Exceptions.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/Medium.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/ViewDrift.hh"

#if defined(USEGPU)
#include "AvalancheMicroscopicGPU.h"
#endif

#include <TH1.h>

using highres_clock_t = std::chrono::high_resolution_clock;
using second_t = std::chrono::duration<double, std::ratio<1>>;

namespace {

double Mag(const double x, const double y, const double z) {
  return sqrt(x * x + y * y + z * z);
}

void Normalise(double& x, double& y, double& z) {
  const double d = Mag(x, y, z);
  if (d > 0.) {
    const double scale = 1. / d;
    x *= scale;
    y *= scale;
    z *= scale;
  }
}

void ToLocal(const std::array<std::array<double, 3>, 3>& rot, const double xg,
             const double yg, const double zg, double& xl, double& yl,
             double& zl) {
  xl = rot[0][0] * xg + rot[0][1] * yg + rot[0][2] * zg;
  yl = rot[1][0] * xg + rot[1][1] * yg + rot[1][2] * zg;
  zl = rot[2][0] * xg + rot[2][1] * yg + rot[2][2] * zg;
}

void ToGlobal(const std::array<std::array<double, 3>, 3>& rot, const double xl,
              const double yl, const double zl, double& xg, double& yg,
              double& zg) {
  xg = rot[0][0] * xl + rot[1][0] * yl + rot[2][0] * zl;
  yg = rot[0][1] * xl + rot[1][1] * yl + rot[2][1] * zl;
  zg = rot[0][2] * xl + rot[1][2] * yl + rot[2][2] * zl;
}

void RotationMatrix(double bx, double by, double bz, const double bmag,
                    const double ex, const double ey, const double ez,
                    std::array<std::array<double, 3>, 3>& rot) {
  // Adopting the Magboltz convention, the stepping is performed
  // in a coordinate system with the B field along the x axis
  // and the electric field at an angle btheta in the x-z plane.

  // Calculate the first rotation matrix (to align B with x axis).
  std::array<std::array<double, 3>, 3> rB = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
  if (bmag > Garfield::Small) {
    bx /= bmag;
    by /= bmag;
    bz /= bmag;
    const double bt = by * by + bz * bz;
    if (bt > Garfield::Small) {
      const double btInv = 1. / bt;
      rB[0][0] = bx;
      rB[0][1] = by;
      rB[0][2] = bz;
      rB[1][0] = -by;
      rB[2][0] = -bz;
      rB[1][1] = (bx * by * by + bz * bz) * btInv;
      rB[2][2] = (bx * bz * bz + by * by) * btInv;
      rB[1][2] = rB[2][1] = (bx - 1.) * by * bz * btInv;
    } else if (bx < 0.) {
      // B field is anti-parallel to x.
      rB[0][0] = -1.;
      rB[1][1] = -1.;
    }
  }
  // Calculate the second rotation matrix (rotation around x axis).
  const double fy = rB[1][0] * ex + rB[1][1] * ey + rB[1][2] * ez;
  const double fz = rB[2][0] * ex + rB[2][1] * ey + rB[2][2] * ez;
  const double ft = sqrt(fy * fy + fz * fz);
  std::array<std::array<double, 3>, 3> rX = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
  if (ft > Garfield::Small) {
    // E and B field are not parallel.
    rX[1][1] = rX[2][2] = fz / ft;
    rX[1][2] = -fy / ft;
    rX[2][1] = -rX[1][2];
  }
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t j = 0; j < 3; ++j) {
      rot[i][j] = 0.;
      for (std::size_t k = 0; k < 3; ++k) {
        rot[i][j] += rX[i][k] * rB[k][j];
      }
    }
  }
}

Garfield::Point MakePoint(const double x, const double y, const double z,
                          const double t, const double energy, const double dx,
                          const double dy, const double dz, const int band) {
  Garfield::Point p;
  p.x = x;
  p.y = y;
  p.z = z;
  p.t = t;
  p.energy = energy;
  p.kx = dx;
  p.ky = dy;
  p.kz = dz;
  p.band = band;
  return p;
}

Garfield::Point MakePoint(const double x, const double y, const double z,
                          const double t, const double energy) {
  // Randomise the direction.
  double dx = 0., dy = 0., dz = 1.;
  Garfield::RndmDirection(dx, dy, dz);
  return MakePoint(x, y, z, t, energy, dx, dy, dz, 0);
}

Garfield::Seed MakeSeed(const Garfield::Point point,
                        const Garfield::Particle particle, const size_t w) {
  Garfield::Seed seed;
  seed.pt = point;
  seed.type = particle;
  seed.w = w;
  return seed;
}

}  // namespace

namespace Garfield {

AvalancheMicroscopic::AvalancheMicroscopic() {
  m_electrons.reserve(10000);
  m_holes.reserve(10000);
  m_photons.reserve(1000);
}

AvalancheMicroscopic::AvalancheMicroscopic(Sensor* sensor)
    : AvalancheMicroscopic() {
  SetSensor(sensor);
}

void AvalancheMicroscopic::Print() const {
  std::cout << m_className << "::Print:\n";
  if (!m_sensor) {
    std::cout << "    Sensor:          not set.\n";
  } else {
    std::cout << "    Sensor:          " << m_sensor->GetNumberOfComponents()
              << " component(s), " << m_sensor->GetNumberOfElectrodes()
              << " electrode(s)\n";
  }

  auto onOff = [](const bool on) { return on ? "on" : "off"; };
  // Where a step ends. Unlike the other transport classes, the step of a
  // microscopic drift line is set by the collision rate, not by the user.
  std::cout << "    Steps end at:    ";
  if (m_useNullCollisionSteps) {
    const long n = std::lround(1. / m_nullCollScale);
    std::cout << "every collision, real or fictitious";
    if (n > 1) {
      std::cout << ",\n                     " << n
                << " per null-collision mean free time";
    }
    std::cout << "\n";
  } else {
    std::cout << "real collisions\n";
  }
  if (m_rknSteps) {
    std::printf("    %-16s %-3s  (tolerance %g, min. step %g cm)\n",
                "RKN stepping:", "on", m_rknsteperrortol, m_rknMinh);
  } else {
    std::printf("    %-16s %s\n", "RKN stepping:", "off");
  }
  std::printf("    %-16s %-3s  (semiconductors)\n", "Band structure:",
              onOff(m_useBandStructure));
  std::cout << "    Magnetic field:  ";
  if (m_useBfieldAuto) {
    std::cout << "taken into account where the sensor has one\n";
  } else {
    std::cout << (m_useBfield ? "always taken into account\n" : "ignored\n");
  }

  std::cout << "    Energy cut:      ";
  if (m_deltaCut > 0.) {
    std::cout << "electrons below " << m_deltaCut << " eV are not tracked\n";
  } else {
    std::cout << "none\n";
  }
  if (m_usePhotons) {
    std::printf("    %-16s %-3s  (", "Photons:", "on");
    if (m_gammaCut > 0.) {
      std::printf("cut %g eV, ", m_gammaCut);
    } else {
      std::printf("no cut, ");
    }
    std::printf("at most %zu interactions per primary)\n", m_photonLimit);
  } else {
    std::printf("    %-16s %s\n", "Photons:", "off");
  }
  std::cout << "    Avalanche limit: ";
  if (m_sizeCut > 0) {
    std::cout << m_sizeCut << " electrons\n";
  } else {
    std::cout << "none\n";
  }
  std::cout << "    Time window:     ";
  if (m_hasTimeWindow) {
    std::cout << m_tMin << " - " << m_tMax << " ns\n";
  } else {
    std::cout << "not set\n";
  }

  if (!m_doSignal) {
    std::printf("    %-16s %s\n", "Signal:", "off");
  } else if (m_useWeightingPotential) {
    std::printf("    %-16s %-3s  from the weighting potential\n",
                "Signal:", "on");
  } else {
    std::printf("    %-16s %-3s  from the weighting field (%s over the step)\n", "Signal:", "on",
                m_integrateWeightingField ? "integrated" : "at the midpoint");
  }
  std::printf("    %-16s %s\n", "Induced charge:",
              onOff(m_doInducedCharge));
  std::printf("    %-16s %-3s  (per-step crossing check)\n",
              "Interfaces:", onOff(m_useInterfaceCrossings));
  std::printf("    %-16s %s\n", "Path length:",
              onOff(m_computePathLength));
  std::cout << "    Drift lines:     "
            << (m_storeDriftLines ? "stored" : "end points only") << "\n";

  // A user handle can change the outcome of a collision, so say which ones
  // are installed rather than leaving that to the reader of the code.
  const std::pair<const char*, bool> handles[] = {
      {"step", bool(m_userHandleStep)},
      {"collision", bool(m_userHandleCollision)},
      {"attachment", bool(m_userHandleAttachment)},
      {"inelastic", bool(m_userHandleInelastic)},
      {"ionisation", bool(m_userHandleIonisation)},
      {"photon", bool(m_userHandlePhoton)},
      {"de-excitation", bool(m_userHandleDeexcitation)},
      {"boundary crossing", bool(m_userHandleBoundaryCrossing)},
      {"photon boundary crossing", bool(m_userHandlePhotonBoundaryCrossing)}};
  std::string installed;
  for (const auto& handle : handles) {
    if (!handle.second) continue;
    if (!installed.empty()) installed += ", ";
    installed += handle.first;
  }
  std::cout << "    User handles:    "
            << (installed.empty() ? "none" : installed) << "\n";

  std::cout << "    Threads:         " << m_nThreads << "\n";
  if (m_runMode == MPRunMode::GPUExclusive) {
    std::cout << "    Run mode:        GPU (device " << m_cudaDevice << ")\n";
  }
}

void AvalancheMicroscopic::SetSensor(Sensor* sensor) {
  if (!sensor) throw Exception("sensor can't be nullptr");
  m_sensor = sensor;
}

void AvalancheMicroscopic::EnablePlotting(ViewDrift* view, const size_t nColl) {
  if (!view) throw Exception("ViewDrift* is nullptr");
  m_viewer = view;
  m_nCollPlot = std::max(nColl, 1ul);
}

void AvalancheMicroscopic::EnableElectronEnergyHistogramming(TH1* histo) {
  if (!histo) throw Exception("TH1* is nullptr");
  m_histElectronEnergy = histo;
}

void AvalancheMicroscopic::EnableHoleEnergyHistogramming(TH1* histo) {
  if (!histo) throw Exception("TH1* is nullptr");
  m_histHoleEnergy = histo;
}

void AvalancheMicroscopic::SetDistanceHistogram(TH1* histo, const char opt) {
  if (!histo) throw Exception("TH1* is nullptr");
  m_histDistance = histo;

  if (opt == 'x' || opt == 'y' || opt == 'z' || opt == 'r') {
    m_distanceOption = opt;
  } else {
    std::cerr << m_className << "::SetDistanceHistogram:";
    std::cerr << "    Unknown option " << opt << ".\n";
    std::cerr << "    Valid options are x, y, z, r.\n";
    std::cerr << "    Using default value (r).\n";
    m_distanceOption = 'r';
  }

  if (m_distanceHistogramType.empty()) {
    std::cout << m_className << "::SetDistanceHistogram:\n";
    std::cout << "    Don't forget to call EnableDistanceHistogramming.\n";
  }
}

void AvalancheMicroscopic::EnableDistanceHistogramming(const int type) {
  // Check if this type of collision is already registered
  // for histogramming.
  const std::size_t nDistanceHistogramTypes = m_distanceHistogramType.size();
  if (nDistanceHistogramTypes > 0) {
    for (std::size_t i = 0; i < nDistanceHistogramTypes; ++i) {
      if (m_distanceHistogramType[i] != type) continue;
      std::cout << m_className << "::EnableDistanceHistogramming:\n";
      std::cout << "    Collision type " << type
                << " is already being histogrammed.\n";
      return;
    }
  }

  m_distanceHistogramType.push_back(type);
  std::cout << m_className << "::EnableDistanceHistogramming:\n";
  std::cout << "    Histogramming of collision type " << type << " enabled.\n";
  if (!m_histDistance) {
    std::cout << "    Don't forget to set the histogram.\n";
  }
}

void AvalancheMicroscopic::DisableDistanceHistogramming(const int type) {
  if (std::find(m_distanceHistogramType.begin(), m_distanceHistogramType.end(),
                type) == m_distanceHistogramType.end()) {
    std::cerr << m_className << "::DisableDistanceHistogramming:\n"
              << "    Collision type " << type << " is not histogrammed.\n";
    return;
  }

  m_distanceHistogramType.erase(
      std::remove(m_distanceHistogramType.begin(),
                  m_distanceHistogramType.end(), type),
      m_distanceHistogramType.end());
}

void AvalancheMicroscopic::DisableDistanceHistogramming() {
  m_histDistance = nullptr;
  m_distanceHistogramType.clear();
}

void AvalancheMicroscopic::EnableSecondaryEnergyHistogramming(TH1* histo) {
  if (!histo) throw Exception("TH1* is nullptr");
  m_histSecondary = histo;
}

void AvalancheMicroscopic::SetTimeWindow(const double t0, const double t1) {
  if (fabs(t1 - t0) < Small)
    throw Exception("Time interval must be greater than zero");
  m_tMin = std::min(t0, t1);
  m_tMax = std::max(t0, t1);
  m_hasTimeWindow = true;
}

void AvalancheMicroscopic::GetElectronEndpoint(const size_t i, double& x0,
                                               double& y0, double& z0,
                                               double& t0, double& e0,
                                               double& x1, double& y1,
                                               double& z1, double& t1,
                                               double& e1, int& status) const {
  if (i >= m_electrons.size()) {
    std::cerr << m_className << "::GetElectronEndpoint: Index out of range.\n";
    status = -3;
    return;
  }
  if (m_electrons[i].path.empty()) {
    std::cerr << m_className << "::GetElectronEndpoint: Empty drift line.\n";
    status = -3;
    return;
  }
  x0 = m_electrons[i].path[0].x;
  y0 = m_electrons[i].path[0].y;
  z0 = m_electrons[i].path[0].z;
  t0 = m_electrons[i].path[0].t;
  e0 = m_electrons[i].path[0].energy;
  x1 = m_electrons[i].path.back().x;
  y1 = m_electrons[i].path.back().y;
  z1 = m_electrons[i].path.back().z;
  t1 = m_electrons[i].path.back().t;
  e1 = m_electrons[i].path.back().energy;
  status = m_electrons[i].status;
}

void AvalancheMicroscopic::GetElectronEndpointGPU(
    const size_t i, double& x0, double& y0, double& z0, double& t0, double& e0,
    double& x1, double& y1, double& z1, double& t1, double& e1,
    int& status) const {
  if (i >= m_electrons_gpu.size()) throw Exception("Index out of range");
  if (m_electrons_gpu[i].path.empty()) {
    std::cerr << m_className << "::GetElectronEndpoint: Empty drift line.\n";
    status = -3;
  }

  x0 = m_electrons_gpu[i].path[0].x;
  y0 = m_electrons_gpu[i].path[0].y;
  z0 = m_electrons_gpu[i].path[0].z;
  t0 = m_electrons_gpu[i].path[0].t;
  e0 = m_electrons_gpu[i].path[0].energy;
  x1 = m_electrons_gpu[i].path.back().x;
  y1 = m_electrons_gpu[i].path.back().y;
  z1 = m_electrons_gpu[i].path.back().z;
  t1 = m_electrons_gpu[i].path.back().t;
  e1 = m_electrons_gpu[i].path.back().energy;
  status = m_electrons_gpu[i].status;
}

size_t AvalancheMicroscopic::GetNumberOfElectronDriftLinePoints(
    const size_t i) const {
  if (i >= m_electrons.size()) throw Exception("Index out of range");
  return m_electrons[i].path.size();
}

void AvalancheMicroscopic::GetElectronDriftLinePoint(double& x, double& y,
                                                     double& z, double& t,
                                                     const size_t ip,
                                                     const size_t ie) const {
  if (ie >= m_electrons.size()) throw Exception("Endpoint index out of range");
  if (ip >= m_electrons[ie].path.size())
    throw Exception("Drift line point index out of range");
  x = m_electrons[ie].path[ip].x;
  y = m_electrons[ie].path[ip].y;
  z = m_electrons[ie].path[ip].z;
  t = m_electrons[ie].path[ip].t;
}

void AvalancheMicroscopic::GetPhoton(const size_t i, double& e, double& x0,
                                     double& y0, double& z0, double& t0,
                                     double& x1, double& y1, double& z1,
                                     double& t1, int& status) const {
  if (i >= m_photons.size()) throw Exception("Index out of range");
  x0 = m_photons[i].x0;
  x1 = m_photons[i].x1;
  y0 = m_photons[i].y0;
  y1 = m_photons[i].y1;
  z0 = m_photons[i].z0;
  z1 = m_photons[i].z1;
  t0 = m_photons[i].t0;
  t1 = m_photons[i].t1;
  status = m_photons[i].status;
  e = m_photons[i].energy;
}

void AvalancheMicroscopic::SetUserHandleStep(
    std::function<void(double x, double y, double z, double t, double e,
                       double dx, double dy, double dz, bool hole, int band)>
        f) {
  if (!f) throw Exception("f is nullptr");
  m_userHandleStep = std::move(f);
}

void AvalancheMicroscopic::SetUserHandleCollision(
    std::function<void(double x, double y, double z, double t, int type,
                       int level, Medium* m, double e0, double e1, double dx0,
                       double dy0, double dz0, double dx1, double dy1,
                       double dz1)>
        f) {
  if (!f) throw Exception("f is nullptr");
  m_userHandleCollision = std::move(f);
}

void AvalancheMicroscopic::SetUserHandleAttachment(
    std::function<void(double x, double y, double z, double t, int type,
                       int level, Medium* m)>
        f) {
  if (!f) throw Exception("f is nullptr");
  m_userHandleAttachment = std::move(f);
}

void AvalancheMicroscopic::SetUserHandleInelastic(
    std::function<void(double x, double y, double z, double t, int type,
                       int level, Medium* m)>
        f) {
  if (!f) throw Exception("f is nullptr");
  m_userHandleInelastic = std::move(f);
}

void AvalancheMicroscopic::SetUserHandleIonisation(
    std::function<void(double x, double y, double z, double t, int type,
                       int level, Medium* m)>
        f) {
  if (!f) throw Exception("f is nullptr");
  m_userHandleIonisation = std::move(f);
}

void AvalancheMicroscopic::SetUserHandlePhoton(
    std::function<void(double x, double y, double z, double t, double e,
                       int type, int level, Medium* m, std::size_t w)>
        f) {
  if (!f) throw Exception("f is nullptr");
  m_userHandlePhoton = std::move(f);
}

void AvalancheMicroscopic::SetUserHandleBoundaryCrossing(
    std::function<void(Particle p, double x, double y, double z, double t,
                       double e, double dx, double dy, double dz,
                       std::size_t w, int status)>
        f) {
  if (!f) throw Exception("f is nullptr");
  m_userHandleBoundaryCrossing = std::move(f);
}

void AvalancheMicroscopic::SetUserHandleDeexcitation(
    std::function<void(double x, double y, double z, double t, int level,
                       Medium* m, double e,
                       std::vector<Medium::Secondary>& secondaries)>
        f) {
  if (!f) throw Exception("f is nullptr");
  m_userHandleDeexcitation = std::move(f);
}

void AvalancheMicroscopic::SetUserHandlePhotonBoundaryCrossing(
    std::function<void(double x, double y, double z, double t, double e,
                       double dx, double dy, double dz, int status,
                       std::vector<Medium::Secondary>& secondaries)>
        f) {
  if (!f) throw Exception("f is nullptr");
  m_userHandlePhotonBoundaryCrossing = std::move(f);
}

bool AvalancheMicroscopic::DriftElectron(const double x, const double y,
                                         const double z, const double t,
                                         const double e, const double dx,
                                         const double dy, const double dz,
                                         const size_t w) {
  std::vector<Seed> stack;
  Point p = MakePoint(x, y, z, t, e, dx, dy, dz, 0);
  stack.emplace_back(MakeSeed(std::move(p), Particle::Electron, w));
  return TransportElectrons(stack, false);
}

bool AvalancheMicroscopic::AvalancheElectron(const double x, const double y,
                                             const double z, const double t,
                                             const double e, const double dx,
                                             const double dy, const double dz,
                                             const size_t w) {
  std::vector<Seed> stack;
  Point p = MakePoint(x, y, z, t, e, dx, dy, dz, 0);
  stack.emplace_back(MakeSeed(std::move(p), Particle::Electron, w));
  return TransportElectrons(stack, true);
}

void AvalancheMicroscopic::AddElectron(const double x, const double y,
                                       const double z, const double t,
                                       const double e, const double dx,
                                       const double dy, const double dz,
                                       const size_t w) {
  Electron electron;
  electron.status = StatusAlive;
  electron.path.emplace_back(MakePoint(x, y, z, t, e, dx, dy, dz, 0));
  electron.weight = w;
  m_electrons.push_back(std::move(electron));
}

void AvalancheMicroscopic::ClearParticles() {
  m_nPenningGPU = 0;
  m_nElectronsGPU = m_nIonsGPU = 0;
  m_electrons_gpu.clear();
  m_electrons.clear();
  m_holes.clear();
  m_photons.clear();
  m_ions.clear();
  m_negativeIons.clear();
  m_nElectrons = m_nHoles = m_nIons = m_nNegativeIons = 0;
}

bool AvalancheMicroscopic::ResumeAvalanche() {
  std::vector<Seed> stack;
  for (const auto& p : m_electrons) {
    if (p.status == StatusAlive || p.status == StatusOutsideTimeWindow) {
      stack.emplace_back(MakeSeed(p.path.back(), Particle::Electron, p.weight));
    }
  }
  for (const auto& p : m_holes) {
    if (p.status == StatusAlive || p.status == StatusOutsideTimeWindow) {
      stack.emplace_back(MakeSeed(p.path.back(), Particle::Hole, p.weight));
    }
  }
  if (stack.empty()) {
  // Nothing to resume: say so and keep the results. Handing an empty
  // stack to the transport function would clear them (it resets the
  // lists at entry) and report success.
    std::cerr << m_className << "::ResumeAvalanche:\n    "
              << "No particle left to resume from. Add one (AddElectron) "
              << "or start a new avalanche.\n";
    return true;
  }
  return TransportElectrons(stack, true);
}

bool AvalancheMicroscopic::ResumeDrifting() {
  std::vector<Seed> stack;
  for (const auto& p : m_electrons) {
    if (p.status == StatusAlive || p.status == StatusOutsideTimeWindow) {
      stack.emplace_back(MakeSeed(p.path.back(), Particle::Electron, p.weight));
    }
  }
  for (const auto& p : m_holes) {
    if (p.status == StatusAlive || p.status == StatusOutsideTimeWindow) {
      stack.emplace_back(MakeSeed(p.path.back(), Particle::Hole, p.weight));
    }
  }
  if (stack.empty()) {
  // Nothing to resume: say so and keep the results. Handing an empty
  // stack to the transport function would clear them (it resets the
  // lists at entry) and report success.
    std::cerr << m_className << "::ResumeDrifting:\n    "
              << "No particle left to resume from. Add one (AddElectron) "
              << "or start a new drift line.\n";
    return true;
  }
  return TransportElectrons(stack, false);
}

bool AvalancheMicroscopic::TransportElectrons(std::vector<Seed>& stack,
                                              const bool aval) {
  // Make sure that the sensor is defined.
  if (!m_sensor) throw Exception("Sensor is not defined");
  m_nPenningGPU = 0;
  m_nElectronsGPU = m_nIonsGPU = 0;
  m_electrons_gpu.clear();
  // Clear the list of electrons, holes and photons.
  m_electrons.clear();
  m_holes.clear();
  m_photons.clear();
  m_ions.clear();
  m_negativeIons.clear();

  // Reset the particle counters.
  m_nElectrons = m_nHoles = m_nIons = m_nNegativeIons = 0;

  // Do we need to consider the magnetic field?
  const bool useBfield =
      m_useBfieldAuto ? m_sensor->HasMagneticField() : m_useBfield;

  // Do we need to compute the induced signal?
  const bool signal = m_doSignal && (m_sensor->GetNumberOfElectrodes() > 0);

  // Do we share the stack out over worker threads? Decided here, once per
  // event: the generation loop below calls the transport many times.
  bool useMT = m_nThreads > 1;
#if defined(_OPENMP)
  // Prevent thread oversubscription when called from within an active
  // OpenMP parallel region (e.g. a user-parallelised event loop). Our own
  // workers are std::async threads, which OpenMP knows nothing about, so
  // nesting the two would ask for nThreads x OMP_NUM_THREADS of them.
  if (useMT && omp_in_parallel()) {
    // Warn once per process, not once per object: the pattern this guards
    // against is a parallel event loop that constructs one of us per event.
    static std::atomic<bool> warned{false};
    if (!warned.exchange(true)) {
      std::cerr << m_className << "::TransportElectrons:\n    "
                << "Called from within an OpenMP parallel region; "
                << "running single-threaded to avoid oversubscription.\n    "
                << "(Warning issued once.)\n";
    }
    useMT = false;
  }
#endif
  bool sc = false;
  // Set if a seed could not be transported at all. The tracks that fail
  // during transport do not need a flag: they are in the results, with a
  // status that says so (see the end of this function).
  bool failedSeed = false;
  // Loop over the initial set of electrons/holes. A seed that cannot be
  // transported is recorded where it is and dropped from the stack, as
  // AvalancheMC does: the particle was part of the event, and the call
  // says so by returning false.
  std::vector<Seed> seeds;
  seeds.reserve(stack.size());
  for (auto& p : stack) {
    const double x0 = p.pt.x;
    const double y0 = p.pt.y;
    const double z0 = p.pt.z;
    Medium* medium = nullptr;
    int status = 0;
    std::string reason;
    // Make sure that the starting point is inside the active area.
    if (!m_sensor->IsInArea(x0, y0, z0)) {
      status = StatusLeftDriftArea;
      reason = "outside the active area";
    } else {
      // Make sure that the starting point is inside a "driftable"
      // microscopic medium.
      medium = m_sensor->GetMedium(x0, y0, z0);
      if (!medium || !medium->IsDriftable() || !medium->IsMicroscopic()) {
        status = StatusLeftDriftMedium;
        reason = "not in a medium that can be used for microscopic "
                 "tracking";
      } else if (!medium->Initialise()) {
        // Build the tables of the medium now, on this thread. They would
        // otherwise be built by whichever worker gets to the first
        // collision, while its peers are already reading them.
        status = StatusCalculationAbandoned;
        reason = "in a medium (" + medium->GetName() +
                 ") whose tables could not be built";
      }
    }
    if (status != 0) {
      std::cerr << m_className << "::TransportElectrons:\n    ("
                << x0 << ", " << y0 << ", " << z0 << ") is " << reason
                << "; this particle is not transported.\n";
      Electron particle;
      particle.status = status;
      particle.path.push_back(p.pt);
      particle.weight = p.w;
      if (p.type == Particle::Hole) {
        m_nHoles += p.w;
        m_holes.push_back(std::move(particle));
      } else {
        m_nElectrons += p.w;
        m_electrons.push_back(std::move(particle));
      }
      failedSeed = true;
      continue;
    }
    // Make sure the initial energy is positive.
    const double e0 = std::max(p.pt.energy, Small);

    if (medium->IsSemiconductor() && m_useBandStructure) {
      sc = true;
      if (p.pt.band < 0) {
        // Sample the initial momentum and band.
        medium->GetElectronMomentum(e0, p.pt.kx, p.pt.ky, p.pt.kz, p.pt.band);
      }
    } else {
      p.pt.band = 0;
      const double kmag = Mag(p.pt.kx, p.pt.ky, p.pt.kz);
      if (fabs(kmag) < Small) {
        // Direction has zero norm, draw a random direction.
        RndmDirection(p.pt.kx, p.pt.ky, p.pt.kz);
      } else {
        // Normalise the direction to 1.
        const double scale = 1. / kmag;
        p.pt.kx *= scale;
        p.pt.ky *= scale;
        p.pt.kz *= scale;
      }
    }
    seeds.push_back(std::move(p));
  }
  stack.swap(seeds);
  std::vector<Seed> newParticles;
  m_stats.gpu_stack_process_time.clear();
  m_stats.cpu_stack_process_time.clear();
  m_stats.gpu_stack_transport_time.clear();
  m_stats.cpu_stack_transport_time.clear();
  m_stats.stack_old_size.clear();
  m_stats.stack_new_size.clear();

  // GPUREMOVE: Note that the change below means that the transferred variables
  // (medium, id, etc.) are not updated within the transport loops so will have
  // to be recalculated more than normal. This will affect both CPU and GPU
  // versions.
  int loop_count = 0;

  if (m_runMode == MPRunMode::GPUExclusive) {
#ifdef USEGPU
    if (!m_gpuInterface) {
      m_gpuInterface = new AvalancheMicroscopicGPU;
      m_gpuInterface->SetCUDADevice(m_cudaDevice);
      m_gpuInterface->TransferClassInternalInfo(this);
    }
    m_gpuInterface->TransferStackFromCPUToGPU(stack);
#else
    std::cout << "ERROR: GPU use requested but Garfield has not been built "
                 "with GPU support"
              << std::endl;
    return false;
#endif
  }

  std::chrono::time_point<highres_clock_t> start;
  double process_time_cpu{0};
  double stack_time_cpu{0};
  double process_time_gpu{0};
  double stack_time_gpu{0};
  std::size_t num_curr_particles{0};
  std::size_t num_new_particles_gpu{0};
  std::size_t num_curr_particles_gpu{0};

  while ((m_maxNumShowerLoops == -1) || (loop_count < m_maxNumShowerLoops)) {
    if (m_showProgress) {
      std::cout
          << "--------------------------------------------------------------"
          << std::endl;
      std::cout << "Starting Shower iteration:         " << loop_count
                << std::endl;
    }

    // --------------------------------------------
    // Process and transport the particle stack depending on GPU config
    if (m_runMode == MPRunMode::Normal) {
      start = highres_clock_t::now();

      // this is all the processing of the particle stack that's needed
      if (loop_count) {
        if (!aval) break;
        stack.swap(newParticles);
      }

      if (stack.size() == 0) break;

      process_time_cpu =
          std::chrono::duration_cast<second_t>(highres_clock_t::now() - start)
              .count();
      start = highres_clock_t::now();

      num_curr_particles = stack.size();

      if (!transportParticleStack(aval, stack, newParticles, signal, useBfield,
                                  sc, useMT))
        return false;

      stack_time_cpu =
          std::chrono::duration_cast<second_t>(highres_clock_t::now() - start)
              .count();
    } else if (m_runMode == MPRunMode::GPUExclusive) {
#ifdef USEGPU
      start = highres_clock_t::now();

      if (m_gpuInterface->processParticleStack(num_curr_particles_gpu,
                                               num_new_particles_gpu) == 0) {
        break;
      }

      process_time_gpu =
          std::chrono::duration_cast<second_t>(highres_clock_t::now() - start)
              .count();
      start = highres_clock_t::now();

      // TODO: TN GPU: Fix arguments (medium, ID, useBandStructure, Flim, Finv
      // all set to constant values)
      if (!m_gpuInterface->transportParticleStack(aval, this, 0, 0, 0,
                                                  useBfield, sc))
        return false;

      stack_time_gpu =
          std::chrono::duration_cast<second_t>(highres_clock_t::now() - start)
              .count();
#endif
    }

    loop_count++;

    if (m_showProgress) {
      if (m_runMode == MPRunMode::Normal)
        std::cout << "    - Current particle stack size (CPU): "
                  << num_curr_particles << std::endl;
      if (m_runMode == MPRunMode::GPUExclusive)
        std::cout << "    - Current particle stack size (GPU): "
                  << num_curr_particles_gpu << std::endl;

      if (m_stats.cpu_stack_transport_time.size() > 0) {
        std::cout << "CPU Stats: Stk ("
                  << *(m_stats.cpu_stack_process_time.end() - 1) << "),  Tpt ("
                  << *(m_stats.cpu_stack_transport_time.end() - 1) << ")"
                  << std::endl;
      }
      if (m_stats.gpu_stack_transport_time.size() > 0) {
        std::cout << "GPU Stats: Stk ("
                  << *(m_stats.gpu_stack_process_time.end() - 1) << "),  Tpt ("
                  << *(m_stats.gpu_stack_transport_time.end() - 1) << ")"
                  << std::endl;
      }
      std::cout
          << "--------------------------------------------------------------"
          << std::endl;
    }

    // add to stats
    if (m_runMode == MPRunMode::GPUExclusive) {
      m_stats.stack_old_size.push_back(num_curr_particles_gpu);
      m_stats.stack_new_size.push_back(num_new_particles_gpu);
    } else {
      m_stats.stack_old_size.push_back(num_curr_particles);
      m_stats.stack_new_size.push_back(num_new_particles_gpu);
    }

    if (stack_time_cpu > 0) {
      m_stats.cpu_stack_transport_time.push_back(stack_time_cpu);
      m_stats.cpu_stack_process_time.push_back(process_time_cpu);
    }

    if (stack_time_gpu > 0) {
      m_stats.gpu_stack_transport_time.push_back(stack_time_gpu);
      m_stats.gpu_stack_process_time.push_back(process_time_gpu);
    }
  }

  // Multiprocessor clean up
  if (m_runMode == MPRunMode::GPUExclusive) {
#ifdef USEGPU
    // copy over stack if there's any to compare
    if (m_maxNumShowerLoops > -1) {
      m_gpuInterface->TransferStackFromGPUToCPU(m_stackStoreGPU, false);
      m_stackStoreCPU = stack;
    }

    // Copy endpoints over
    m_gpuInterface->TransferStackFromGPUToCPU(m_electrons_gpu, true);
    const auto& counts = *m_gpuInterface->counters;
    m_nPenningGPU = counts.penning;
    m_nIonsGPU = counts.ions;
    m_nElectronsGPU = static_cast<int>(m_gpuInterface->m_nElectrons) -
                      counts.attachments;
    m_sensor->TransferGPUElectrodeSignals(m_gpuInterface->m_sensor);
#endif
  }

  // Calculate the induced charge.
  if (m_doInducedCharge) {
    for (const auto& p : m_electrons) {
      m_sensor->AddInducedCharge(-1. * p.weight, p.path[0].x, p.path[0].y,
                                 p.path[0].z, p.path.back().x, p.path.back().y,
                                 p.path.back().z);
    }
    for (const auto& p : m_holes) {
      m_sensor->AddInducedCharge(+1. * p.weight, p.path[0].x, p.path[0].y,
                                 p.path[0].z, p.path.back().x, p.path.back().y,
                                 p.path.back().z);
    }
  }
  // Did every particle reach a physical end point? The ones that did not
  // are in the lists, so ask them rather than keeping a flag on the
  // object: that is one less piece of per-call state, and the same
  // question a caller can ask of the results.
  const auto failed = [](const std::vector<Electron>& particles) {
    return std::any_of(particles.cbegin(), particles.cend(),
                       [](const Electron& p) {
                         return TransportFailed(p.status);
                       });
  };
  return !(failedSeed || failed(m_electrons) || failed(m_holes));
}

bool AvalancheMicroscopic::transportParticleStack(
    const bool aval, std::vector<Seed>& stack, std::vector<Seed>& newParticles,
    const bool signal, const bool useBfield, const bool sc,
    const bool useMT) {
  newParticles.clear();

  if (useMT) {
    return transportParticleStackMT(aval, stack, newParticles, signal, useBfield,
                                  sc);
  }

  // Check that the number of threads is at least 1.
  if (m_nThreads == 0) m_nThreads = 1;
  return transportParticleStackST(aval, stack, newParticles, signal, useBfield,
                                  sc);
}


bool AvalancheMicroscopic::transportParticleStackST(
    const bool aval, std::vector<Seed>& stack, std::vector<Seed>& newParticles,
    const bool signal, const bool useBfield, const bool sc) {
  // Loop over the particles in the avalanche.
  for (const auto& seed : stack) {
    if (seed.type == Particle::Ion) {
      Ion ion;
      ion.path.emplace_back(seed.pt);
      ion.weight = seed.w;
      m_ions.push_back(std::move(ion));
      m_nIons += seed.w;
      continue;
    } else if (seed.type == Particle::NegativeIon) {
      Ion ion;
      ion.path.emplace_back(seed.pt);
      ion.weight = seed.w;
      m_negativeIons.push_back(std::move(ion));
      m_nNegativeIons += seed.w;
      continue;
    }
    if (aval && m_sizeCut > 0 && m_nElectrons >= (int)m_sizeCut) {
      newParticles.clear();
      break;
    }
    std::vector<Point> path;
    std::vector<double> ts;
    std::vector<std::array<double, 3> > xs;
    std::vector<Photon> photons;
    int status = 0;
    if (sc) {
      status = TransportElectronSc(seed, signal, ts, xs, path, newParticles,
                                   photons);
    } else if (useBfield) {
      status = TransportElectronBfield(seed, signal, ts, xs, path,
                                       newParticles, photons);
    } else {
      status = TransportElectron(seed, signal, ts, xs, path, newParticles,
                                 photons);
    }
    StorePhotons(photons);
    double pathLength = 0.;
    if (m_computePathLength && xs.size() > 1) {
      const size_t ns = xs.size();
      for (size_t i = 0; i < ns - 1; ++i) {
        pathLength += Mag(xs[i + 1][0] - xs[i][0], xs[i + 1][1] - xs[i][1],
                          xs[i + 1][2] - xs[i][2]);
      }
    }
    
    // Note that seed.type is either an electron or a hole here; passing it
    // on is what gives the line the colour of its species.
    if (m_viewer) m_viewer->AddDriftLinePath(seed.type, path, m_nCollPlot);

    // Keep only the end points of the trajectory, unless the full
    // drift line was requested.
    if (!m_storeDriftLines) path = {path.front(), path.back()};

    if (seed.type == Particle::Hole) {
      Electron hole;
      hole.status = status;
      hole.path = std::move(path);
      hole.weight = seed.w;
      hole.pathLength = pathLength;
      m_holes.push_back(std::move(hole));
      if (status != StatusAttached) m_nHoles += seed.w;
    } else {
      Electron electron;
      electron.status = status;
      electron.path = std::move(path);
      electron.weight = seed.w;
      electron.pathLength = pathLength;
      m_electrons.push_back(std::move(electron));
      if (status != StatusAttached) m_nElectrons += seed.w;
    }
    if (signal) {
      const double q = seed.type == Particle::Hole ? 1. : -1.;
      if (m_useWeightingPotential) {
        m_sensor->AddSignalWeightingPotential(q * seed.w, ts, xs);
      } else {
        m_sensor->AddSignalWeightingField(q * seed.w, ts, xs,
                                          m_integrateWeightingField);
      }
    }
  }
  return true;
}

bool AvalancheMicroscopic::transportParticleStackMT(
    const bool aval, std::vector<Seed>& stack, std::vector<Seed>& newParticles,
    const bool signal, const bool useBfield, const bool sc) {
  std::vector<std::atomic<bool>> threadDone(m_nThreads);
  std::vector<std::atomic<bool>> threadIdle(m_nThreads);
  std::mutex coutMutex;
  int gen = 0;

  auto printProgressBar = [&](const std::vector<std::atomic<bool>>& threadDoneI,
                              const std::vector<std::atomic<bool>>& threadIdleI,
                              const size_t particlesI) {
    std::cout << "\r" << m_className << "::TransportElectrons: "
              << "Generation " << std::setw(3) << gen << "  particles "
              << std::setw(6) << particlesI << "  [";
    for (unsigned int i = 0; i < m_nThreads; ++i) {
      if (threadIdleI[i]) {
        std::cout << "·";
      } else if (threadDoneI[i]) {
        std::cout << "█";
      } else {
        std::cout << "░";
      }
    }
    std::cout << "]" << std::flush;
  };

  while (!stack.empty()) {
    for (unsigned int t = 0; t < m_nThreads; ++t) {
      threadDone[t] = false;
      threadIdle[t] = false;
    }
    if (m_printProgressThread) printProgressBar(threadDone, threadIdle, stack.size());

    size_t n = stack.size();
    size_t chunk = (n + m_nThreads - 1) / m_nThreads;
    std::vector<std::future<void>> futures;
    // Thread-local containers
    struct alignas(64) WorkerResult {
      std::size_t nElectrons = 0, nHoles = 0, nIons = 0, nNegativeIons = 0;
      std::vector<Electron> electrons, holes;
      std::vector<Seed> secondaries;
      std::vector<Photon> photons;
      std::vector<Ion> ions, negativeIons;
    };
    std::vector<WorkerResult> results(m_nThreads);

    // Running number of electrons, shared by the workers. m_nElectrons is
    // only updated when the results of a generation are merged and is
    // therefore not usable for checking the avalanche size limit.
    std::atomic<int> nElectronsTot(m_nElectrons);
    // Flag telling the workers to stop (avalanche size limit reached).
    std::atomic<bool> stopped(false);

    for (unsigned int t = 0; t < m_nThreads; ++t) {
      size_t begin = t * chunk;
      size_t end = std::min(begin + chunk, n);
      if (begin >= end) {
        threadIdle[t] = true;
        threadDone[t] = true;
        continue;
      }
      // Reserve a random number stream for this worker. The stream numbers
      // are handed out here (and not in the worker itself) so that they do
      // not depend on the order in which the threads happen to start.
      const std::uint64_t stream = Random::NewStream();
      futures.emplace_back(std::async(std::launch::async, [&, begin, end, t,
                                                           stream]() {
        Random::UseStream(stream);
#if defined(_OPENMP)
        // Confine any OpenMP parallel region entered downstream by this
        // worker to a single thread to prevent thread oversubscription.
        // ComponentNeBem3d, for one, opens one per field evaluation.
        omp_set_num_threads(1);
#endif
        auto& res = results[t];
        for (size_t i = begin; i < end; ++i) {
          if (stopped.load(std::memory_order_relaxed)) break;
          const auto& seed = stack[i];

          // The ions are taken off the stack here (and not accounted for
          // when they are created), so that they are discarded together
          // with the electrons they were produced with if the avalanche is
          // truncated - as in the single-threaded version.
          if (seed.type == Particle::Ion) {
            Ion ion;
            ion.path.emplace_back(seed.pt);
            ion.weight = seed.w;
            res.ions.push_back(std::move(ion));
            res.nIons += seed.w;
            continue;
          } else if (seed.type == Particle::NegativeIon) {
            Ion ion;
            ion.path.emplace_back(seed.pt);
            ion.weight = seed.w;
            res.negativeIons.push_back(std::move(ion));
            res.nNegativeIons += seed.w;
            continue;
          }

          if(m_debug) {
            std::lock_guard<std::mutex> lock(coutMutex);
            std::cout << m_className << "::TransportElectrons:\n";
            std::cout << "    Processing particle " << i << " / " << n
                      << " in thread " << t << "\n";
            std::cout << "    Position: (" << seed.pt.x << ", " << seed.pt.y
                      << ", " << seed.pt.z << ") cm\n";
            std::cout << "    Time: " << seed.pt.t * 1e9 << " ns\n";
            std::cout << "    Energy: " << seed.pt.energy << " eV\n";
            std::cout << "    Type: "
                      << (seed.type == Particle::Electron ? "Electron"
                                                          : (seed.type == Particle::Hole ? "Hole" : "NegativeIon"))
                      << "\n";
          }
          std::vector<Point> path;
          std::vector<double> ts;
          std::vector<std::array<double, 3>> xs;
          int status = 0;
          if (sc) {
            status = TransportElectronSc(seed, signal, ts, xs, path,
                                         res.secondaries, res.photons);
          } else if (useBfield) {
            status = TransportElectronBfield(seed, signal, ts, xs, path,
                                             res.secondaries, res.photons);
          } else {
            status = TransportElectron(seed, signal, ts, xs, path,
                                       res.secondaries, res.photons);
          }
          double pathLength = 0.;
          if (m_computePathLength && xs.size() > 1) {
            const size_t ns = xs.size();
            for (size_t j = 0; j < ns - 1; ++j) {
              pathLength +=
                  Mag(xs[j + 1][0] - xs[j][0], xs[j + 1][1] - xs[j][1],
                      xs[j + 1][2] - xs[j][2]);
            }
          }
          if (signal) {
            const double q = seed.type == Particle::Hole ? 1. : -1.;
            if (m_useWeightingPotential) {
              m_sensor->AddSignalWeightingPotential(q * seed.w, ts, xs);
            } else {
              m_sensor->AddSignalWeightingField(q * seed.w, ts, xs,
                                                m_integrateWeightingField);
            }
          }

          // The drift lines are handed to the viewer when the generation is
          // merged, on the main thread; keep the full path until then.
          // Keep only the end points of the trajectory, unless the full
          // drift line was requested.
          if (!m_storeDriftLines && !m_viewer) {
            path = {path.front(), path.back()};
          }

          if (seed.type == Particle::Hole) {
            Electron hole;
            hole.status = status;
            hole.path = std::move(path);
            hole.weight = seed.w;
            hole.pathLength = pathLength;
            res.holes.push_back(std::move(hole));
            if (status != StatusAttached) res.nHoles += seed.w;
          } else {
            Electron electron;
            electron.status = status;
            electron.path = std::move(path);
            electron.weight = seed.w;
            electron.pathLength = pathLength;
            res.electrons.push_back(std::move(electron));
            if (status != StatusAttached) {
              res.nElectrons += seed.w;
              // Check the avalanche size limit. Note that the limit can be
              // exceeded by up to one particle per thread: a worker can only
              // stop in between two particles.
              const int nTot =
                  nElectronsTot.fetch_add(seed.w, std::memory_order_relaxed) +
                  int(seed.w);
              if (aval && m_sizeCut > 0 && nTot >= (int)m_sizeCut) {
                stopped.store(true, std::memory_order_relaxed);
              }
            }
          }
        }
        std::lock_guard<std::mutex> lock(coutMutex);
        threadDone[t] = true;
        if (m_printProgressThread)
          printProgressBar(threadDone, threadIdle, stack.size());
      }));
    }
    for (auto& fut : futures) fut.get();
    if (m_printProgressThread) std::cout << std::endl;

    // Merge thread-local results
    for (auto& res : results) {
      // Plot the drift lines of this worker before its results are moved
      // away. Doing it here rather than in the worker keeps the order of the
      // lines in the plot fixed and takes the viewer's mutex out of the
      // transport.
      if (m_viewer) {
        PlotDriftLines(Particle::Electron, res.electrons);
        PlotDriftLines(Particle::Hole, res.holes);
      }
      m_electrons.insert(m_electrons.end(),
                         std::make_move_iterator(res.electrons.begin()),
                         std::make_move_iterator(res.electrons.end()));
      m_holes.insert(m_holes.end(), std::make_move_iterator(res.holes.begin()),
                     std::make_move_iterator(res.holes.end()));
      m_ions.insert(m_ions.end(), std::make_move_iterator(res.ions.begin()),
                    std::make_move_iterator(res.ions.end()));
      m_negativeIons.insert(m_negativeIons.end(),
                            std::make_move_iterator(res.negativeIons.begin()),
                            std::make_move_iterator(res.negativeIons.end()));
      m_nElectrons += res.nElectrons;
      m_nHoles += res.nHoles;
      m_nIons += res.nIons;
      m_nNegativeIons += res.nNegativeIons;
      StorePhotons(res.photons);

      // All secondaries, including the ions, are put on the stack of the
      // next generation; they are accounted for when they are taken off it.
      for (auto& s : res.secondaries) {
        newParticles.push_back(std::move(s));
      }
    }
    if (stopped.load(std::memory_order_relaxed)) {
      // Avalanche size limit reached. Discard the particles that have not
      // been transported yet (as in the single-threaded version).
      newParticles.clear();
    }
    // If we are only drifting, the secondaries are not to be transported.
    // The single-threaded version transports the stack once and leaves this
    // decision to its caller; this function loops over the generations
    // itself, so it has to make it here.
    if (!aval) break;
    stack.swap(newParticles);
    newParticles.clear();
    ++gen;
  }
  return true;
}

int AvalancheMicroscopic::TransportElectron(
    const Seed& seed, const bool signal, std::vector<double>& ts,
    std::vector<std::array<double, 3>>& xs, std::vector<Point>& path,
    std::vector<Seed>& stack, std::vector<Photon>& photons) {
  double x = seed.pt.x;
  double y = seed.pt.y;
  double z = seed.pt.z;
  double t = seed.pt.t;
  double en = seed.pt.energy;
  int band = seed.pt.band;
  double kx = seed.pt.kx;
  double ky = seed.pt.ky;
  double kz = seed.pt.kz;
  const bool recordFullPath = m_storeDriftLines || m_viewer;
  // Check steps for crossings into non-active regions if the
  // component(s) can reconstruct the interfaces.
  const bool checkXings =
      m_useInterfaceCrossings && m_sensor->HasInterfaceCrossings();
  path.clear();
  path.push_back(seed.pt);
  ts.push_back(t);
  xs.push_back({x, y, z});

  // Numerical prefactors in equation of motion
  const double c1 = SpeedOfLight * sqrt(2. / ElectronMass);
  const double c2 = 0.25 * c1 * c1;

  // Get the local electric field and medium.
  double ex = 0., ey = 0., ez = 0.;
  Medium* medium = nullptr;
  int status = 0;
  m_sensor->ElectricField(x, y, z, ex, ey, ez, medium, status);
  // Sign change for electrons.
  const bool hole = (seed.type == Particle::Hole);
  if (!hole) {
    ex = -ex;
    ey = -ey;
    ez = -ez;
  }
  if (m_debug) {
    std::cout << "    Drift line starts at (" << x << ", " << y << ", " << z
              << ").\n"
              << "    Status: " << status << "\n";
    if (medium) std::cout << "    Medium: " << medium->GetName() << "\n";
  }

  if (status != 0 || !medium || !medium->IsDriftable() ||
      !medium->IsMicroscopic()) {
    if (m_debug) std::cout << "    Not in a valid medium.\n";
    return StatusLeftDriftMedium;
  }
  // Get the id number of the drift medium.
  auto mid = medium->GetId();
  // Get the null-collision rate.
  double fLim = medium->GetElectronNullCollisionRate(band);
  if (fLim <= 0.) {
    std::cerr << m_className
              << "::TransportElectron: Got null-collision rate <= 0.\n";
    return StatusCalculationAbandoned;
  }
  if (m_debug) std::cout << "    Null collision rate: " << fLim << "\n";
  double tLim = m_nullCollScale / fLim;

  std::vector<Medium::Secondary> secondaries;
  // Keep track of the previous coordinates for distance histogramming.
  double xLast = x;
  double yLast = y;
  double zLast = z;
  auto hEnergy = hole ? m_histHoleEnergy : m_histElectronEnergy;
  // Do we have call-back functions?
  const bool userHandles = m_userHandleCollision || m_userHandleIonisation ||
                           m_userHandleAttachment || m_userHandleInelastic;
  // Trace the electron/hole.
  while (1) {
    // Make sure the kinetic energy exceeds the transport cut.
    if (en < m_deltaCut) {
      if (m_debug) std::cout << "    Kinetic energy below transport cut.\n";
      status = StatusBelowTransportCut;
      break;
    }

    // Fill the energy distribution histogram.
    if (hEnergy) hEnergy->Fill(en);

    // Make sure the particle is within the specified time window.
    if (m_hasTimeWindow && (t < m_tMin || t > m_tMax)) {
      if (m_debug) std::cout << "    Outside the time window.\n";
      status = StatusOutsideTimeWindow;
      break;
    }

    if (medium->GetId() != mid) {
      // Medium has changed.
      if (!medium->IsMicroscopic()) {
        // Electron/hole has left the microscopic drift medium.
        if (m_debug) std::cout << "    Not in a microscopic medium.\n";
        status = StatusLeftDriftMedium;
        break;
      }
      mid = medium->GetId();
      // Update the null-collision rate.
      fLim = medium->GetElectronNullCollisionRate(band);
      if (fLim <= 0.) {
        std::cerr << m_className
                  << "::TransportElectron: Got null-collision rate <= 0.\n";
        status = StatusCalculationAbandoned;
        break;
      }
      if (m_debug) std::cout << "    Null collision rate: " << fLim << "\n";
      tLim = m_nullCollScale / fLim;
    }

    // Calculate the initial velocity vector.
    const double vmag = c1 * sqrt(en);
    double vx = vmag * kx;
    double vy = vmag * ky;
    double vz = vmag * kz;
    const double a1 = vx * ex + vy * ey + vz * ez;
    const double a2 = c2 * (ex * ex + ey * ey + ez * ez);

    if (m_userHandleStep) {
      m_userHandleStep(x, y, z, t, en, kx, ky, kz, hole, band);
    }

    // Variables for the RKN method.
    std::array<double, 3> r0 = {0., 0., 0.}, vr = {0., 0., 0.};
    std::vector<std::array<double, 3>> rknIntPoints = {};
    int nsteps = 2;

    // Energy after the step.
    double en1 = en;
    // Determine the timestep.
    double dt = 0.;
    bool isNullCollision = true;
    while (isNullCollision) {
      // Sample the flight time.
      const double r = RndmUniformPos();
      dt += -log(r) * tLim;
      // Calculate the energy after the proposed step.
      if (m_rknSteps) {
        if (m_debug) {
          std::cout << "\n=============================\n\n"
                    << "RKN: (x,y,z) = (" << x << ", " << y << ", " << z
                    << ")\n";
        }

        double h = dt / nsteps;
        nsteps = 0;
        double timeholder = 0.;
        bool loopholder = true;
        double ex0 = ex, ey0 = ey, ez0 = ez;
        r0[0] = x;
        r0[1] = y;
        r0[2] = z;
        vr[0] = vx;
        vr[1] = vy;
        vr[2] = vz;
        const double c3 = -2 * c2;
        std::array<double, 3> k1 = {c3 * ex0, c3 * ey0, c3 * ez0};
        rknIntPoints.clear();
        while (loopholder) {
          // Check if it is the last step of the time interval dt
          if (0 > dt - timeholder - h) {
            loopholder = false;
            h = dt - timeholder;
            if (m_debug) std::cout << "\n";
          }

          timeholder += h;
          if (m_debug) {
            std::cout << "RKN: Time keeper = " << timeholder << " of the " << dt
                      << " ns.\n";
          }
          const double h2 = h * h;
          Medium* med0 = nullptr;
          int stat0 = 0;
          m_sensor->ElectricField(r0[0] + h * vr[0] * 0.5 + 0.125 * h2 * k1[0],
                                  r0[1] + h * vr[1] * 0.5 + 0.125 * h2 * k1[1],
                                  r0[2] + h * vr[2] * 0.5 + 0.125 * h2 * k1[2],
                                  ex0, ey0, ez0, med0, stat0);

          std::array<double, 3> k2 = {c3 * ex0, c3 * ey0, c3 * ez0};  // k3 = k2
          m_sensor->ElectricField(r0[0] + h * vr[0] + h2 * k2[0] * 0.5,
                                  r0[1] + h * vr[1] + h2 * k2[1] * 0.5,
                                  r0[2] + h * vr[2] + h2 * k2[2] * 0.5, ex0,
                                  ey0, ez0, med0, stat0);
          std::array<double, 3> k4 = {c3 * ex0, c3 * ey0, c3 * ez0};

          // Check error tolerance
          const double steperror =
              h2 * (Mag(k1[0], k1[1], k1[2]) - 2 * Mag(k2[0], k2[1], k2[2]) +
                    Mag(k4[0], k4[1], k4[2]));

          if (m_debug) std::cout << "RKN: steperror = " << steperror << ".\n";

          if (std::abs(steperror) < 4 * m_rknsteperrortol) {
            for (int j = 0; j <= 2; j++) {
              r0[j] += h * vr[j] + (k1[j] + k2[j] + k2[j]) * h2 / 6.;
              vr[j] += (k1[j] + 4 * k2[j] + k4[j]) * h / 6.;
            }

            const double hholder = h;
            h *= pow((m_rknsteperrortol / std::abs(steperror)), 0.25);

            if ((0.25 * hholder <= h && 4 * hholder >= h) ||
                steperror < m_rknsteperrortol * 1.e-10 || h < m_rknMinh) {
              h = hholder;
            }

            // Final point of current stage is first point of the next
            k1.swap(k4);

            if (stat0 != 0) {
              if (m_debug) {
                std::cout << "RKN: Outside drift medium! Breaking loop.\n";
              }
              dt = timeholder + h;
              break;
            }

            // Plot intermediate points
            // if (m_viewer) rknIntPoints.push_back({r0[0], r0[1], r0[2]});
            nsteps++;

          } else {
            timeholder -= h;
            // Adjust step size
            h *= pow((m_rknsteperrortol / std::abs(steperror)), 0.25);
          }
          if (m_debug) std::cout << "RKN: h = " << h << "\n";
        }

        en1 = std::max(
            (vr[0] * vr[0] + vr[1] * vr[1] + vr[2] * vr[2]) / (c1 * c1), Small);
      } else {
        en1 = std::max(en + (a1 + a2 * dt) * dt, Small);
      }

      if (m_debug) {
        std::cout << "RKN: en1 = " << en1 << ","
                  << std::max(en + (a1 + a2 * dt) * dt, Small) << " eV.\n";
      }
      // Get the real collision rate at the updated energy.
      const double fReal = medium->GetElectronCollisionRate(en1, band);
      if (fReal <= 0.) {
        std::cerr << m_className << "::TransportElectron:\n"
                  << "    Got collision rate <= 0 at " << en1 << " eV (band "
                  << band << ").\n";
        Point p = MakePoint(x, y, z, t, en1, kx, ky, kz, band);
        path.push_back(p);
        return StatusCalculationAbandoned;
      }
      if (fReal > fLim) {
        // Real collision rate is higher than null-collision rate.
        dt += log(r) * tLim;
        // Increase the null collision rate and try again.
        std::cerr << m_className << "::TransportElectron: "
                  << "Increasing null-collision rate by 5%.\n";
        fLim *= 1.05;
        tLim = m_nullCollScale / fLim;
        continue;
      }
      // Check for real or null collision.
      if (RndmUniform() <= fReal * tLim) isNullCollision = false;
      if (m_useNullCollisionSteps) break;
    }

    double x1, y1, z1;
    double kx1, ky1, kz1;
    if (m_rknSteps) {
      // Update the direction.
      const double b1 = 1. / (c1 * sqrt(en1));

      kx1 = vr[0] * b1;
      ky1 = vr[1] * b1;
      kz1 = vr[2] * b1;

      vx = vr[0];
      vy = vr[1];
      vz = vr[2];

      // Update the step in coordinate space.
      x1 = r0[0];
      y1 = r0[1];
      z1 = r0[2];
    } else {
      // Calculate the direction at the instant before the collision.
      const double b1 = sqrt(en / en1);
      const double b2 = 0.5 * c1 * dt / sqrt(en1);
      kx1 = kx * b1 + ex * b2;
      ky1 = ky * b1 + ey * b2;
      kz1 = kz * b1 + ez * b2;

      // Calculate the step in coordinate space.
      const double b3 = dt * dt * c2;
      x1 = x + vx * dt + ex * b3;
      y1 = y + vy * dt + ey * b3;
      z1 = z + vz * dt + ez * b3;
    }
    double t1 = t + dt;

    // Get the electric field and medium at the proposed new position.
    m_sensor->ElectricField(x1, y1, z1, ex, ey, ez, medium, status);

    if (!hole) {
      ex = -ex;
      ey = -ey;
      ez = -ez;
    }

    double xc = x, yc = y, zc = z, rc = 0.;
    // Is the particle still inside a drift medium/the drift area?
    if (status != 0) {
      // Try to terminate the drift line close to the boundary (endpoint
      // outside the drift medium/drift area) using iterative bisection.
      Terminate(x, y, z, t, x1, y1, z1, t1);
      if (m_debug) std::cout << "    Left the drift medium.\n";
      status = StatusLeftDriftMedium;
    } else if (!m_sensor->IsInArea(x1, y1, z1)) {
      Terminate(x, y, z, t, x1, y1, z1, t1);
      if (m_debug) std::cout << "    Left the drift area.\n";
      status = StatusLeftDriftArea;
    } else if (m_sensor->CrossedWire(x, y, z, x1, y1, z1, xc, yc, zc, false,
                                     rc)) {
      t1 = t + dt * Mag(xc - x, yc - y, zc - z) / Mag(x1 - x, y1 - y, z1 - z);
      x1 = xc;
      y1 = yc;
      z1 = zc;
      if (m_debug) std::cout << "    Hit a wire.\n";
      status = StatusLeftDriftMedium;
    } else if (m_sensor->CrossedPlane(x, y, z, x1, y1, z1, xc, yc, zc)) {
      t1 = t + dt * Mag(xc - x, yc - y, zc - z) / Mag(x1 - x, y1 - y, z1 - z);
      x1 = xc;
      y1 = yc;
      z1 = zc;
      if (m_debug) std::cout << "    Hit a plane.\n";
      status = StatusHitPlane;
    } else if (checkXings && m_sensor->CrossedInterface(x, y, z, x1, y1, z1,
                                                        xc, yc, zc)) {
      t1 = t + dt * Mag(xc - x, yc - y, zc - z) / Mag(x1 - x, y1 - y, z1 - z);
      x1 = xc;
      y1 = yc;
      z1 = zc;
      if (m_debug) std::cout << "    Crossed an interface.\n";
      status = StatusLeftDriftMedium;
    }

    if (signal || m_computePathLength) {
      ts.push_back(t1);
      xs.push_back({x1, y1, z1});
    }
    // Update the coordinates.
    x = x1;
    y = y1;
    z = z1;
    t = t1;

    if (status != 0) {
      en = en1;
      kx = kx1;
      ky = ky1;
      kz = kz1;
      break;
    }

    if (isNullCollision) {
      en = en1;
      kx = kx1;
      ky = ky1;
      kz = kz1;
      continue;
    }

    // Get the collision type and parameters.
    int cstype = 0;
    int level = 0;
    secondaries.clear();
    medium->ElectronCollision(en1, cstype, level, en, kx1, ky1, kz1,
                              secondaries, band);
    if (m_debug) std::cout << "    Collision type " << cstype << ".\n";
    // If activated, histogram the distance with respect to the
    // last collision.
    if (m_histDistance) {
      FillDistanceHistogram(cstype, x, y, z, xLast, yLast, zLast);
    }

    if (userHandles) {
      CallUserHandles(cstype, x, y, z, t, level, medium, en1, en, kx, ky, kz,
                      kx1, ky1, kz1);
    }

    if (cstype == ElectronCollisionTypeIonisation) {
      // Loop over the particles produced in the ionising collision.
      for (const auto& secondary : secondaries) {
        const double esec = secondary.type == Particle::Ion
                                ? 0.
                                : std::max(secondary.energy, Small);
        // Add the secondary to the stack.
        stack.emplace_back(
            MakeSeed(MakePoint(x, y, z, t, esec), secondary.type, seed.w));
        if (secondary.type == Particle::Electron) {
          if (m_histSecondary) m_histSecondary->Fill(esec);
        }
      }
    } else if (cstype == ElectronCollisionTypeAttachment) {
      // Attachment.
      Point p = MakePoint(x, y, z, t, en, kx1, ky1, kz1, band);
      p.cstype = cstype;
      path.emplace_back(p);
      stack.emplace_back(MakeSeed(MakePoint(x, y, z, t, 0.), Particle::NegativeIon, seed.w));
      return StatusAttached;
    } else if (cstype == ElectronCollisionTypeExcitation) {
      if (m_userHandleDeexcitation) {
        m_userHandleDeexcitation(x, y, z, t, level, medium, en1 - en,
                                 secondaries);
      }
      // Loop over the particles produced in the deexcitation cascade.
      for (const auto& sec : secondaries) {
        if (sec.type == Particle::Electron) {
          // Penning ionisation.
          CreatePenningElectron(x, y, z, t, seed.w, sec.distance, sec.time,
                                sec.energy, level, stack);
        } else if (sec.type == Particle::Photon && m_usePhotons &&
                   sec.energy > m_gammaCut) {
          // Radiative de-excitation
          TransportPhoton(x, y, z, t + sec.time, sec.energy, seed.w, stack,
                          photons);
        }
      }
    }

    // Update the direction vector.
    kx = kx1;
    ky = ky1;
    kz = kz1;

    // Normalise the direction vector.
    Normalise(kx, ky, kz);

    // Always record every step in fullPath
    if (recordFullPath) {
      Point p = MakePoint(x, y, z, t, en, kx, ky, kz, band);
      p.cstype = cstype;
      path.emplace_back(p);
    }
  }

  if (!recordFullPath) {
    path.emplace_back(MakePoint(x, y, z, t, en, kx, ky, kz, band));
  }

  if (m_debug) {
    std::cout << "    Drift line stops at (" << x << ", " << y << ", " << z
              << ").\n";
  }
  if (m_userHandleBoundaryCrossing &&
      (status == StatusLeftDriftMedium || status == StatusLeftDriftArea ||
       status == StatusHitPlane)) {
    m_userHandleBoundaryCrossing(seed.type, x, y, z, t, en, kx, ky, kz, seed.w,
                                 status);
  }
  return status;
}

int AvalancheMicroscopic::TransportElectronBfield(
    const Seed& seed, const bool signal, std::vector<double>& ts,
    std::vector<std::array<double, 3>>& xs, std::vector<Point>& path,
    std::vector<Seed>& stack, std::vector<Photon>& photons) {
  double x = seed.pt.x;
  double y = seed.pt.y;
  double z = seed.pt.z;
  double t = seed.pt.t;
  double en = seed.pt.energy;
  int band = seed.pt.band;
  double kx = seed.pt.kx;
  double ky = seed.pt.ky;
  double kz = seed.pt.kz;
  const bool recordFullPath = m_storeDriftLines || m_viewer;
  // Check steps for crossings into non-active regions if the
  // component(s) can reconstruct the interfaces.
  const bool checkXings =
      m_useInterfaceCrossings && m_sensor->HasInterfaceCrossings();
  path.clear();
  path.push_back(seed.pt);
  ts.push_back(t);
  xs.push_back({x, y, z});

  // Numerical prefactors in equation of motion
  const double c1 = SpeedOfLight * sqrt(2. / ElectronMass);
  const double c2 = 0.25 * c1 * c1;

  // Get the local electric field and medium.
  double ex = 0., ey = 0., ez = 0.;
  Medium* medium = nullptr;
  int status = 0;
  m_sensor->ElectricField(x, y, z, ex, ey, ez, medium, status);
  // Sign change for electrons.
  const bool hole = (seed.type == Particle::Hole);
  if (!hole) {
    ex = -ex;
    ey = -ey;
    ez = -ez;
  }
  if (m_debug) {
    std::cout << "    Drift line starts at (" << x << ", " << y << ", " << z
              << ").\n"
              << "    Status: " << status << "\n";
    if (medium) std::cout << "    Medium: " << medium->GetName() << "\n";
  }

  if (status != 0 || !medium || !medium->IsDriftable() ||
      !medium->IsMicroscopic()) {
    if (m_debug) std::cout << "    Not in a valid medium.\n";
    return StatusLeftDriftMedium;
  }
  // Get the id number of the drift medium.
  auto mid = medium->GetId();
  // Get the null-collision rate.
  double fLim = medium->GetElectronNullCollisionRate(band);
  if (fLim <= 0.) {
    std::cerr << m_className
              << "::TransportElectron: Got null-collision rate <= 0.\n";
    return StatusCalculationAbandoned;
  }
  double tLim = m_nullCollScale / fLim;

  std::array<std::array<double, 3>, 3> rot;
  // Get the local magnetic field.
  double bx = 0., by = 0., bz = 0.;
  int st = 0;
  m_sensor->MagneticField(x, y, z, bx, by, bz, st);
  const double scale = hole ? Tesla2Internal : -Tesla2Internal;
  bx *= scale;
  by *= scale;
  bz *= scale;
  double bmag = Mag(bx, by, bz);
  // Calculate the rotation matrix to a local coordinate system
  // with B along x and E in the x-z plane.
  RotationMatrix(bx, by, bz, bmag, ex, ey, ez, rot);
  // Calculate the cyclotron frequency.
  double omega = OmegaCyclotronOverB * bmag;
  // Calculate the electric field in the local frame.
  ToLocal(rot, ex, ey, ez, ex, ey, ez);
  // Ratio of transverse electric field component and magnetic field.
  double ezovb = bmag > Small ? ez / bmag : 0.;

  std::vector<Medium::Secondary> secondaries;
  // Keep track of the previous coordinates for distance histogramming.
  double xLast = x;
  double yLast = y;
  double zLast = z;
  auto hEnergy = hole ? m_histHoleEnergy : m_histElectronEnergy;
  // Do we have call-back functions?
  const bool userHandles = m_userHandleCollision || m_userHandleIonisation ||
                           m_userHandleAttachment || m_userHandleInelastic;
  // Trace the electron/hole.
  while (1) {
    // Make sure the kinetic energy exceeds the transport cut.
    if (en < m_deltaCut) {
      if (m_debug) std::cout << "    Kinetic energy below transport cut.\n";
      status = StatusBelowTransportCut;
      break;
    }

    // Fill the energy distribution histogram.
    if (hEnergy) hEnergy->Fill(en);

    // Make sure the particle is within the specified time window.
    if (m_hasTimeWindow && (t < m_tMin || t > m_tMax)) {
      if (m_debug) std::cout << "    Outside the time window.\n";
      status = StatusOutsideTimeWindow;
      break;
    }

    if (medium->GetId() != mid) {
      // Medium has changed.
      if (!medium->IsMicroscopic()) {
        // Electron/hole has left the microscopic drift medium.
        if (m_debug) std::cout << "    Not in a microscopic medium.\n";
        status = StatusLeftDriftMedium;
        break;
      }
      mid = medium->GetId();
      // Update the null-collision rate.
      fLim = medium->GetElectronNullCollisionRate(band);
      if (fLim <= 0.) {
        std::cerr << m_className
                  << "::TransportElectron: Got null-collision rate <= 0.\n";
        status = StatusCalculationAbandoned;
        break;
      }
      tLim = m_nullCollScale / fLim;
    }

    // Calculate the initial velocity vector in the local frame.
    const double vmag = c1 * sqrt(en);
    double vx = 0., vy = 0., vz = 0.;
    ToLocal(rot, vmag * kx, vmag * ky, vmag * kz, vx, vy, vz);
    double a1 = vx * ex;
    double a2 = c2 * ex * ex;
    if (omega > Small) {
      vy -= ezovb;
    } else {
      a1 += vz * ez;
      a2 += c2 * ez * ez;
    }

    if (m_userHandleStep) {
      m_userHandleStep(x, y, z, t, en, kx, ky, kz, hole, band);
    }

    // Energy after the step.
    double en1 = en;
    // Determine the timestep.
    double dt = 0.;
    // Parameters for B-field stepping.
    double cphi = 1., sphi = 0.;
    double a3 = 0., a4 = 0.;
    bool isNullCollision = true;
    while (isNullCollision) {
      // Sample the flight time.
      const double r = RndmUniformPos();
      dt += -log(r) * tLim;
      // Calculate the energy after the proposed step.
      en1 = en + (a1 + a2 * dt) * dt;
      if (omega > Small) {
        const double phi = omega * dt;
        cphi = cos(phi);
        sphi = sin(phi);
        a3 = sphi / omega;
        a4 = (1. - cphi) / omega;
        en1 += ez * (vz * a3 - vy * a4);
      }
      en1 = std::max(en1, Small);
      // Get the real collision rate at the updated energy.
      const double fReal = medium->GetElectronCollisionRate(en1, band);
      if (fReal <= 0.) {
        std::cerr << m_className << "::TransportElectron:\n"
                  << "    Got collision rate <= 0 at " << en1 << " eV (band "
                  << band << ").\n";
        path.emplace_back(MakePoint(x, y, z, t, en1, kx, ky, kz, band));
        return StatusCalculationAbandoned;
      }
      if (fReal > fLim) {
        // Real collision rate is higher than null-collision rate.
        dt += log(r) * tLim;
        // Increase the null collision rate and try again.
        std::cerr << m_className << "::TransportElectron: "
                  << "Increasing null-collision rate by 5%.\n";
        fLim *= 1.05;
        tLim = m_nullCollScale / fLim;
        continue;
      }
      // Check for real or null collision.
      if (RndmUniform() <= fReal * tLim) isNullCollision = false;
      if (m_useNullCollisionSteps) break;
    }

    // Calculate the direction at the instant before the collision
    // and the proposed new position.
    double kx1 = 0., ky1 = 0., kz1 = 0.;
    double dx = 0., dy = 0., dz = 0.;
    // Calculate the new velocity.
    double vx1 = vx + 2. * c2 * ex * dt;
    double vy1 = vy * cphi + vz * sphi + ezovb;
    double vz1 = vz * cphi - vy * sphi;
    if (omega < Small) vz1 += 2. * c2 * ez * dt;
    // Rotate back to the global frame and normalise.
    ToGlobal(rot, vx1, vy1, vz1, kx1, ky1, kz1);
    Normalise(kx1, ky1, kz1);
    // Calculate the step in coordinate space.
    dx = vx * dt + c2 * ex * dt * dt;
    if (omega > Small) {
      dy = vy * a3 + vz * a4 + ezovb * dt;
      dz = vz * a3 - vy * a4;
    } else {
      dy = vy * dt;
      dz = vz * dt + c2 * ez * dt * dt;
    }
    // Rotate back to the global frame.
    ToGlobal(rot, dx, dy, dz, dx, dy, dz);

    double x1 = x + dx;
    double y1 = y + dy;
    double z1 = z + dz;
    double t1 = t + dt;
    // Get the electric field and medium at the proposed new position.
    m_sensor->ElectricField(x1, y1, z1, ex, ey, ez, medium, status);
    if (!hole) {
      ex = -ex;
      ey = -ey;
      ez = -ez;
    }

    double xc = x, yc = y, zc = z, rc = 0.;
    // Is the particle still inside a drift medium/the drift area?
    if (status != 0) {
      // Try to terminate the drift line close to the boundary (endpoint
      // outside the drift medium/drift area) using iterative bisection.
      Terminate(x, y, z, t, x1, y1, z1, t1);
      if (m_debug) std::cout << "    Left the drift medium.\n";
      status = StatusLeftDriftMedium;
    } else if (!m_sensor->IsInArea(x1, y1, z1)) {
      Terminate(x, y, z, t, x1, y1, z1, t1);
      if (m_debug) std::cout << "    Left the drift area.\n";
      status = StatusLeftDriftArea;
    } else if (m_sensor->CrossedWire(x, y, z, x1, y1, z1, xc, yc, zc, false,
                                     rc)) {
      t1 = t + dt * Mag(xc - x, yc - y, zc - z) / Mag(dx, dy, dz);
      x1 = xc;
      y1 = yc;
      z1 = zc;
      if (m_debug) std::cout << "    Hit a wire.\n";
      status = StatusLeftDriftMedium;
    } else if (m_sensor->CrossedPlane(x, y, z, x1, y1, z1, xc, yc, zc)) {
      t1 = t + dt * Mag(xc - x, yc - y, zc - z) / Mag(dx, dy, dz);
      x1 = xc;
      y1 = yc;
      z1 = zc;
      if (m_debug) std::cout << "    Hit a plane.\n";
      status = StatusHitPlane;
    } else if (checkXings && m_sensor->CrossedInterface(x, y, z, x1, y1, z1,
                                                        xc, yc, zc)) {
      t1 = t + dt * Mag(xc - x, yc - y, zc - z) / Mag(dx, dy, dz);
      x1 = xc;
      y1 = yc;
      z1 = zc;
      if (m_debug) std::cout << "    Crossed an interface.\n";
      status = StatusLeftDriftMedium;
    }

    if (signal || m_computePathLength) {
      ts.push_back(t1);
      xs.push_back({x1, y1, z1});
    }
    // Update the coordinates.
    x = x1;
    y = y1;
    z = z1;
    t = t1;

    if (status != 0) {
      en = en1;
      kx = kx1;
      ky = ky1;
      kz = kz1;
      break;
    }

    // Get the magnetic field at the new location.
    m_sensor->MagneticField(x, y, z, bx, by, bz, st);
    bx *= scale;
    by *= scale;
    bz *= scale;
    bmag = Mag(bx, by, bz);
    // Update the rotation matrix.
    RotationMatrix(bx, by, bz, bmag, ex, ey, ez, rot);
    omega = OmegaCyclotronOverB * bmag;
    // Calculate the electric field in the local frame.
    ToLocal(rot, ex, ey, ez, ex, ey, ez);
    ezovb = bmag > Small ? ez / bmag : 0.;

    if (isNullCollision) {
      en = en1;
      kx = kx1;
      ky = ky1;
      kz = kz1;
      continue;
    }

    // Get the collision type and parameters.
    int cstype = 0;
    int level = 0;
    secondaries.clear();
    medium->ElectronCollision(en1, cstype, level, en, kx1, ky1, kz1,
                              secondaries, band);

    if (m_debug) std::cout << "    Collision type " << cstype << ".\n";
    // If activated, histogram the distance with respect to the
    // last collision.
    if (m_histDistance) {
      FillDistanceHistogram(cstype, x, y, z, xLast, yLast, zLast);
    }

    if (userHandles) {
      CallUserHandles(cstype, x, y, z, t, level, medium, en1, en, kx, ky, kz,
                      kx1, ky1, kz1);
    }

    if (cstype == ElectronCollisionTypeIonisation) {
      // Ionising collision
      for (const auto& secondary : secondaries) {
        const double esec = secondary.type == Particle::Ion
                                ? 0.
                                : std::max(secondary.energy, Small);
        // Add the secondary to the stack.
        stack.emplace_back(
            MakeSeed(MakePoint(x, y, z, t, esec), secondary.type, seed.w));
        if (secondary.type == Particle::Electron) {
          if (m_histSecondary) m_histSecondary->Fill(esec);
        }
      }
    } else if (cstype == ElectronCollisionTypeAttachment) {
      Point p = MakePoint(x, y, z, t, en, kx1, ky1, kz1, band);
      p.cstype = cstype;
      path.emplace_back(p);
      stack.emplace_back(MakeSeed(MakePoint(x, y, z, t, 0.), Particle::NegativeIon, seed.w));
      return StatusAttached;
    } else if (cstype == ElectronCollisionTypeExcitation) {
      if (m_userHandleDeexcitation) {
        m_userHandleDeexcitation(x, y, z, t, level, medium, en1 - en,
                                 secondaries);
      }
      // Loop over the particles produced in the deexcitation cascade.
      for (const auto& sec : secondaries) {
        if (sec.type == Particle::Electron) {
          // Penning ionisation.
          CreatePenningElectron(x, y, z, t, seed.w, sec.distance, sec.time,
                                sec.energy, level, stack);
        } else if (sec.type == Particle::Photon && m_usePhotons &&
                   sec.energy > m_gammaCut) {
          // Radiative de-excitation
          TransportPhoton(x, y, z, t + sec.time, sec.energy, seed.w, stack,
                          photons);
        }
      }
    }

    // Update the direction vector.
    kx = kx1;
    ky = ky1;
    kz = kz1;

    // Normalise the direction vector.
    Normalise(kx, ky, kz);

    if (recordFullPath) {
      Point p = MakePoint(x, y, z, t, en, kx, ky, kz, band);
      p.cstype = cstype;
      path.emplace_back(p);
    }
  }

  if (!recordFullPath) {
    path.emplace_back(MakePoint(x, y, z, t, en, kx, ky, kz, band));
  }
  if (m_debug) {
    std::cout << "    Drift line stops at (" << x << ", " << y << ", " << z
              << ").\n";
  }
  if (m_userHandleBoundaryCrossing &&
      (status == StatusLeftDriftMedium || status == StatusLeftDriftArea ||
       status == StatusHitPlane)) {
    m_userHandleBoundaryCrossing(seed.type, x, y, z, t, en, kx, ky, kz, seed.w,
                                 status);
  }
  return status;
}

int AvalancheMicroscopic::TransportElectronSc(
    const Seed& seed, const bool signal, std::vector<double>& ts,
    std::vector<std::array<double, 3>>& xs, std::vector<Point>& path,
    std::vector<Seed>& stack, std::vector<Photon>& photons) {
  // Check steps for crossings into non-active regions if the
  // component(s) can reconstruct the interfaces.
  const bool checkXings =
      m_useInterfaceCrossings && m_sensor->HasInterfaceCrossings();
  double x = seed.pt.x;
  double y = seed.pt.y;
  double z = seed.pt.z;
  double t = seed.pt.t;
  double en = seed.pt.energy;
  int band = seed.pt.band;
  double kx = seed.pt.kx;
  double ky = seed.pt.ky;
  double kz = seed.pt.kz;
  path.push_back(seed.pt);
  ts.push_back(t);
  xs.push_back({x, y, z});
  // The path is handed to the viewer as a whole once the drift line is
  // finished (by the caller), so it has to be recorded for plotting too.
  const bool recordFullPath = m_storeDriftLines || m_viewer;

  // Get the local electric field and medium.
  double ex = 0., ey = 0., ez = 0.;
  Medium* medium = nullptr;
  int status = 0;
  m_sensor->ElectricField(x, y, z, ex, ey, ez, medium, status);
  // Sign change for electrons.
  const bool hole = (seed.type == Particle::Hole);
  if (!hole) {
    ex = -ex;
    ey = -ey;
    ez = -ez;
  }
  if (m_debug) {
    std::cout << "    Drift line starts at (" << x << ", " << y << ", " << z
              << ").\n"
              << "    Status: " << status << "\n";
    if (medium) std::cout << "    Medium: " << medium->GetName() << "\n";
  }

  if (status != 0 || !medium || !medium->IsDriftable() ||
      !medium->IsMicroscopic()) {
    if (m_debug) std::cout << "    Not in a valid medium.\n";
    return StatusLeftDriftMedium;
  }
  // Get the id number of the drift medium.
  auto mid = medium->GetId();
  // Get the null-collision rate.
  double fLim = medium->GetElectronNullCollisionRate(band);
  if (fLim <= 0.) {
    std::cerr << m_className
              << "::TransportElectron: Got null-collision rate <= 0.\n";
    return StatusCalculationAbandoned;
  }
  double tLim = m_nullCollScale / fLim;

  std::vector<Medium::Secondary> secondaries;
  // Keep track of the previous coordinates for distance histogramming.
  double xLast = x;
  double yLast = y;
  double zLast = z;
  auto hEnergy = hole ? m_histHoleEnergy : m_histElectronEnergy;
  // Do we have call-back functions?
  const bool userHandles = m_userHandleCollision || m_userHandleIonisation ||
                           m_userHandleAttachment || m_userHandleInelastic;
  // Trace the electron/hole.
  size_t nColl = 0;
  while (1) {
    // Make sure the kinetic energy exceeds the transport cut.
    if (en < m_deltaCut) {
      if (m_debug) std::cout << "    Kinetic energy below transport cut.\n";
      status = StatusBelowTransportCut;
      break;
    }

    // Fill the energy distribution histogram.
    if (hEnergy) hEnergy->Fill(en);

    // Make sure the particle is within the specified time window.
    if (m_hasTimeWindow && (t < m_tMin || t > m_tMax)) {
      if (m_debug) std::cout << "    Outside the time window.\n";
      status = StatusOutsideTimeWindow;
      break;
    }

    if (medium->GetId() != mid) {
      // Medium has changed.
      if (!medium->IsMicroscopic()) {
        // Electron/hole has left the microscopic drift medium.
        if (m_debug) std::cout << "    Not in a microscopic medium.\n";
        status = StatusLeftDriftMedium;
        break;
      }
      mid = medium->GetId();
      // TODO!
      // sc = (medium->IsSemiconductor() && m_useBandStructure);
      // Update the null-collision rate.
      fLim = medium->GetElectronNullCollisionRate(band);
      if (fLim <= 0.) {
        std::cerr << m_className
                  << "::TransportElectron: Got null-collision rate <= 0.\n";
        status = StatusCalculationAbandoned;
        break;
      }
      tLim = m_nullCollScale / fLim;
    }

    // Initial velocity.
    double vx = 0., vy = 0., vz = 0.;
    en = medium->GetElectronEnergy(kx, ky, kz, vx, vy, vz, band);

    if (m_userHandleStep) {
      m_userHandleStep(x, y, z, t, en, kx, ky, kz, hole, band);
    }

    // Energy after the step.
    double en1 = en;
    // Determine the timestep.
    double dt = 0.;
    bool isNullCollision = true;
    while (isNullCollision) {
      // Sample the flight time.
      const double r = RndmUniformPos();
      dt += -log(r) * tLim;
      // Calculate the energy after the proposed step.
      const double cdt = dt * SpeedOfLight;
      const double kx1 = kx + ex * cdt;
      const double ky1 = ky + ey * cdt;
      const double kz1 = kz + ez * cdt;
      double vx1 = 0., vy1 = 0., vz1 = 0.;
      en1 = medium->GetElectronEnergy(kx1, ky1, kz1, vx1, vy1, vz1, band);
      en1 = std::max(en1, Small);
      // Get the real collision rate at the updated energy.
      const double fReal = medium->GetElectronCollisionRate(en1, band);
      if (fReal <= 0.) {
        std::cerr << m_className << "::TransportElectron:\n"
                  << "    Got collision rate <= 0 at " << en1 << " eV (band "
                  << band << ").\n";
        path.emplace_back(MakePoint(x, y, z, t, en1, kx, ky, kz, band));
        return StatusCalculationAbandoned;
      }
      if (fReal > fLim) {
        // Real collision rate is higher than null-collision rate.
        dt += log(r) * tLim;
        // Increase the null collision rate and try again.
        std::cerr << m_className << "::TransportElectron: "
                  << "Increasing null-collision rate by 5% (band " << band
                  << ").\n";
        fLim *= 1.05;
        tLim = m_nullCollScale / fLim;
        continue;
      }
      // Check for real or null collision.
      if (RndmUniform() <= fReal * tLim) isNullCollision = false;
      if (m_useNullCollisionSteps) break;
    }

    // Increase the collision counters.
    ++nColl;

    // Calculate the direction at the instant before the collision
    // and the proposed new position.
    double kx1 = 0., ky1 = 0., kz1 = 0.;
    double dx = 0., dy = 0., dz = 0.;
    // Update the wave-vector.
    const double cdt = dt * SpeedOfLight;
    kx1 = kx + ex * cdt;
    ky1 = ky + ey * cdt;
    kz1 = kz + ez * cdt;
    double vx1 = 0., vy1 = 0, vz1 = 0.;
    en1 = medium->GetElectronEnergy(kx1, ky1, kz1, vx1, vy1, vz1, band);
    dx = 0.5 * (vx + vx1) * dt;
    dy = 0.5 * (vy + vy1) * dt;
    dz = 0.5 * (vz + vz1) * dt;

    double x1 = x + dx;
    double y1 = y + dy;
    double z1 = z + dz;
    double t1 = t + dt;
    // Get the electric field and medium at the proposed new position.
    m_sensor->ElectricField(x1, y1, z1, ex, ey, ez, medium, status);
    if (!hole) {
      ex = -ex;
      ey = -ey;
      ez = -ez;
    }

    double xc = x, yc = y, zc = z, rc = 0.;
    // Is the particle still inside a drift medium/the drift area?
    if (status != 0) {
      // Try to terminate the drift line close to the boundary (endpoint
      // outside the drift medium/drift area) using iterative bisection.
      Terminate(x, y, z, t, x1, y1, z1, t1);
      if (m_debug) std::cout << "    Left the drift medium.\n";
      status = StatusLeftDriftMedium;
    } else if (!m_sensor->IsInArea(x1, y1, z1)) {
      Terminate(x, y, z, t, x1, y1, z1, t1);
      if (m_debug) std::cout << "    Left the drift area.\n";
      status = StatusLeftDriftArea;
    } else if (m_sensor->CrossedWire(x, y, z, x1, y1, z1, xc, yc, zc, false,
                                     rc)) {
      t1 = t + dt * Mag(xc - x, yc - y, zc - z) / Mag(dx, dy, dz);
      x1 = xc;
      y1 = yc;
      z1 = zc;
      if (m_debug) std::cout << "    Hit a wire.\n";
      status = StatusLeftDriftMedium;
    } else if (m_sensor->CrossedPlane(x, y, z, x1, y1, z1, xc, yc, zc)) {
      t1 = t + dt * Mag(xc - x, yc - y, zc - z) / Mag(dx, dy, dz);
      x1 = xc;
      y1 = yc;
      z1 = zc;
      if (m_debug) std::cout << "    Hit a plane.\n";
      status = StatusHitPlane;
    } else if (checkXings && m_sensor->CrossedInterface(x, y, z, x1, y1, z1,
                                                        xc, yc, zc)) {
      t1 = t + dt * Mag(xc - x, yc - y, zc - z) / Mag(dx, dy, dz);
      x1 = xc;
      y1 = yc;
      z1 = zc;
      if (m_debug) std::cout << "    Crossed an interface.\n";
      status = StatusLeftDriftMedium;
    }

    if (signal || m_computePathLength) {
      ts.push_back(t1);
      xs.push_back({x1, y1, z1});
    }
    // Update the coordinates.
    x = x1;
    y = y1;
    z = z1;
    t = t1;

    if (status != 0) {
      en = en1;
      kx = kx1;
      ky = ky1;
      kz = kz1;
      break;
    }

    if (isNullCollision) {
      en = en1;
      kx = kx1;
      ky = ky1;
      kz = kz1;
      continue;
    }

    // Get the collision type and parameters.
    const int oldBand = band;
    int cstype = 0;
    int level = 0;
    secondaries.clear();
    medium->ElectronCollision(en1, cstype, level, en, kx1, ky1, kz1,
                              secondaries, band);

    // Update the null-collision rate if the band has changed.
    if (band != oldBand) {
      fLim = medium->GetElectronNullCollisionRate(band);
      if (fLim <= 0.) {
        std::cerr << m_className
                  << "::TransportElectron: Got null-collision rate <= 0.\n";
        return StatusCalculationAbandoned;
      }
      tLim = m_nullCollScale / fLim;
    }

    if (m_debug) std::cout << "    Collision type " << cstype << ".\n";
    // If activated, histogram the distance with respect to the
    // last collision.
    if (m_histDistance) {
      FillDistanceHistogram(cstype, x, y, z, xLast, yLast, zLast);
    }

    if (userHandles) {
      CallUserHandles(cstype, x, y, z, t, level, medium, en1, en, kx, ky, kz,
                      kx1, ky1, kz1);
    }

    if (cstype == ElectronCollisionTypeIonisation) {
      for (const auto& secondary : secondaries) {
        if (secondary.type == Particle::Electron) {
          const double esec = std::max(secondary.energy, Small);
          if (m_histSecondary) m_histSecondary->Fill(esec);
          // Add the secondary electron to the stack.
          double kxs = 0., kys = 0., kzs = 0.;
          int bs = -1;
          medium->GetElectronMomentum(esec, kxs, kys, kzs, bs);
          stack.emplace_back(
              MakeSeed(MakePoint(x, y, z, t, esec, kxs, kys, kzs, bs),
                       Particle::Electron, seed.w));
        } else if (secondary.type == Particle::Hole) {
          const double esec = std::max(secondary.energy, Small);
          // Add the secondary hole to the stack.
          double kxs = 0., kys = 0., kzs = 0.;
          int bs = -1;
          medium->GetElectronMomentum(esec, kxs, kys, kzs, bs);
          stack.emplace_back(
              MakeSeed(MakePoint(x, y, z, t, esec, kxs, kys, kzs, bs),
                       Particle::Hole, seed.w));
        } else if (secondary.type == Particle::Ion) {
          stack.emplace_back(
              MakeSeed(MakePoint(x, y, z, t, 0.), Particle::Ion, seed.w));
        }
      }
    } else if (cstype == ElectronCollisionTypeAttachment) {
      Point p = MakePoint(x, y, z, t, en, kx1, ky1, kz1, band);
      p.cstype = cstype;
      path.emplace_back(p);
      return StatusAttached;
    } else if (cstype == ElectronCollisionTypeExcitation) {
      if (m_userHandleDeexcitation) {
        m_userHandleDeexcitation(x, y, z, t, level, medium, en1 - en,
                                 secondaries);
      }
      // Loop over the particles produced in the deexcitation cascade.
      for (const auto& sec : secondaries) {
        if (sec.type == Particle::Electron) {
          // Penning ionisation.
          CreatePenningElectron(x, y, z, t, seed.w, sec.distance, sec.time,
                                sec.energy, level, stack);
        } else if (sec.type == Particle::Photon && m_usePhotons &&
                   sec.energy > m_gammaCut) {
          // Radiative de-excitation
          TransportPhoton(x, y, z, t + sec.time, sec.energy, seed.w, stack,
                          photons);
        }
      }
    }
    // Update the direction vector.
    kx = kx1;
    ky = ky1;
    kz = kz1;

    // Add a new point to the drift line (if enabled). Collisions that are
    // drawn as markers are always recorded - ViewDrift takes them from the
    // path - the rest are thinned out by SetCollisionSteps.
    if (recordFullPath) {
      const bool marker = cstype == ElectronCollisionTypeIonisation ||
                          cstype == ElectronCollisionTypeExcitation;
      if (marker || nColl >= m_nCollSkip) {
        Point p = MakePoint(x, y, z, t, en, kx, ky, kz, band);
        p.cstype = cstype;
        path.emplace_back(p);
        nColl = 0;
      }
    }
  }

  if (nColl > 0) {
    path.emplace_back(MakePoint(x, y, z, t, en, kx, ky, kz, band));
  }
  if (m_debug) {
    std::cout << "    Drift line stops at (" << x << ", " << y << ", " << z
              << ").\n";
  }
  if (m_userHandleBoundaryCrossing &&
      (status == StatusLeftDriftMedium || status == StatusLeftDriftArea ||
       status == StatusHitPlane)) {
    m_userHandleBoundaryCrossing(seed.type, x, y, z, t, en, kx, ky, kz, seed.w,
                                 status);
  }
  return status;
}

void AvalancheMicroscopic::CreatePenningElectron(
    const double x, const double y, const double z, const double t,
    const size_t w, const double ds, const double dt, const double ep,
    const int level, std::vector<Seed>& stack) const {
  // Penning ionisation
  double xp = x, yp = y, zp = z;
  if (ds > Small) {
    // Randomise the point of creation.
    double dx = 0., dy = 0., dz = 0.;
    RndmDirection(dx, dy, dz);
    xp += ds * dx;
    yp += ds * dy;
    zp += ds * dz;
  }
  // Get the electric field and medium at this location.
  double fx = 0., fy = 0., fz = 0.;
  Medium* medium = nullptr;
  int status = 0;
  m_sensor->ElectricField(xp, yp, zp, fx, fy, fz, medium, status);
  // Check if this location is inside a drift medium/area.
  if (status != 0 || !m_sensor->IsInArea(xp, yp, zp)) return;
  // Make sure we haven't jumped across a wire.
  double xc = x, yc = y, zc = z, rc = 0.;
  if (m_sensor->CrossedWire(x, y, z, xp, yp, zp, xc, yc, zc, false, rc)) {
    return;
  }
  // Add the Penning electron to the list.
  const double tp = t + dt;
  if (m_userHandleIonisation) {
    m_userHandleIonisation(xp, yp, zp, tp, ElectronCollisionTypeExcitation,
                           level, medium);
  }
  stack.emplace_back(MakeSeed(MakePoint(xp, yp, zp, tp, std::max(ep, Small)),
                              Particle::Electron, w));
  stack.emplace_back(MakeSeed(MakePoint(xp, yp, zp, tp, 0.), Particle::Ion, w));
}

void AvalancheMicroscopic::PlotDriftLines(const Particle particle,
                                         std::vector<Electron>& lines) {
  for (auto& line : lines) {
    if (line.path.empty()) continue;
    m_viewer->AddDriftLinePath(particle, line.path, m_nCollPlot);
    // Keep only the end points, unless the full drift line was requested.
    if (!m_storeDriftLines) {
      line.path = {line.path.front(), line.path.back()};
    }
  }
}

void AvalancheMicroscopic::CallUserHandles(
    const int cstype, const double x, const double y, const double z,
    const double t, const int level, Medium* medium, const double en1,
    const double en, const double kx, const double ky, const double kz,
    const double kx1, const double ky1, const double kz1) const {
  if (m_userHandleCollision) {
    m_userHandleCollision(x, y, z, t, cstype, level, medium, en1, en, kx, ky,
                          kz, kx1, ky1, kz1);
  }
  if (cstype == ElectronCollisionTypeIonisation) {
    if (m_userHandleIonisation) {
      m_userHandleIonisation(x, y, z, t, cstype, level, medium);
    }
  } else if (cstype == ElectronCollisionTypeAttachment) {
    if (m_userHandleAttachment) {
      m_userHandleAttachment(x, y, z, t, cstype, level, medium);
    }
  } else if (cstype == ElectronCollisionTypeInelastic ||
             cstype == ElectronCollisionTypeExcitation) {
    if (m_userHandleInelastic) {
      m_userHandleInelastic(x, y, z, t, cstype, level, medium);
    }
  }
}

void AvalancheMicroscopic::FillDistanceHistogram(const int cstype,
                                                 const double x, const double y,
                                                 const double z, double& xLast,
                                                 double& yLast,
                                                 double& zLast) const {
  for (const auto& htype : m_distanceHistogramType) {
    if (htype != cstype) continue;
    if (m_debug) std::cout << "    Filling distance histogram.\n";
    switch (m_distanceOption) {
      case 'x':
        m_histDistance->Fill(xLast - x);
        break;
      case 'y':
        m_histDistance->Fill(yLast - y);
        break;
      case 'z':
        m_histDistance->Fill(zLast - z);
        break;
      case 'r':
        m_histDistance->Fill(Mag(xLast - x, yLast - y, zLast - z));
        break;
    }
    xLast = x;
    yLast = y;
    zLast = z;
    return;
  }
}

void AvalancheMicroscopic::TransportPhoton(const double x0, const double y0,
                                           const double z0, const double t0,
                                           const double e0, const size_t w0,
                                           std::vector<Seed>& stack,
                                           std::vector<Photon>& photons) {
  // Make sure that the sensor is defined.
  if (!m_sensor) throw Exception("Sensor is not defined");

  // Photons that still need to be transported (x, y, z, t, energy).
  // Photons emitted in a radiative de-excitation are appended to this list
  // instead of being followed recursively. Resonance radiation can be
  // absorbed and re-emitted a very large number of times before it escapes
  // ("radiation trapping"), and the depth of that chain is not bounded by
  // anything - in a pure noble gas it used to overflow the stack.
  std::vector<std::array<double, 5> > pending;
  pending.push_back({x0, y0, z0, t0, e0});

  std::vector<Medium::Secondary> secondaries;
  size_t nInteractions = 0;

  // Check steps for crossings into non-active regions if the
  // component(s) can reconstruct the interfaces.
  const bool checkXings =
      m_useInterfaceCrossings && m_sensor->HasInterfaceCrossings();
  // Bounding box of the drift area (only needed for photons that cannot be
  // absorbed anywhere in the gas).
  double xmin = 0., ymin = 0., zmin = 0., xmax = 0., ymax = 0., zmax = 0.;

  while (!pending.empty()) {
    if (m_photonLimit > 0 && nInteractions >= m_photonLimit) {
      // Give up on the photons that are still pending. They are added to
      // the list of photons with a distinctive status code, so that the
      // truncation can be spotted by the user.
      if (m_debug) {
        std::cout << m_className << "::TransportPhoton: Reached the limit of "
                  << m_photonLimit << " interactions. Abandoning "
                  << pending.size() << " photon(s).\n";
      }
      for (const auto& p : pending) {
        Photon photon;
        photon.x0 = photon.x1 = p[0];
        photon.y0 = photon.y1 = p[1];
        photon.z0 = photon.z1 = p[2];
        photon.t0 = photon.t1 = p[3];
        photon.energy = p[4];
        photon.status = StatusCalculationAbandoned;
        photons.push_back(std::move(photon));
      }
      return;
    }
    const std::array<double, 5> p = pending.back();
    pending.pop_back();
    ++nInteractions;

    // Starting point, time and energy of this photon.
    const double xi = p[0], yi = p[1], zi = p[2];
    const double ti = p[3];
    const double e = p[4];

    // Make sure that the starting point is inside the active area.
    if (!m_sensor->IsInArea(xi, yi, zi)) {
      std::cerr << m_className << "::TransportPhoton:\n"
                << "    No valid field at initial position.\n";
      continue;
    }

    // Make sure that the starting point is inside a medium.
    Medium* medium = m_sensor->GetMedium(xi, yi, zi);
    if (!medium) {
      std::cerr << m_className << "::TransportPhoton:\n"
                << "    No medium at initial position.\n";
      continue;
    }

    // Make sure that the medium is "driftable" and microscopic.
    if (!medium->IsDriftable() || !medium->IsMicroscopic()) {
      std::cerr << m_className << "::TransportPhoton:\n"
                << "    Medium at initial position does not provide "
                << " microscopic tracking data.\n";
      continue;
    }

    // Get the id number of the drift medium.
    const int id = medium->GetId();

    // Direction (randomised).
    double dx = 0., dy = 0., dz = 0.;
    RndmDirection(dx, dy, dz);

    // Photon collision rate [ns-1].
    const double f = medium->GetPhotonCollisionRate(e);
    double step = 0.;
    if (f > 0.) {
      // Sample the flight distance.
      step = -log(RndmUniformPos()) * SpeedOfLight / f;
    } else {
      // Nothing in the gas can absorb a photon of this energy. This is the
      // case, for instance, for the photons emitted in the transitions
      // between excited states, which are well below the photoionisation
      // threshold. The photon has an infinite mean free path, so it is
      // propagated until it leaves the drift area. Starting from a point
      // inside the bounding box, a step equal to its diagonal is always
      // enough to get out of it.
      if (!m_sensor->GetArea(xmin, ymin, zmin, xmax, ymax, zmax)) {
        std::cerr << m_className << "::TransportPhoton:\n"
                  << "    Drift area is not defined.\n";
        continue;
      }
      step = Mag(xmax - xmin, ymax - ymin, zmax - zmin);
    }
    double t = ti + step / SpeedOfLight;
    double x = xi + step * dx;
    double y = yi + step * dy;
    double z = zi + step * dz;

    // Move the end point back to the boundary by iterative bisection,
    // keeping the last point for which inside() is true.
    auto backtrack = [&](const std::function<bool(double, double, double)>&
                             inside) {
      double s0 = 0., s1 = step;
      while (s1 - s0 > BoundaryDistance) {
        const double sm = 0.5 * (s0 + s1);
        if (inside(xi + sm * dx, yi + sm * dy, zi + sm * dz)) {
          s0 = sm;
        } else {
          s1 = sm;
        }
      }
      x = xi + s0 * dx;
      y = yi + s0 * dy;
      z = zi + s0 * dz;
      t = ti + s0 / SpeedOfLight;
    };

    // Check whether the photon made it to the end of the step. The same
    // boundaries are considered as for the electrons.
    int status = 0;
    double xc = xi, yc = yi, zc = zi, rc = 0.;
    Medium* m1 = m_sensor->GetMedium(x, y, z);
    if (!m1 || m1->GetId() != id) {
      backtrack([&](double xm, double ym, double zm) {
        Medium* m = m_sensor->GetMedium(xm, ym, zm);
        return m && m->GetId() == id;
      });
      status = StatusLeftDriftMedium;
    } else if (!m_sensor->IsInArea(x, y, z)) {
      backtrack([&](double xm, double ym, double zm) {
        return m_sensor->IsInArea(xm, ym, zm);
      });
      status = StatusLeftDriftArea;
    } else if (m_sensor->CrossedWire(xi, yi, zi, x, y, z, xc, yc, zc, false,
                                     rc)) {
      t = ti + Mag(xc - xi, yc - yi, zc - zi) / SpeedOfLight;
      x = xc;
      y = yc;
      z = zc;
      status = StatusLeftDriftMedium;
    } else if (m_sensor->CrossedPlane(xi, yi, zi, x, y, z, xc, yc, zc)) {
      t = ti + Mag(xc - xi, yc - yi, zc - zi) / SpeedOfLight;
      x = xc;
      y = yc;
      z = zc;
      status = StatusHitPlane;
    } else if (checkXings && m_sensor->CrossedInterface(xi, yi, zi, x, y, z, xc,
                                                        yc, zc)) {
      t = ti + Mag(xc - xi, yc - yi, zc - zi) / SpeedOfLight;
      x = xc;
      y = yc;
      z = zc;
      status = StatusLeftDriftMedium;
    }

    if (status != 0) {
      // The photon did not reach the end of the step.
      Photon photon;
      photon.x0 = xi;
      photon.y0 = yi;
      photon.z0 = zi;
      photon.t0 = ti;
      photon.x1 = x;
      photon.y1 = y;
      photon.z1 = z;
      photon.t1 = t;
      photon.energy = e;
      photon.status = status;
      photons.push_back(std::move(photon));
      if (m_userHandleBoundaryCrossing) {
        m_userHandleBoundaryCrossing(Particle::Photon, x, y, z, t, e, dx, dy, dz,
                                     w0, status);
      }
      if (m_userHandlePhotonBoundaryCrossing) {
        // Give the user a chance to release particles from the surface.
        secondaries.clear();
        m_userHandlePhotonBoundaryCrossing(x, y, z, t, e, dx, dy, dz, status,
                                           secondaries);
        for (const auto& secondary : secondaries) {
          if (secondary.type != Particle::Electron) continue;
          stack.emplace_back(MakeSeed(
              MakePoint(x, y, z, t + secondary.time,
                        std::max(secondary.energy, Small)),
              Particle::Electron, w0));
        }
      }
      continue;
    }
    medium = m1;

    int type = 0, level = 0;
    double e1 = 0.;
    double ctheta = 0.;
    secondaries.clear();
    if (!medium->PhotonCollision(e, type, level, e1, ctheta, secondaries)) {
      continue;
    }
    if (m_userHandlePhoton) {
      m_userHandlePhoton(x, y, z, t, e, type, level, medium, w0);
    }
    if (type == ToInt(PhotonCollisionType::Ionisation)) {
      for (const auto& secondary : secondaries) {
        const double esec = secondary.type == Particle::Ion
                                ? 0.
                                : std::max(secondary.energy, Small);
        // Add the secondary (random direction).
        stack.emplace_back(
            MakeSeed(MakePoint(x, y, z, t, esec), secondary.type, w0));
      }
    } else if (type == ToInt(PhotonCollisionType::Excitation)) {
      // Absorption by a discrete line, followed by a de-excitation.
      if (m_userHandleDeexcitation) {
        m_userHandleDeexcitation(x, y, z, t, level, medium, e, secondaries);
      }
      for (const auto& secondary : secondaries) {
        if (secondary.type == Particle::Electron) {
          // Penning ionisation. Use the same function as on the electron
          // side, so that the ion is created as well.
          CreatePenningElectron(x, y, z, t, w0, secondary.distance,
                                secondary.time, secondary.energy, level,
                                stack);
        } else if (secondary.type == Particle::Photon && m_usePhotons &&
                   secondary.energy > m_gammaCut) {
          // Radiative de-excitation. Queue the photon up.
          pending.push_back(
              {x, y, z, t + secondary.time, secondary.energy});
        }
      }
    }

    Photon photon;
    photon.x0 = xi;
    photon.y0 = yi;
    photon.z0 = zi;
    photon.t0 = ti;
    photon.x1 = x;
    photon.y1 = y;
    photon.z1 = z;
    photon.t1 = t;
    photon.energy = e;
    photon.status = StatusPhotonAbsorbed;
    photons.push_back(std::move(photon));
  }
}

void AvalancheMicroscopic::StorePhotons(std::vector<Photon>& photons) {
  for (auto& photon : photons) {
    // Photons that were abandoned or could not be absorbed anywhere have
    // no track to draw.
    if (m_viewer && photon.status != StatusCalculationAbandoned) {
      m_viewer->AddPhoton(photon.x0, photon.y0, photon.z0, photon.x1,
                          photon.y1, photon.z1);
    }
    m_photons.push_back(std::move(photon));
  }
  photons.clear();
}

void AvalancheMicroscopic::MergeParticles(int desiredNeighbours,
                                          const double radius) {
  if (desiredNeighbours < 1) {
    std::cerr << m_className + "::MergeParticles: "
              << "Desired neighbours to merge can't be 0 or negative.\n";
    return;
  }
  const double c1 = SpeedOfLight * std::sqrt(2. / ElectronMass);

  std::vector<SuperParticle> sp;
  for (const auto& electron : m_electrons) {
    if (electron.status == StatusAlive ||
        electron.status == StatusOutsideTimeWindow) {
      SuperParticle p;

      p.x[0] = electron.path.back().x;
      p.x[1] = electron.path.back().y;
      p.x[2] = electron.path.back().z;
      p.t = electron.path.back().t;
      p.w = electron.weight;

      const double vmag = c1 * std::sqrt(electron.path.back().energy);
      p.v[0] = vmag * electron.path.back().kx;
      p.v[1] = vmag * electron.path.back().ky;
      p.v[2] = vmag * electron.path.back().kz;

      sp.push_back(p);
    }
  }
  m_electrons.clear();
  CreateSuperParticles(sp, desiredNeighbours, m_mergeScheme, m_sensor,
                       radius, m_debug);

  for (const auto& p : sp) {
    const double vmag = Mag(p.v[0], p.v[1], p.v[2]);

    const double kx = p.v[0] / vmag;
    const double ky = p.v[1] / vmag;
    const double kz = p.v[2] / vmag;

    const double e = (vmag * vmag) / (c1 * c1);

    AddElectron(p.x[0], p.x[1], p.x[2], p.t, e, kx, ky, kz, p.w);
  }

  // If other particle types should be implemented, then copy above and adjust
  // the code to the new particle. Look at AvalancheMC for inspiration
}

void AvalancheMicroscopic::Terminate(double x0, double y0, double z0, double t0,
                                     double& x1, double& y1, double& z1,
                                     double& t1) const {
  // Locate the boundary between the starting point (which is inside the
  // drift medium and the drift area) and the end point (which is not) by
  // iterative bisection, and move the end point to the last location that
  // was found to be inside.
  // The number of steps is bounded: the interval is halved every time, so
  // the loop is guaranteed to finish, but let's not rely on that alone.
  constexpr unsigned int nMaxSteps = 100;
  double d = Mag(x1 - x0, y1 - y0, z1 - z0);
  for (unsigned int i = 0; i < nMaxSteps && d > BoundaryDistance; ++i) {
    const double xm = 0.5 * (x0 + x1);
    const double ym = 0.5 * (y0 + y1);
    const double zm = 0.5 * (z0 + z1);
    const double tm = 0.5 * (t0 + t1);
    // Check if the mid-point is inside the drift medium and the drift area.
    if (m_sensor->IsInside(xm, ym, zm) && m_sensor->IsInArea(xm, ym, zm)) {
      x0 = xm;
      y0 = ym;
      z0 = zm;
      t0 = tm;
    } else {
      x1 = xm;
      y1 = ym;
      z1 = zm;
      t1 = tm;
    }
    d *= 0.5;
  }
  // Note that if no point along the step was found to be inside, this
  // returns the starting point, which is where the particle came from.
  x1 = x0;
  y1 = y0;
  z1 = z0;
  t1 = t0;
}

void AvalancheMicroscopic::SetRunModeOptions(MPRunMode mode, int device) {
  m_runMode = mode;
  m_cudaDevice = device;
}

void AvalancheMicroscopic::EnableMultithreading(const unsigned nThreads, const bool printProgress) {
  const unsigned int maxThreads = std::thread::hardware_concurrency();
  if (nThreads > maxThreads) {
    std::cerr << m_className << "::EnableMultithreading:\n    "
              << "Requested number of threads (" << nThreads
              << ") exceeds the maximum supported by the hardware ("
              << maxThreads << "). Using " << maxThreads
              << " threads instead.\n";
    m_nThreads = maxThreads;
  } else if (nThreads < 1) {
    m_nThreads = maxThreads > 0 ? maxThreads : 1;
  } else {
    m_nThreads = nThreads;
  }
  m_printProgressThread = printProgress;
}

void AvalancheMicroscopic::EnableExcitationMarkers(const bool on) {
  if (!m_viewer) throw Exception("Viewer is not defined");
  m_plotExcitations = on;
  m_viewer->EnableExcitationMarkers(on);
}

void AvalancheMicroscopic::EnableIonisationMarkers(const bool on) {
  if (!m_viewer) throw Exception("Viewer is not defined");
  m_plotIonisations = on;
  m_viewer->EnableIonisationMarkers(on);
}

void AvalancheMicroscopic::EnableAttachmentMarkers(const bool on) {
  if (!m_viewer) throw Exception("Viewer is not defined");
  m_plotAttachments = on;
  m_viewer->EnableAttachmentMarkers(on);
}
}  // namespace Garfield
