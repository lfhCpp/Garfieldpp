#include "Garfield/AvalancheMC.hh"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <future>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <thread>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

#include "Garfield/Component.hh"
#include "Garfield/Exceptions.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/Medium.hh"
#include "Garfield/Numerics.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/ViewDrift.hh"

namespace {

Garfield::AvalancheMC::Point MakePoint(const std::array<double, 3>& x,
                                       const double t) {
  Garfield::AvalancheMC::Point p;
  p.x = x[0];
  p.y = x[1];
  p.z = x[2];
  p.t = t;
  return p;
}

Garfield::AvalancheMC::Point MakePoint(const double x, const double y,
                                       const double z, const double t) {
  Garfield::AvalancheMC::Point p;
  p.x = x;
  p.y = y;
  p.z = z;
  p.t = t;
  return p;
}

Garfield::AvalancheMC::Seed MakeSeed(const Garfield::AvalancheMC::Point point,
                                     const Garfield::Particle particle,
                                     const size_t w) {
  Garfield::AvalancheMC::Seed seed;
  seed.pt = point;
  seed.type = particle;
  seed.w = w;
  return seed;
}

/// Number of carriers (out of n) undergoing a process with per-carrier
/// probability p: binomial sampling, with Poisson and Gaussian
/// approximations for large groups.
std::size_t SampleBinomial(const std::size_t n, const double p) {
  if (p <= 0. || n == 0) return 0;
  if (p >= 1.) return n;
  if (n <= 100) {
    std::size_t k = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (Garfield::RndmUniform() < p) ++k;
    }
    return k;
  }
  const double mean = n * p;
  if (p < 0.1 && mean < 25.) {
    const auto k = static_cast<std::size_t>(Garfield::RndmPoisson(mean));
    return std::min(k, n);
  }
  const double q = 1. - p;
  if (q < 0.1 && n * q < 25.) {
    const auto k = static_cast<std::size_t>(Garfield::RndmPoisson(n * q));
    return n - std::min(k, n);
  }
  const double sigma = sqrt(mean * q);
  const double r = std::round(Garfield::RndmGaussian(mean, sigma));
  return static_cast<std::size_t>(std::min(std::max(r, 0.), double(n)));
}

/// Add the carried remainder to the integrals of a step and keep them
/// non-negative; the new remainder is carried to the next step.
void ApplyCarry(double& aint, double& eint, double& carryA, double& carryE) {
  aint += carryA;
  eint += carryE;
  carryA = std::min(aint, 0.);
  carryE = std::min(eint, 0.);
  aint = std::max(aint, 0.);
  eint = std::max(eint, 0.);
}

std::string PrintVec(const std::array<double, 3>& x) {
  return "(" + std::to_string(x[0]) + ", " + std::to_string(x[1]) + ", " +
         std::to_string(x[2]) + ")";
}

double Mag(const std::array<double, 3>& x) {
  return sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
}

double Dist(const std::array<double, 3>& x0, const std::array<double, 3>& x1) {
  std::array<double, 3> d = x1;
  for (size_t i = 0; i < 3; ++i) d[i] -= x0[i];
  return Mag(d);
}

std::array<double, 3> MidPoint(const std::array<double, 3>& x0,
                               const std::array<double, 3>& x1) {
  std::array<double, 3> xm;
  for (size_t k = 0; k < 3; ++k) xm[k] = 0.5 * (x0[k] + x1[k]);
  return xm;
}

}  // namespace

namespace Garfield {

/// Return the number of electrons and ions/holes in the avalanche.
std::pair<std::size_t, std::size_t> AvalancheMC::GetAvalancheSize() const {
  return std::make_pair(m_nElectrons.load(),
                        std::max(m_nIons.load(), m_nHoles.load()));
}
/// Return the number of electrons and ions/holes in the avalanche.
void AvalancheMC::GetAvalancheSize(std::size_t& ne, std::size_t& ni) const {
  ne = m_nElectrons;
  ni = std::max(m_nIons.load(), m_nHoles.load());
}

AvalancheMC::AvalancheMC(Sensor* sensor) { SetSensor(sensor); }

void AvalancheMC::SetSensor(Sensor* sensor) {
  if (!sensor) throw Exception("sensor can't be nullptr");
  m_sensor = sensor;
}

void AvalancheMC::EnablePlotting(ViewDrift* view) {
  if (!view) throw Exception("ViewDrift* is nullptr");
  m_viewer = view;
}

void AvalancheMC::SetTimeSteps(const double d) {
  m_stepModel = StepModel::FixedTime;
  if (d < Small) {
    std::cerr << m_className << "::SetTimeSteps:\n    "
              << "Step size is too small. Using default (20 ps) instead.\n";
    m_tMc = 0.02;
    return;
  }
  if (m_debug) {
    std::cout << m_className << "::SetTimeSteps:\n"
              << "    Step size set to " << d << " ns.\n";
  }
  m_tMc = d;
}

void AvalancheMC::SetDistanceSteps(const double d) {
  m_stepModel = StepModel::FixedDistance;
  if (d < 0.) {
    m_stepModel = StepModel::Automatic;
    return;
  }
  if (d < Small) {
    std::cerr << m_className << "::SetDistanceSteps:\n    "
              << "Step size is too small. Using 10 um instead.\n";
    m_dMc = 0.001;
    return;
  }
  if (m_debug) {
    std::cout << m_className << "::SetDistanceSteps:\n"
              << "    Step size set to " << d << " cm.\n";
  }
  m_dMc = d;
}

void AvalancheMC::SetStepAccuracy(const double eps) {
  if (eps < Small || eps > 1.) {
    std::cerr << m_className << "::SetStepAccuracy:\n    "
              << "Accuracy must be between " << Small << " and 1. "
              << "Using default (0.01) instead.\n";
    m_epsStep = 0.01;
    return;
  }
  m_epsStep = eps;
}

void AvalancheMC::SetMaxDriftSteps(const std::size_t n) {
  if (n == 0) {
    std::cerr << m_className << "::SetMaxDriftSteps: "
              << "Number of steps must be > 0.\n";
    return;
  }
  m_maxDriftSteps = n;
}

void AvalancheMC::SetGainStepMax(const double eps) {
  if (eps < Small) {
    std::cerr << m_className << "::SetGainStepMax:\n    "
              << "Value is too small. Using default (0.01) instead.\n";
    m_gainStepMax = 0.01;
    return;
  }
  if (eps > 1.) {
    std::cerr << m_className << "::SetGainStepMax:\n    "
              << "Value must not exceed 1. Using default (0.01) instead.\n";
    m_gainStepMax = 0.01;
    return;
  }
  m_gainStepMax = eps;
}

void AvalancheMC::SetStepDistanceFunction(
    std::function<double(double, double, double)> f) {
  if (!f) throw Exception("f is nullptr");
  m_fStep = f;
  m_stepModel = StepModel::UserDistance;
}

void AvalancheMC::SetTimeWindow(const double t0, const double t1) {
  if (fabs(t1 - t0) < Small)
    throw Exception("Time interval must be greater than zero");
  m_tMin = std::min(t0, t1);
  m_tMax = std::max(t0, t1);
  m_hasTimeWindow = true;
}

void AvalancheMC::GetIonEndpoint(const size_t i, double& x0, double& y0,
                                 double& z0, double& t0, double& x1, double& y1,
                                 double& z1, double& t1, int& status) const {
  if (i >= m_ions.size()) throw Exception("Index out of range");
  x0 = m_ions[i].path.front().x;
  y0 = m_ions[i].path.front().y;
  z0 = m_ions[i].path.front().z;
  t0 = m_ions[i].path.front().t;
  x1 = m_ions[i].path.back().x;
  y1 = m_ions[i].path.back().y;
  z1 = m_ions[i].path.back().z;
  t1 = m_ions[i].path.back().t;
  status = m_ions[i].status;
}

void AvalancheMC::GetNegativeIonEndpoint(const size_t i, double& x0, double& y0,
                                         double& z0, double& t0, double& x1,
                                         double& y1, double& z1, double& t1,
                                         int& status) const {
  if (i >= m_negativeIons.size()) throw Exception("Index out of range");
  x0 = m_negativeIons[i].path.front().x;
  y0 = m_negativeIons[i].path.front().y;
  z0 = m_negativeIons[i].path.front().z;
  t0 = m_negativeIons[i].path.front().t;
  x1 = m_negativeIons[i].path.back().x;
  y1 = m_negativeIons[i].path.back().y;
  z1 = m_negativeIons[i].path.back().z;
  t1 = m_negativeIons[i].path.back().t;
  status = m_negativeIons[i].status;
}

void AvalancheMC::GetElectronEndpoint(const size_t i, double& x0, double& y0,
                                      double& z0, double& t0, double& x1,
                                      double& y1, double& z1, double& t1,
                                      int& status) const {
  if (i >= m_electrons.size()) throw Exception("Index out of range");
  x0 = m_electrons[i].path.front().x;
  y0 = m_electrons[i].path.front().y;
  z0 = m_electrons[i].path.front().z;
  t0 = m_electrons[i].path.front().t;
  x1 = m_electrons[i].path.back().x;
  y1 = m_electrons[i].path.back().y;
  z1 = m_electrons[i].path.back().z;
  t1 = m_electrons[i].path.back().t;
  status = m_electrons[i].status;
}

bool AvalancheMC::DriftElectron(const double x, const double y, const double z,
                                const double t, const size_t w) {
  std::vector<Seed> stack;
  stack.emplace_back(MakeSeed(MakePoint(x, y, z, t), Particle::Electron, w));
  return TransportParticles(stack, true, false, false);
}

bool AvalancheMC::DriftHole(const double x, const double y, const double z,
                            const double t, const size_t w) {
  std::vector<Seed> stack;
  stack.emplace_back(MakeSeed(MakePoint(x, y, z, t), Particle::Hole, w));
  return TransportParticles(stack, false, true, false);
}

bool AvalancheMC::DriftIon(const double x, const double y, const double z,
                           const double t, const size_t w) {
  std::vector<Seed> stack;
  stack.emplace_back(MakeSeed(MakePoint(x, y, z, t), Particle::Ion, w));
  return TransportParticles(stack, false, true, false);
}

bool AvalancheMC::DriftNegativeIon(const double x, const double y,
                                   const double z, const double t,
                                   const size_t w) {
  std::vector<Seed> stack;
  stack.emplace_back(MakeSeed(MakePoint(x, y, z, t), Particle::NegativeIon, w));
  return TransportParticles(stack, false, true, false);
}

int AvalancheMC::DriftLine(Seed& seed, std::vector<Point>& path,
                           std::vector<Seed>& stack, const bool aval,
                           const bool signal) const {
  std::array<double, 3> x0 = {seed.pt.x, seed.pt.y, seed.pt.z};
  double t0 = seed.pt.t;
  // Weight recorded at the end point of this drift line (reduced if
  // only part of the group is attached or recombines).
  std::size_t wEnd = seed.w;
  // Make sure the starting point is inside an active region.
  std::array<double, 3> e0 = {0., 0., 0.};
  std::array<double, 3> b0 = {0., 0., 0.};
  Medium* m0 = nullptr;
  int status = GetField(x0, e0, b0, m0);

  if (status != 0) {
    std::cerr << m_className + "::DriftLine: "
              << PrintVec(x0) + " is not in a valid drift region.\n";
    return status;
  }
  // Add the first point to the line.
  path.push_back(seed.pt);
  if (m_debug) {
    std::cout << m_className + "::DriftLine: Starting at "
              << PrintVec(x0) + ".\n";
  }
  // Make sure the starting time is within the requested window.
  if (m_hasTimeWindow && (t0 < m_tMin || t0 > m_tMax)) {
    if (m_debug) std::cout << "    Outside the time window.\n";
    return StatusOutsideTimeWindow;
  }
  // Determine if the medium is a gas or semiconductor.
  const bool sc = m0->IsSemiconductor();
  const Particle ptype = seed.type;
  // Check steps for crossings into non-active regions if the
  // component(s) can reconstruct the interfaces.
  const bool checkCrossings = m_sensor->HasInterfaceCrossings();
  std::size_t nSteps = 0;
  // Negative remainder of the gain/loss integral of a step (a diffusion
  // kick backwards over more than the step re-covers), carried to the
  // next step.
  double carryA = 0., carryE = 0.;
  while (0 == status) {
    if (++nSteps > m_maxDriftSteps) {
      std::cerr << m_className << "::DriftLine:\n    Exceeded the maximum "
                << "number of steps (" << m_maxDriftSteps << ") at "
                << PrintVec(x0) + "; abandoning the line.\n";
      status = StatusCalculationAbandoned;
      break;
    }
    constexpr double tol = 1.e-10;
    DriftStep s;
    s.x0 = x0;
    s.t0 = t0;
    s.e0 = e0;
    s.b0 = b0;
    s.medium = m0;
    // Make sure the electric field has a non-vanishing component.
    s.emag = Mag(e0);
    if (s.emag < tol && !m_useDiffusion) {
      std::cerr << m_className + "::DriftLine: Too small electric field at "
                << PrintVec(x0) + ".\n";
      status = StatusCalculationAbandoned;
      break;
    }
    // Compute the drift velocity at this point.
    if (!GetVelocity(ptype, m0, x0, e0, b0, s.v0)) {
      status = StatusCalculationAbandoned;
      break;
    }

    // Make sure the drift velocity vector has a non-vanishing component.
    s.vmag = Mag(s.v0);
    if (s.vmag < tol && !m_useDiffusion) {
      std::cerr << m_className + "::DriftLine: Too small drift velocity at "
                << PrintVec(x0) + ".\n";
      status = StatusCalculationAbandoned;
      break;
    }
    // Coordinates after the step; chord velocity (the velocity at the
    // starting point until the step has been made).
    s.x1 = x0;
    s.vChord = s.v0;
    s.t1 = t0;
    s.vNear = s.v0;
    s.vFar = s.v0;
    s.vBridge = s.v0;
    if (s.vmag < tol || s.emag < tol) {
      status = DiffuseOnly(ptype, aval, m0, e0, b0, s, path);
      if (status != 0) break;
    } else {
      // Drift and diffusion. Determine the time step.
      status = ChooseTimeStep(ptype, m0, s);
      if (status != 0) break;
      status = PredictCorrect(ptype, s);
      if (status == StatusCalculationAbandoned) break;
      if (m_useDiffusion) ApplyDiffusion(ptype, aval, s);
      if (SampleLosses(ptype, aval, seed, s, path, stack, wEnd, carryA,
                       carryE, status)) {
        break;
      }
      s.t1 += s.dt;
    }
    if (m_debug) std::cout << "    Next point: " << PrintVec(s.x1) + ".\n";

    // Get the electric and magnetic field at the new position.
    status = GetField(s.x1, e0, b0, m0);
    if (TerminateStep(ptype, aval, checkCrossings, s, path, carryA, carryE,
                      status)) {
      break;
    }

    // Make sure the time is still within the specified interval.
    if (m_hasTimeWindow && (s.t1 < m_tMin || s.t1 > m_tMax)) {
      status = StatusOutsideTimeWindow;
    }
    if (aval) {
      if (s.creditDisplacement) {
        // Along the drift direction over the projected displacement, as
        // for a step that ends at a boundary (the transverse part of the
        // kick is diffusion, not drift). A net displacement backwards is
        // credited negative, so that the carry below takes it into
        // account, as it does for a kick backwards.
        double sPar = 0.;
        for (size_t k = 0; k < 3; ++k) sPar += (s.x1[k] - s.x0[k]) * s.vChord[k];
        sPar /= s.vmag;
        if (sPar >= 0.) {
          IntegrateStep(ptype, s, sPar / s.vmag, s.aint, s.eint);
        } else {
          const std::array<double, 3> vBack = {-s.vChord[0], -s.vChord[1],
                                               -s.vChord[2]};
          ComputeAlphaEtaStep(ptype, s.x0, vBack, -sPar / s.vmag, s.aint,
                              s.eint);
          s.aint = -s.aint;
          s.eint = -s.eint;
        }
      } else {
        IntegrateStep(ptype, s, s.t1 - s.t0, s.aint, s.eint);
      }
      s.aint += s.kickA;
      s.eint += s.kickE;
      ApplyCarry(s.aint, s.eint, carryA, carryE);
    }
    path.back().alpha = s.aint;
    path.back().eta = s.eint;

    // Add the point to the drift line.
    Point p = MakePoint(s.x1, s.t1);
    path.emplace_back(p);

    // Update the current position and time.
    x0 = s.x1;
    t0 = s.t1;
  }

  if (status == StatusCalculationAbandoned) {
    std::cerr << m_className + "::DriftLine: Abandoned the calculation.\n";
  }

  // A negative remainder of the gain/loss integrals left at the end of
  // the line (the carrier undid more drift path than its last steps
  // re-covered) is taken back from the earlier steps, so that the total
  // along the line is the integral over its net drift displacement. The
  // ionisations are only sampled below, so nothing has been placed yet.
  if (aval && (carryA < 0. || carryE < 0.)) {
    for (size_t i = path.size(); i-- > 0 && (carryA < 0. || carryE < 0.);) {
      if (carryA < 0.) {
        const double take = std::min(path[i].alpha, -carryA);
        path[i].alpha -= take;
        carryA += take;
      }
      if (carryE < 0.) {
        const double take = std::min(path[i].eta, -carryE);
        path[i].eta -= take;
        carryE += take;
      }
    }
  }

  // Compute Townsend and attachment coefficients for each drift step.
  if ((ptype == Particle::Electron || ptype == Particle::Hole) && aval &&
      (m_sizeCut == 0 || m_nElectrons < m_sizeCut)) {
    ComputeGainLoss(ptype, wEnd, path, status, stack, sc);
    if (status == StatusAttached && m_debug) std::cout << "    Attached.\n";
  }

  if (m_debug) {
    std::cout << "    Stopped at "
              << PrintVec({path.back().x, path.back().y, path.back().z}) +
                     ".\n";
  }

  // Compute the induced signal and induced charge if requested.
  double scale = 1.;
  if (ptype == Particle::Electron) {
    scale = -m_scaleE;
  } else if (ptype == Particle::Ion) {
    scale = m_scaleI;
  } else if (ptype == Particle::Hole) {
    scale = m_scaleH;
  } else if (ptype == Particle::NegativeIon) {
    scale = -m_scaleI;
  }
  if (signal) ComputeSignal(scale * seed.w, path);
  if (m_doInducedCharge) ComputeInducedCharge(scale * seed.w, path);

  // Record the (possibly reduced) weight at the end point.
  seed.w = wEnd;
  return status;
}

int AvalancheMC::ChooseTimeStep(const Particle ptype, Medium* medium,
                                DriftStep& s) const {
  switch (m_stepModel) {
    case StepModel::FixedTime:
      s.dt = m_tMc;
      break;
    case StepModel::FixedDistance:
      s.dt = m_dMc / s.vmag;
      break;
    case StepModel::Automatic:
      s.dt = AutomaticStep(ptype, s.x0, s.vmag, s.emag,
                           medium->GetTemperature()) / s.vmag;
      break;
    case StepModel::UserDistance:
      s.dt = m_fStep(s.x0[0], s.x0[1], s.x0[2]) / s.vmag;
      break;
    default:
      std::cerr << m_className + "::DriftLine: Unknown stepping model.\n";
      return StatusCalculationAbandoned;
  }
  if (m_useDiffusion) {
    // Get the diffusion coefficients.
    if (!GetDiffusion(ptype, medium, s.e0, s.b0, s.difl, s.dift)) {
      PrintError("DriftLine", "diffusion", ptype, s.x0);
      return StatusCalculationAbandoned;
    }
    if (m_stepModel != StepModel::FixedTime) {
      const double ds = s.vmag * s.dt;
      const double dif = std::max(s.difl, s.dift);
      // Keep the diffusion kick, dif * sqrt(ds), from exceeding the
      // requested step: below ds = dif^2 (about 0.07 um for electrons
      // and 0.03 um for holes in silicon) the drift step is shortened
      // to ds^2 / dif^2 and the kick is pinned at ds. Below that
      // threshold the effective drift step is therefore not the
      // requested one.
      if (dif * dif > ds) {
        s.dt = ds * ds / (dif * dif * s.vmag);
      }
    }
  }
  return 0;
}

int AvalancheMC::DiffuseOnly(const Particle ptype, const bool aval,
                             Medium* medium, const std::array<double, 3>& e0,
                             const std::array<double, 3>& b0, DriftStep& s,
                             std::vector<Point>& path) const {
  // Get the mobility.
  const double mu = GetMobility(ptype, medium, s.x0);
  if (mu < 0.) {
    std::cerr << m_className + "::DriftLine: Invalid mobility.\n";
    return StatusCalculationAbandoned;
  }
  // Calculate the diffusion coefficient.
  const double dif = mu * BoltzmannConstant * medium->GetTemperature();
  double sigma = 0.;
  switch (m_stepModel) {
    case StepModel::FixedTime:
      sigma = sqrt(2. * dif * m_tMc);
      s.t1 += m_tMc;
      break;
    case StepModel::FixedDistance:
      sigma = m_dMc;
      break;
    case StepModel::Automatic:
      // No field, hence no collision scale: hint or 10 um.
      sigma = AutomaticStep(ptype, s.x0, 0., 0., medium->GetTemperature());
      break;
    case StepModel::UserDistance:
      sigma = m_fStep(s.x0[0], s.x0[1], s.x0[2]);
      break;
    default:
      std::cerr << m_className + "::DriftLine: Unknown stepping model.\n";
      return StatusCalculationAbandoned;
  }
  if (m_stepModel != StepModel::FixedTime) {
    s.t1 += sigma * sigma / (2 * dif);
  }

  for (size_t i = 0; i < 3; ++i) s.x1[i] += RndmGaussian(0., sigma);
  // Isotropic diffusion over this step.
  s.sBridge = 1.;
  s.diflBridge = s.diftBridge = sigma;
  if (!aval && m_useAttachment) {
    const double eta = GetAttachment(ptype, medium, s.x0, e0, b0);
    double patt = 0.;
    if (eta < 0.) {
      patt = 1. - std::exp(eta * (s.t1 - s.t0));
    } else {
      const double ds = Dist(s.x0, s.x1);
      patt = 1. - std::exp(-eta * ds);
    }
    if (RndmUniform() < patt) {
      s.x1 = MidPoint(s.x0, s.x1);
      s.t1 = 0.5 * (s.t0 + s.t1);
      Point p = MakePoint(s.x1, s.t1);
      path.emplace_back(p);
      if (m_debug) std::cout << "    Attached.\n";
      return StatusAttached;
    }
  }

  if (m_useRecombination) {
    double prec = 0.;
    if (ptype == Particle::NegativeIon) {
      const double rho = GetNegativeIonDensity(s.x0);
      prec = 1. - std::exp(-m_alphaRecombination * rho * (s.t1 - s.t0));
    }
    if (ptype == Particle::Ion) {
      const double rho = GetIonDensity(s.x0);
      prec = 1. - std::exp(-m_alphaRecombination * rho * (s.t1 - s.t0));
    }
    if (RndmUniform() < prec) {
      s.x1 = MidPoint(s.x0, s.x1);
      s.t1 = 0.5 * (s.t0 + s.t1);
      Point p = MakePoint(s.x1, s.t1);
      path.emplace_back(p);
      if (m_debug) std::cout << "    Recombined.\n";
      return StatusRecombined;
    }
  }
  return 0;
}

int AvalancheMC::PredictCorrect(const Particle ptype, DriftStep& s) const {
  // Compute the proposed end point of this step.
  std::array<double, 3> v1 = s.v0;
  std::array<double, 3> e1, b1;
  // Predictor-corrector (Heun) step. The straight-line end point
  // serves as predictor; the step is then advanced along the mean of
  // the velocities at its two ends, which is second order accurate
  // at two field evaluations. The distance between predictor and
  // corrector estimates the local error; the step is retried with a
  // smaller dt until the error is within the tolerance.
  constexpr std::size_t nMaxIter = 10;
  // Number of times the step was shortened because the predicted
  // end point fell outside the active region.
  std::size_t nOutside = 0;
  int status = 0;
  for (std::size_t i = 0; i < nMaxIter; ++i) {
    // Predictor.
    std::array<double, 3> xp = s.x0;
    for (size_t k = 0; k < 3; ++k) xp[k] += s.dt * s.v0[k];
    Medium* m1 = nullptr;
    status = GetField(xp, e1, b1, m1);
    if (status != 0) {
      // The predictor is outside the active region. Halve the step
      // and try again: the boundary search below interpolates the
      // arrival time linearly along the chord it is given, so a
      // long chord reaching far beyond the boundary would spoil the
      // arrival time. After a few halvings, hand the outside point
      // over so that the line is terminated at the boundary.
      if (++nOutside > 3) {
        s.x1 = xp;
        s.vChord = s.v0;
        break;
      }
      s.dt *= 0.5;
      continue;
    }
    // Compute the velocity at the predicted end point.
    if (!GetVelocity(ptype, m1, xp, e1, b1, v1)) {
      status = StatusCalculationAbandoned;
      break;
    }
    // At a discontinuity of the field the corrector cannot converge:
    // the velocity changes abruptly somewhere inside the step, so
    // the local error is first order in dt however small the step
    // is made, and the retry loop below would only grind the step
    // down. Detect it -- the field at the midpoint then agrees with
    // one of the ends instead of lying between them -- locate it by
    // bisection, and take the step with the velocity of each side
    // over its own part of the step.
    const double dE = Dist(s.e0, e1);
    if (dE > 0.05 * std::max(Mag(s.e0), Mag(e1))) {
      double fLo = 0., fHi = 1.;
      bool discontinuous = false;
      // 1/256 of the step: keeps the quadrature nodes nearest the
      // split on the right side even for short parts.
      constexpr int nBisect = 8;
      for (int it = 0; it < nBisect; ++it) {
        const double fm = 0.5 * (fLo + fHi);
        std::array<double, 3> xm = s.x0, em, bm;
        for (size_t k = 0; k < 3; ++k) xm[k] += fm * s.dt * s.v0[k];
        Medium* mm = nullptr;
        if (GetField(xm, em, bm, mm) != 0) break;
        const double dm0 = Dist(em, s.e0);
        const double dm1 = Dist(em, e1);
        // Smooth variation: the midpoint field lies in between.
        if (it == 0 && std::min(dm0, dm1) > 0.1 * dE) break;
        discontinuous = true;
        if (dm0 <= dm1) {
          fLo = fm;
        } else {
          fHi = fm;
        }
      }
      if (discontinuous) {
        // Keep the full step, but advance with the velocity of the
        // near side up to the discontinuity and with that of the
        // far side beyond it: exact for a field that is constant
        // on either side, and nothing is left for the error test
        // to refine. (Ending the step at the discontinuity instead
        // would leave the carrier on the edge, where the diffusion
        // kick throws it back across and it re-crosses in ever
        // shorter steps.)
        const double f = 0.5 * (fLo + fHi);
        for (size_t k = 0; k < 3; ++k) {
          s.vChord[k] = f * s.v0[k] + (1. - f) * v1[k];
          s.x1[k] = s.x0[k] + s.dt * s.vChord[k];
        }
        s.split = true;
        s.dtNear = f * s.dt;
        s.vNear = s.v0;
        s.vFar = v1;
        break;
      }
    }
    // Corrector.
    for (size_t k = 0; k < 3; ++k) {
      s.vChord[k] = 0.5 * (s.v0[k] + v1[k]);
      s.x1[k] = s.x0[k] + s.dt * s.vChord[k];
    }
    // Local error: the distance between predictor and corrector.
    const double err = Dist(xp, s.x1);
    // Tolerated error: a fraction of the step length, but not below
    // a tenth of the diffusion kick over the step -- integrating the
    // trajectory much more accurately than the random displacement
    // added on top of it would only cost time.
    const double ds = s.dt * s.vmag;
    double tolStep = m_epsStep * ds;
    if (m_useDiffusion) {
      tolStep = std::max(tolStep, 0.1 * std::max(s.difl, s.dift) * sqrt(ds));
    }
    // Stop on the last iteration too: shrinking dt without
    // recomputing the end point would leave the two inconsistent.
    if (err <= tolStep || i + 1 == nMaxIter) break;
    // Retry with a smaller step. The error is second order in dt,
    // so scale by sqrt(tol / err), with a safety factor and a floor
    // to keep the step from collapsing in one go.
    const double f = std::max(0.9 * sqrt(tolStep / err), 0.1);
    s.dt *= std::min(f, 0.9);
  }
  s.vmag = Mag(s.vChord);
  return status;
}

void AvalancheMC::ApplyDiffusion(const Particle ptype, const bool aval,
                                 DriftStep& s) const {
  const std::array<double, 3> xDrift = s.x1;
  // Spread the diffusion about the direction the carrier
  // actually travelled over the step.
  AddDiffusion(sqrt(s.vmag * s.dt), s.difl, s.dift, s.x1, s.vChord);
  // The Townsend and attachment coefficients are averages over a
  // swarm and already contain the diffusion; the ionisation of a
  // carrier is set by its displacement along the drift. The step
  // integrals count the drift chords, and a kick backwards makes
  // the next chord count drift path a second time, a kick
  // forwards skips some. Integrate the coefficients along the
  // kick, signed by its projection on the drift direction, and
  // add that to the step: the total is then the integral along
  // the net drift displacement, for each carrier, with no
  // spurious inflation of the mean gain by path fluctuations.
  if (aval) {
    double dpar = 0.;
    for (size_t k = 0; k < 3; ++k) {
      dpar += (s.x1[k] - xDrift[k]) * s.vChord[k];
    }
    dpar /= s.vmag;
    double ak0 = 0., ak1 = 0., ek0 = 0., ek1 = 0.;
    std::array<double, 3> ek0v, ek1v, bk;
    Medium* mk = nullptr;
    const bool ok0 = GetField(xDrift, ek0v, bk, mk) == 0;
    if (ok0) {
      ak0 = GetTownsend(ptype, mk, xDrift, ek0v, bk);
      if (m_useAttachment) {
        ek0 = GetAttachment(ptype, mk, xDrift, ek0v, bk);
        if (ek0 < 0.) ek0 = std::abs(ek0) / s.vmag;
      }
    }
    const bool ok1 = GetField(s.x1, ek1v, bk, mk) == 0;
    if (ok1) {
      ak1 = GetTownsend(ptype, mk, s.x1, ek1v, bk);
      if (m_useAttachment) {
        ek1 = GetAttachment(ptype, mk, s.x1, ek1v, bk);
        if (ek1 < 0.) ek1 = std::abs(ek1) / s.vmag;
      }
    }
    // Trapezoid over the kick, unless the field jumps along it:
    // then each side gets its own part, as for the drift chord.
    // (A trapezoid across the jump would credit half the kick's
    // ionisation wherever the jump sits; a step ending on the
    // edge of a multiplication layer and kicked back out of it
    // would be debited half of what it never gained.)
    double fk = 0.5;
    if (ok0 && ok1) {
      const double f = LocateDiscontinuity(xDrift, ek0v, s.x1, ek1v);
      if (f >= 0.) fk = f;
    }
    s.kickA = (fk * ak0 + (1. - fk) * ak1) * dpar;
    s.kickE = (fk * ek0 + (1. - fk) * ek1) * dpar;
    if (!ok0 && ok1) {
      // The drift chord ended outside the medium (a step handed over
      // after the boundary halvings) and the kick brought the
      // carrier back inside. The chord is then not a path inside the
      // medium: its quadrature nodes beyond the boundary see no
      // field and the kick trapezoid has one invalid end. Credit
      // the step with the integral along the drift direction over
      // the net displacement projected on it instead, which is what
      // chord plus signed kick add up to inside the medium.
      s.creditDisplacement = true;
      s.kickA = s.kickE = 0.;
    }
  }
  s.sBridge = s.vmag * s.dt;
  s.diflBridge = s.difl;
  s.diftBridge = s.dift;
  s.vBridge = s.vChord;
}

bool AvalancheMC::SampleLosses(const Particle ptype, const bool aval,
                               Seed& seed, DriftStep& s,
                               std::vector<Point>& path,
                               std::vector<Seed>& stack, std::size_t& wEnd,
                               double& carryA, double& carryE,
                               int& status) const {
  // Only part of a group may be lost; the surviving carriers continue
  // as a new seed from the full step end (they have already been
  // sampled over the whole step), or from the step start if the step
  // end is outside the active region, so that their exit is handled by
  // the regular termination logic.
  auto survivors = [&](const std::size_t nLost) {
    if (nLost >= seed.w) return;
    std::array<double, 3> ec = {0., 0., 0.};
    std::array<double, 3> bc = {0., 0., 0.};
    Medium* mc = nullptr;
    if (GetField(s.x1, ec, bc, mc) == 0) {
      stack.push_back(MakeSeed(MakePoint(s.x1, s.t0 + s.dt), ptype,
                               seed.w - nLost));
    } else {
      stack.push_back(MakeSeed(MakePoint(s.x0, s.t0), ptype,
                               seed.w - nLost));
    }
  };
  // The lost carriers stop halfway along the step.
  auto stopHalfway = [&](const std::size_t nLost) {
    s.x1 = MidPoint(s.x0, s.x1);
    s.dt *= 0.5;
    CreditStep(ptype, aval, s, ProjectedDriftTime(s, s.x1), carryA, carryE,
               path);
    // Add the point to the drift line.
    Point p = MakePoint(s.x1, s.t0 + s.dt);
    path.emplace_back(p);
    wEnd = nLost;
  };
  if (!aval && m_useAttachment) {
    const double eta = GetAttachment(ptype, s.medium, s.x0, s.e0, s.b0);
    double patt = 0.;
    if (eta < 0.) {
      patt = 1. - std::exp(eta * s.dt);
    } else {
      const double ds = Dist(s.x0, s.x1);
      patt = 1. - std::exp(-eta * ds);
    }
    // Sample the attachment per carrier in the group (consistent
    // with the gain/loss computation in avalanche mode).
    const std::size_t nAtt = SampleBinomial(seed.w, patt);
    if (nAtt > 0) {
      survivors(nAtt);
      stopHalfway(nAtt);
      status = StatusAttached;
      if (m_debug) std::cout << "    Attached.\n";
      return true;
    }
  }
  if (m_useRecombination) {
    double prec = 0.;
    if (ptype == Particle::NegativeIon) {
      const double rho = GetIonDensity(s.x0);
      prec = 1. - std::exp(-m_alphaRecombination * rho * s.dt);
    }
    if (ptype == Particle::Ion) {
      const double rho = GetNegativeIonDensity(s.x0);
      prec = 1. - std::exp(-m_alphaRecombination * rho * s.dt);
    }
    const std::size_t nRec = SampleBinomial(seed.w, prec);
    if (nRec > 0) {
      survivors(nRec);
      stopHalfway(nRec);
      status = StatusRecombined;
      if (m_debug) std::cout << "    Recombined.\n";
      return true;
    }
  }
  return false;
}

bool AvalancheMC::TerminateStep(const Particle ptype, const bool aval,
                                const bool checkCrossings, DriftStep& s,
                                std::vector<Point>& path, double& carryA,
                                double& carryE, int& status) const {
  const std::array<double, 3>& x0 = s.x0;
  if (status == StatusLeftDriftMedium || status == StatusLeftDriftArea) {
    // Point is not inside a "driftable" medium or outside the drift area.
    // If the step left through a face of the area and diffusion is on,
    // draw the time of the crossing from the Brownian bridge between
    // the two end points instead of interpolating it linearly along
    // the chord: with the end point sampling, a carrier stops at the
    // first step end beyond the plane, and its arrival is late by the
    // mean overshoot (of the order of the diffusion kick) over the
    // drift speed. The bridge between the inside and the outside
    // point crosses the face with certainty; the crossing fraction has
    // the distribution sampled by RndmBridgeHittingFraction.
    if (m_useBridge && m_useDiffusion && s.sBridge > 0.) {
      SampleBridgeCrossing(x0, s.x1, s.t0, s.t1, s.vBridge, s.diflBridge,
                           s.diftBridge, s.sBridge);
    }
    // Try terminating the drift line close to the boundary.
    Terminate(x0, s.t0, s.x1, s.t1);
    if (m_debug) std::cout << "    Left the drift region.\n";
    CreditStep(ptype, aval, s, ProjectedDriftTime(s, s.x1), carryA, carryE,
               path);
    // Add the point to the drift line.
    Point p = MakePoint(s.x1, s.t1);
    path.emplace_back(p);
    return true;
  }
  // Check if the particle has crossed a wire.
  std::array<double, 3> xc = x0;
  double rc = 0.;
  if (m_sensor->CrossedWire(x0[0], x0[1], x0[2], s.x1[0], s.x1[1], s.x1[2],
                            xc[0], xc[1], xc[2], false, rc)) {
    if (m_debug) std::cout << "    Hit a wire.\n";
    status = StatusLeftDriftMedium;
    // Adjust the time step.
    double tc = s.t0 + (s.t1 - s.t0) * Dist(x0, xc) / Dist(x0, s.x1);
    Terminate(x0, s.t0, xc, tc);
    CreditStep(ptype, aval, s, ProjectedDriftTime(s, xc), carryA, carryE,
               path);
    // Add the point to the drift line.
    Point p = MakePoint(xc, tc);
    path.emplace_back(p);
    return true;
  }
  if (m_sensor->CrossedPlane(x0[0], x0[1], x0[2], s.x1[0], s.x1[1], s.x1[2],
                             xc[0], xc[1], xc[2])) {
    if (m_debug) std::cout << "    Hit a plane.\n";
    status = StatusHitPlane;
    // Adjust the time step.
    double tc = s.t0 + (s.t1 - s.t0) * Dist(x0, xc) / Dist(x0, s.x1);
    Terminate(x0, s.t0, xc, tc);
    CreditStep(ptype, aval, s, ProjectedDriftTime(s, xc), carryA, carryE,
               path);
    // Add the point to the drift line.
    Point p = MakePoint(xc, tc);
    path.emplace_back(p);
    return true;
  }

  // Check if the step crossed a non-active region (e.g. a thin
  // dielectric or electrode not resolved by the end points).
  if (checkCrossings && CheckStepCrossing(x0, s.t0, s.x1, s.t1, status)) {
    if (m_debug) std::cout << "    Crossed into a non-active region.\n";
    CreditStep(ptype, aval, s, ProjectedDriftTime(s, s.x1), carryA, carryE,
               path);
    // Add the point to the drift line.
    Point p = MakePoint(s.x1, s.t1);
    path.emplace_back(p);
    return true;
  }

  // Check for a within-step excursion through an area boundary
  // (missed by the endpoint sampling).
  if (m_useBridge && m_useDiffusion && s.sBridge > 0.) {
    double fExit = -1.;
    std::array<double, 3> xb = s.x1;
    int axis = -1;
    double dFace = 0.;
    if (SampleBridgeExit(x0, s.x1, s.vBridge, s.diflBridge, s.diftBridge,
                         s.sBridge, fExit, xb, axis, dFace)) {
      if (m_debug) std::cout << "    Exited through a boundary.\n";
      status = StatusLeftDriftArea;
      const double tb = s.t0 + fExit * (s.t1 - s.t0);
      // The ionisation of a carrier is set by its displacement along
      // the drift (the coefficients are swarm averages, cf. the
      // diffusion kick above). At the time it touched the face, that
      // displacement is the fraction of the chord it had drifted
      // plus what the diffusion towards the face added, projected on
      // the drift: for a face normal to the drift it is simply the
      // distance to the face, however early the touch.
      const double dsStep = s.vmag * (s.t1 - s.t0);
      const double cosT =
          s.vmag > 0. && dFace != 0.
              ? (s.vChord[axis] / s.vmag) * (dFace > 0. ? 1. : -1.)
              : 0.;
      const double sCredit = std::max(
          0., fExit * dsStep * (1. - cosT * cosT) + cosT * std::abs(dFace));
      CreditStep(ptype, aval, s, s.vmag > 0. ? sCredit / s.vmag : 0., carryA,
                 carryE, path);
      // Add the point to the drift line.
      Point p = MakePoint(xb, tb);
      path.emplace_back(p);
      return true;
    }
  }
  return false;
}

void AvalancheMC::IntegrateStep(const Particle ptype, const DriftStep& s,
                                const double dtStep, double& aint,
                                double& eint) const {
  if (!s.split || dtStep <= s.dtNear) {
    ComputeAlphaEtaStep(ptype, s.x0, s.split ? s.vNear : s.vChord, dtStep,
                        aint, eint);
    return;
  }
  ComputeAlphaEtaStep(ptype, s.x0, s.vNear, s.dtNear, aint, eint);
  std::array<double, 3> xd = s.x0;
  for (size_t k = 0; k < 3; ++k) xd[k] += s.dtNear * s.vNear[k];
  double a2 = 0., e2 = 0.;
  ComputeAlphaEtaStep(ptype, xd, s.vFar, dtStep - s.dtNear, a2, e2);
  aint += a2;
  eint += e2;
}

void AvalancheMC::CreditStep(const Particle ptype, const bool aval,
                             DriftStep& s, const double dtStep,
                             double& carryA, double& carryE,
                             std::vector<Point>& path) const {
  if (aval) {
    IntegrateStep(ptype, s, dtStep, s.aint, s.eint);
    ApplyCarry(s.aint, s.eint, carryA, carryE);
  }
  path.back().alpha = s.aint;
  path.back().eta = s.eint;
}

double AvalancheMC::ProjectedDriftTime(
    const DriftStep& s, const std::array<double, 3>& xe) const {
  // A step that ends early (boundary, attachment) is credited with the
  // ionisation along its net drift displacement, like a complete step
  // (chord plus signed kick), so that absorption changes where a
  // carrier stops but not how much it multiplied on the way.
  if (!(s.vmag > 0.)) return 0.;
  double sp = 0.;
  for (size_t k = 0; k < 3; ++k) sp += (xe[k] - s.x0[k]) * s.vChord[k];
  return std::max(0., sp / (s.vmag * s.vmag));
}

bool AvalancheMC::AvalancheElectron(const double x, const double y,
                                    const double z, const double t,
                                    const bool holes, const size_t w) {
  std::vector<Seed> stack;
  stack.emplace_back(MakeSeed(MakePoint(x, y, z, t), Particle::Electron, w));
  return TransportParticles(stack, true, holes, m_useMultiplication);
}

bool AvalancheMC::AvalancheHole(const double x, const double y, const double z,
                                const double t, const bool electrons,
                                const size_t w) {
  std::vector<Seed> stack;
  stack.emplace_back(MakeSeed(MakePoint(x, y, z, t), Particle::Hole, w));
  return TransportParticles(stack, electrons, true, m_useMultiplication);
}

bool AvalancheMC::AvalancheElectronHole(const double x, const double y,
                                        const double z, const double t,
                                        const size_t w) {
  std::vector<Seed> stack;
  stack.emplace_back(MakeSeed(MakePoint(x, y, z, t), Particle::Electron, w));
  stack.emplace_back(MakeSeed(MakePoint(x, y, z, t), Particle::Hole, w));
  return TransportParticles(stack, true, true, m_useMultiplication);
}

void AvalancheMC::AddElectron(const double x, const double y, const double z,
                              const double t, const size_t w) {
  EndPoint p;
  p.status = StatusAlive;
  p.path = {MakePoint(x, y, z, t)};
  p.weight = w;
  m_electrons.push_back(std::move(p));
}

void AvalancheMC::AddHole(const double x, const double y, const double z,
                          const double t, const size_t w) {
  EndPoint p;
  p.status = StatusAlive;
  p.path = {MakePoint(x, y, z, t)};
  p.weight = w;
  m_holes.push_back(std::move(p));
}

void AvalancheMC::AddIon(const double x, const double y, const double z,
                         const double t, const size_t w) {
  EndPoint p;
  p.status = StatusAlive;
  p.path = {MakePoint(x, y, z, t)};
  p.weight = w;
  m_ions.push_back(std::move(p));
}

void AvalancheMC::AddIon(const std::vector<Ion> ions) {
  for (const auto& ion : ions) {
    AddIon(ion.path.back().x, ion.path.back().y, ion.path.back().z,
           ion.path.back().t, ion.weight);
  }
}

void AvalancheMC::AddNegativeIon(const double x, const double y, const double z,
                                 const double t, const size_t w) {
  EndPoint p;
  p.status = StatusAlive;
  p.path = {MakePoint(x, y, z, t)};
  p.weight = w;
  m_negativeIons.push_back(std::move(p));
}

void AvalancheMC::ClearParticles() {
  // The same lists and counters that TransportParticles resets when
  // it starts.
  m_electrons.clear();
  m_holes.clear();
  m_ions.clear();
  m_negativeIons.clear();
  m_nElectrons = 0;
  m_nHoles = 0;
  m_nIons = 0;
  m_nNegativeIons = 0;
}

bool AvalancheMC::ResumeAvalanche(const bool electrons, const bool holes) {
  std::vector<Seed> stack;
  for (const auto& p : m_electrons) {
    if (p.status == StatusAlive || p.status == StatusOutsideTimeWindow) {
      stack.push_back(MakeSeed(p.path.back(), Particle::Electron, p.weight));
    }
  }
  for (const auto& p : m_holes) {
    if (p.status == StatusAlive || p.status == StatusOutsideTimeWindow) {
      stack.push_back(MakeSeed(p.path.back(), Particle::Hole, p.weight));
    }
  }
  for (const auto& p : m_ions) {
    if (p.status == StatusAlive || p.status == StatusOutsideTimeWindow) {
      stack.push_back(MakeSeed(p.path.back(), Particle::Ion, p.weight));
    }
  }
  for (const auto& p : m_negativeIons) {
    if (p.status == StatusAlive || p.status == StatusOutsideTimeWindow) {
      stack.push_back(MakeSeed(p.path.back(), Particle::NegativeIon, p.weight));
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
  return TransportParticles(stack, electrons, holes, m_useMultiplication);
}

bool AvalancheMC::TransportParticles(std::vector<Seed>& stack, const bool withE,
                                     const bool withH, const bool aval) {
  // -----------------------------------------------------------------------
  //   DLCMCA - Subroutine that computes a drift line using a Monte-Carlo
  //            technique to take account of diffusion and of avalanche
  //            formation.
  // -----------------------------------------------------------------------

  // Make sure the sensor is defined.
  if (!m_sensor) throw Exception("Sensor is not defined");

  if (!withH && !withE) {
    std::cerr << m_className + "::TransportParticles: "
              << "Neither electron nor hole/ion component requested.\n";
  }

  m_electrons.clear();
  m_holes.clear();
  m_ions.clear();
  m_negativeIons.clear();

  // Count the number of particles.
  m_nElectrons = 0;
  m_nHoles = 0;
  m_nIons = 0;
  m_nNegativeIons = 0;

  // Decide whether to use the multi-threaded or single-threaded
  // version of the transport function.
  if (m_nThreads <= 0) m_nThreads = 1;
  bool useMT = (m_nThreads > 1);
#if defined(_OPENMP)
  // Prevent thread oversubscription when called from within an
  // active OpenMP parallel region (e.g. a user-parallelised event loop).
  if (useMT && omp_in_parallel()) {
    // Warn once per process, not on every call: the pattern this guards
    // against is a parallel event loop, which calls us many times.
    static std::atomic<bool> warned{false};
    if (!warned.exchange(true)) {
      std::cerr << m_className << "::TransportParticles:\n    "
                << "Called from within an OpenMP parallel region; "
                << "running single-threaded to avoid oversubscription.\n    "
                << "(Warning issued once.)\n";
    }
    useMT = false;
  }
#endif

  if (useMT) {
    // Call the multi-threaded version of the transport function.
    return TransportParticlesMT(stack, withE, withH, aval);
  } else {
    // Call the single-threaded version of the transport function.
    return TransportParticlesST(stack, withE, withH, aval);
  }
}

bool AvalancheMC::TransportParticlesST(std::vector<Seed>& stack,
                                       const bool withE, const bool withH,
                                       const bool aval) {
  const bool signal = m_doSignal && (m_sensor->GetNumberOfElectrodes() > 0);
  std::vector<Seed> secondaries;
  // Set if a particle could not be transported; see the class comment.
  bool failed = false;
  while (!stack.empty()) {
    for (auto& seed : stack) {
      const Particle ptype = seed.type;
      if (!withE && ptype == Particle::Electron) {
        m_nElectrons += seed.w;
        continue;
      }
      if (!withH && ptype != Particle::Electron) {
        if (ptype == Particle::Hole) {
          m_nHoles += seed.w;
        } else if (ptype == Particle::Ion) {
          m_nIons += seed.w;
        }
        continue;
      }
      std::vector<Point> path;
      const int status = DriftLine(seed, path, secondaries, aval, signal);
      if (path.empty()) {
        // The line could not be started: the seed is not in a valid
        // drift region and DriftLine has said so. Record it at the seed
        // point instead of dropping the particle without a trace - it
        // was part of the event, and its status says what became of it.
        path.push_back(seed.pt);
        failed = true;
      } else if (TransportFailed(status)) {
        failed = true;
      }
      // Plot the drift line if requested (a line of zero length is not
      // something the viewer can draw).
      if (m_viewer && path.size() > 1) {
        const size_t nP = path.size();
        // Register the new drift line and get its ID.
        const size_t id =
            m_viewer->NewDriftLine(ptype, nP, seed.pt.x, seed.pt.y, seed.pt.z,
                                   seed.pt.t, std::max<size_t>(seed.w, 1));
        // Set the points along the trajectory.
        for (size_t i = 0; i < nP; ++i) {
          m_viewer->SetDriftLinePoint(id, i, path[i].x, path[i].y, path[i].z,
                                      path[i].t);
        }
      }
      EndPoint p;
      p.status = status;
      if (m_storeDriftLines || path.size() < 2) {
        p.path = std::move(path);
      } else {
        p.path = {path.front(), path.back()};
      }
      p.weight = seed.w;
      if (ptype == Particle::Electron) {
        m_electrons.push_back(std::move(p));
        if (status != StatusAttached) m_nElectrons += seed.w;
      } else if (ptype == Particle::Hole) {
        m_holes.push_back(std::move(p));
        if (status != StatusAttached) m_nHoles += seed.w;
      } else if (ptype == Particle::Ion) {
        m_ions.push_back(std::move(p));
        if (status != StatusAttached) m_nIons += seed.w;
      } else if (ptype == Particle::NegativeIon) {
        m_negativeIons.push_back(std::move(p));
        if (status != StatusAttached) m_nNegativeIons += seed.w;
      } else {
        std::cerr << m_className
                  << "::TransportParticles: Unexpected particle type.\n";
      }
    }
    stack.swap(secondaries);
    secondaries.clear();
  }
  return !failed;
}

bool AvalancheMC::TransportParticlesMT(std::vector<Seed>& stack,
                                       const bool withE, const bool withH,
                                       const bool aval) {
  const bool signal = m_doSignal && (m_sensor->GetNumberOfElectrodes() > 0);
  std::vector<Seed> secondaries;

  std::vector<std::atomic<bool>> threadDone(m_nThreads);
  std::vector<std::atomic<bool>> threadIdle(m_nThreads);
  // Set if a particle could not be transported; see the class comment.
  std::atomic<bool> failed{false};

  std::mutex coutMutex;
  int gen = 0;

  auto printProgressBar = [&](const std::vector<std::atomic<bool>>& threadDoneI,
                              const std::vector<std::atomic<bool>>& threadIdleI,
                              const size_t particlesI) {
    std::cout << "\r" << m_className << "::TransportParticles: "
              << "Generation " << std::setw(3) << gen << "  particles "
              << std::setw(6) << particlesI << "  [";

    for (unsigned int i = 0; i < m_nThreads; ++i) {
      if (threadIdleI[i]) {
        std::cout << "·";  // idle thread
      } else if (threadDoneI[i]) {
        std::cout << "█";  // completed thread
      } else {
        std::cout << "░";  // running thread
      }
    }

    std::cout << "]" << std::flush;
  };

  const bool printProgress = stack.size() > 1 ? true : false;

  if (m_viewer) m_storeDriftLines = true;

  while (!stack.empty()) {
    for (unsigned int t = 0; t < m_nThreads; ++t) {
      threadDone[t] = false;
      threadIdle[t] = false;
    }

    if (printProgress) printProgressBar(threadDone, threadIdle, stack.size());

    // Split stack into chunks for each thread
    size_t n = stack.size();
    size_t chunk = (n + m_nThreads - 1) / m_nThreads;
    std::vector<std::future<void>> futures;
    // Thread-local containers
    struct alignas(64) WorkerResult {
      std::size_t nHoles = 0, nIons = 0, nNegIons = 0;
      std::vector<EndPoint> electrons, holes, ions, negIons;
      std::vector<Seed> secondaries;
    };
    std::vector<WorkerResult> results(m_nThreads);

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
        omp_set_num_threads(1);
#endif
        auto& res = results[t];

        for (size_t i = begin; i < end; ++i) {
          auto& seed = stack[i];
          const Particle ptype = seed.type;
          if (!withE && ptype == Particle::Electron) {
            m_nElectrons += seed.w;
            continue;
          }
          if (!withH && ptype != Particle::Electron) {
            if (ptype == Particle::Hole) {
              res.nHoles += seed.w;
            } else if (ptype == Particle::Ion) {
              res.nIons += seed.w;
            }
            continue;
          }

          std::vector<Point> path;
          const int status =
              DriftLine(seed, path, res.secondaries, aval, signal);
          if (path.empty()) {
            // As in the single-threaded version: record the seed point
            // rather than dropping the particle without a trace.
            path.push_back(seed.pt);
            failed.store(true, std::memory_order_relaxed);
          } else if (TransportFailed(status)) {
            failed.store(true, std::memory_order_relaxed);
          }

          // Plotting is not thread-safe, so skip in parallel region
          EndPoint p;
          p.status = status;
          if (m_storeDriftLines || path.size() < 2) {
            p.path = std::move(path);
          } else {
            p.path = {path.front(), path.back()};
          }

          p.weight = seed.w;
          if (ptype == Particle::Electron) {
            res.electrons.push_back(std::move(p));
            if (status != StatusAttached) m_nElectrons += seed.w;
          } else if (ptype == Particle::Hole) {
            res.holes.push_back(std::move(p));
            if (status != StatusAttached) res.nHoles += seed.w;
          } else if (ptype == Particle::Ion) {
            res.ions.push_back(std::move(p));
            if (status != StatusAttached) res.nIons += seed.w;
          } else if (ptype == Particle::NegativeIon) {
            res.negIons.push_back(std::move(p));
            if (status != StatusAttached) res.nNegIons += seed.w;
          } else {
            std::cerr << m_className
                      << "::TransportParticles: Unexpected particle type.\n";
          }
        }

        std::lock_guard<std::mutex> lock(coutMutex);
        threadDone[t] = true;
        if (printProgress)
          printProgressBar(threadDone, threadIdle, stack.size());
      }));
    }

    for (auto& fut : futures) fut.get();

    if (printProgress) std::cout << std::endl;

    // Merge thread-local results
    for (auto& res : results) {
      m_electrons.insert(m_electrons.end(),
                         std::make_move_iterator(res.electrons.begin()),
                         std::make_move_iterator(res.electrons.end()));
      m_holes.insert(m_holes.end(), std::make_move_iterator(res.holes.begin()),
                     std::make_move_iterator(res.holes.end()));
      m_ions.insert(m_ions.end(), std::make_move_iterator(res.ions.begin()),
                    std::make_move_iterator(res.ions.end()));
      m_negativeIons.insert(m_negativeIons.end(),
                            std::make_move_iterator(res.negIons.begin()),
                            std::make_move_iterator(res.negIons.end()));
      secondaries.insert(secondaries.end(),
                         std::make_move_iterator(res.secondaries.begin()),
                         std::make_move_iterator(res.secondaries.end()));
      m_nHoles += res.nHoles;
      m_nIons += res.nIons;
      m_nNegativeIons += res.nNegIons;
    }
    stack.swap(secondaries);
    secondaries.clear();
    ++gen;
  }

  // Plotting drift lines (if any) after all threads are done since plotting is
  // not thread-safe
  if (m_viewer) {
    // Plot a drift line, passing the times and the multiplicity (weight).
    auto plot = [this](const Particle ptype, const EndPoint& p) {
      const size_t nP = p.path.size();
      const size_t id = m_viewer->NewDriftLine(
          ptype, nP, p.path[0].x, p.path[0].y, p.path[0].z, p.path[0].t,
          std::max<size_t>(p.weight, 1));
      for (size_t i = 0; i < nP; ++i) {
        m_viewer->SetDriftLinePoint(id, i, p.path[i].x, p.path[i].y,
                                    p.path[i].z, p.path[i].t);
      }
    };
    for (const auto& p : m_electrons) {
      if (p.path.size() > 1) plot(Particle::Electron, p);
    }
    for (const auto& p : m_holes) {
      if (p.path.size() > 1) plot(Particle::Hole, p);
    }
    for (const auto& p : m_ions) {
      if (p.path.size() > 1) plot(Particle::Ion, p);
    }
    for (const auto& p : m_negativeIons) {
      if (p.path.size() > 1) plot(Particle::NegativeIon, p);
    }
  }
  return !failed;
}

int AvalancheMC::GetField(const std::array<double, 3>& x,
                          std::array<double, 3>& e, std::array<double, 3>& b,
                          Medium*& medium) const {
  e.fill(0.);
  b.fill(0.);
  int status = 0;
  // Get the magnetic field.
  m_sensor->MagneticField(x[0], x[1], x[2], b[0], b[1], b[2], status);
  // Get the electric field.
  m_sensor->ElectricField(x[0], x[1], x[2], e[0], e[1], e[2], medium, status);
  // Make sure the point is inside a drift medium.
  if (status != 0 || !medium) return StatusLeftDriftMedium;
  // Make sure the point is inside the drift area.
  if (!m_sensor->IsInArea(x[0], x[1], x[2])) return StatusLeftDriftArea;

  return 0;
}

double AvalancheMC::GetMobility(const Particle ptype, Medium* medium,
                                const std::array<double, 3>& x) const {
  if (m_useMobilityMap) {
    double mu = -1.;
    const auto nComponents = m_sensor->GetNumberOfComponents();
    for (size_t i = 0; i < nComponents; ++i) {
      auto cmp = m_sensor->GetComponent(i);
      if (!cmp->HasMobilityMap()) continue;
      if (ptype == Particle::Electron) {
        if (!cmp->ElectronMobility(x[0], x[1], x[2], mu)) continue;
      } else {
        if (!cmp->HoleMobility(x[0], x[1], x[2], mu)) continue;
      }
      return mu;
    }
  }
  if (ptype == Particle::Electron) {
    return medium->ElectronMobility();
  } else if (ptype == Particle::Hole) {
    return medium->HoleMobility();
  } else if (ptype == Particle::Ion) {
    return medium->IonMobility();
  } else if (ptype == Particle::NegativeIon) {
    return medium->NegativeIonMobility();
  }
  return -1.;
}

bool AvalancheMC::GetVelocity(const Particle ptype, Medium* medium,
                              const std::array<double, 3>& x,
                              const std::array<double, 3>& e,
                              const std::array<double, 3>& b,
                              std::array<double, 3>& v) const {
  v.fill(0.);
  // Resolve the drift velocity via the sensor (component velocity map where
  // available and requested, otherwise a medium lookup at the local field).
  bool ok = false;
  if (ptype == Particle::Electron) {
    ok = m_sensor->ElectronVelocity(x[0], x[1], x[2], e[0], e[1], e[2], b[0],
                                    b[1], b[2], medium, m_useVelocityMap, v[0],
                                    v[1], v[2]);
  } else if (ptype == Particle::Hole) {
    ok = m_sensor->HoleVelocity(x[0], x[1], x[2], e[0], e[1], e[2], b[0], b[1],
                                b[2], medium, m_useVelocityMap, v[0], v[1],
                                v[2]);
  } else if (ptype == Particle::Ion) {
    ok = m_sensor->IonVelocity(x[0], x[1], x[2], e[0], e[1], e[2], b[0], b[1],
                               b[2], medium, v[0], v[1], v[2]);
  } else if (ptype == Particle::NegativeIon) {
    ok = m_sensor->NegativeIonVelocity(x[0], x[1], x[2], e[0], e[1], e[2], b[0],
                                       b[1], b[2], medium, v[0], v[1], v[2]);
  }
  if (!ok) {
    PrintError("GetVelocity", "velocity", ptype, x);
    return false;
  }
  if (m_debug) {
    std::cout << m_className << "::GetVelocity: Velocity at "
              << PrintVec(x)
              //              << " = " << PrintVec(v) << "\n";
              << " = " << v[0] << ", " << v[1] << ", " << v[2] << "\n";
  }
  return true;
}

bool AvalancheMC::GetDiffusion(const Particle ptype, Medium* medium,
                               const std::array<double, 3>& e,
                               const std::array<double, 3>& b, double& dl,
                               double& dt) const {
  dl = 0.;
  dt = 0.;
  bool ok = false;
  if (ptype == Particle::Electron) {
    ok = medium->ElectronDiffusion(e[0], e[1], e[2], b[0], b[1], b[2], dl, dt);
  } else if (ptype == Particle::Hole) {
    ok = medium->HoleDiffusion(e[0], e[1], e[2], b[0], b[1], b[2], dl, dt);
  } else if (ptype == Particle::Ion || ptype == Particle::NegativeIon) {
    ok = medium->IonDiffusion(e[0], e[1], e[2], b[0], b[1], b[2], dl, dt);
  }
  return ok;
}

double AvalancheMC::GetAttachment(const Particle ptype, Medium* medium,
                                  const std::array<double, 3>& x,
                                  const std::array<double, 3>& e,
                                  const std::array<double, 3>& b) const {
  double eta = 0.;
  if (ptype == Particle::Electron) {
    m_sensor->ElectronAttachment(x[0], x[1], x[2], e[0], e[1], e[2], b[0], b[1],
                                 b[2], medium, m_useAttachmentMap, eta);
  } else {
    m_sensor->HoleAttachment(x[0], x[1], x[2], e[0], e[1], e[2], b[0], b[1],
                             b[2], medium, m_useAttachmentMap, eta);
  }
  return eta;
}

double AvalancheMC::GetIonDensity(const std::array<double, 3>& x) const {
  double rho = 0.;
  if (m_useDensityMap) {
    const auto nComponents = m_sensor->GetNumberOfComponents();
    for (size_t i = 0; i < nComponents; ++i) {
      auto cmp = m_sensor->GetComponent(i);
      if (!cmp->HasIonDensityMap()) continue;
      cmp->IonDensity(x[0], x[1], x[2], rho);
    }
  }
  return rho;
}

double AvalancheMC::GetNegativeIonDensity(
    const std::array<double, 3>& x) const {
  double rho = 0.;
  if (m_useDensityMap) {
    const auto nComponents = m_sensor->GetNumberOfComponents();
    for (size_t i = 0; i < nComponents; ++i) {
      auto cmp = m_sensor->GetComponent(i);
      if (!cmp->HasNegativeIonDensityMap()) continue;
      cmp->NegativeIonDensity(x[0], x[1], x[2], rho);
    }
  }
  return rho;
}

double AvalancheMC::GetTownsend(const Particle ptype, Medium* medium,
                                const std::array<double, 3>& x,
                                const std::array<double, 3>& e,
                                const std::array<double, 3>& b) const {
  double alpha = 0.;
  if (ptype == Particle::Electron) {
    m_sensor->ElectronTownsend(x[0], x[1], x[2], e[0], e[1], e[2], b[0], b[1],
                               b[2], medium, m_useTownsendMap, alpha);
  } else {
    m_sensor->HoleTownsend(x[0], x[1], x[2], e[0], e[1], e[2], b[0], b[1], b[2],
                           medium, m_useTownsendMap, alpha);
  }
  return alpha;
}

double AvalancheMC::AutomaticStep(const Particle ptype,
                                  const std::array<double, 3>& x,
                                  const double vmag, const double emag,
                                  const double temperature) const {
  double ds = std::numeric_limits<double>::max();
  // The scale on which the components resolve the field: element or
  // cell size of a map, electrode spacing of an analytic field, solids
  // of a geometry, a user function.
  const double hint = m_sensor->StepSizeHint(x[0], x[1], x[2]);
  if (hint > 0.) ds = hint;
  // The distance over which the field does a few eV of work on the
  // carrier: a hundred times m v^2 for electrons and holes (a hundred
  // collision times m v / (q E) times the drift speed, the scale over
  // which the swarm equilibrates: 1 um in the bulk of a silicon sensor,
  // 0.2 um in its gain layer, a few um in a GEM hole or RPC gap) and a
  // hundred times kT for ions (26 um at 1 kV/cm, 0.5 um at 50 kV/cm).
  // Both shrink where the field is high.
  if (emag > 0.) {
    if (ptype == Particle::Electron || ptype == Particle::Hole) {
      if (vmag > 0.) {
        constexpr double c1 = ElectronMass / (SpeedOfLight * SpeedOfLight);
        ds = std::min(ds, 100. * c1 * vmag * vmag / emag);
      }
    } else if (temperature > 0.) {
      ds = std::min(ds, 100. * BoltzmannConstant * temperature / emag);
    }
  }
  if (ds < std::numeric_limits<double>::max()) return ds;
  // Neither: a hundredth of the smallest finite dimension of the drift
  // area (e. g. a carrier in a field-free region), and 10 um if not even
  // that is defined.
  double xmin, ymin, zmin, xmax, ymax, zmax;
  if (m_sensor->GetArea(xmin, ymin, zmin, xmax, ymax, zmax)) {
    for (const double d : {xmax - xmin, ymax - ymin, zmax - zmin}) {
      if (d > 0. && std::isfinite(d)) ds = std::min(ds, 0.01 * d);
    }
  }
  return ds < std::numeric_limits<double>::max() ? ds : 0.001;
}

void AvalancheMC::AddDiffusion(const double step, const double dl,
                               const double dt, std::array<double, 3>& x,
                               const std::array<double, 3>& v) const {
  // Draw a random diffusion direction in the particle frame.
  const auto rt = RndmGaussians(0., dt);
  const std::array<double, 3> d = {step * RndmGaussian(0., dl), step * rt.first,
                                   step * rt.second};
  if (m_debug) {
    std::cout << m_className << "::AddDiffusion: Adding diffusion step "
              << PrintVec(d) << "\n";
  }
  // Compute the rotation angles to align diffusion and drift velocity vectors.
  const double vt = std::sqrt(v[0] * v[0] + v[1] * v[1]);
  double cphi = 1., sphi = 0.;
  double ctheta = 0., stheta = v[2] < 0. ? -1. : 1.;
  if (vt > Small) {
    const double vmag = std::sqrt(vt * vt + v[2] * v[2]);
    cphi = v[0] / vt;
    sphi = v[1] / vt;
    ctheta = vt / vmag;
    stheta = v[2] / vmag;
  }

  x[0] += cphi * ctheta * d[0] - sphi * d[1] - cphi * stheta * d[2];
  x[1] += sphi * ctheta * d[0] + cphi * d[1] - sphi * stheta * d[2];
  x[2] += stheta * d[0] + ctheta * d[2];
}

void AvalancheMC::Terminate(const std::array<double, 3>& x0, const double t0,
                            std::array<double, 3>& x1, double& t1) const {
  double dt = t1 - t0;
  // Calculate the (non-normalised) direction vector and distance.
  std::array<double, 3> dx = {x1[0] - x0[0], x1[1] - x0[1], x1[2] - x0[2]};
  double ds = Mag(dx);

  // If we are already within the requested distance to the boundary,
  // keep the original point; do not collapse to (x0, t0).
  if (ds <= BoundaryDistance || ds == 0.) {
    return;
  }

  const double invds = 1. / ds;
  for (std::size_t k = 0; k < 3; ++k) dx[k] *= invds;

  x1 = x0;
  t1 = t0;
  while (ds > BoundaryDistance) {
    dt *= 0.5;
    ds *= 0.5;
    std::array<double, 3> xm = x1;
    for (std::size_t k = 0; k < 3; ++k) xm[k] += dx[k] * ds;
    // Check if the mid-point is inside the drift medium and the drift area.
    double ex = 0., ey = 0., ez = 0.;
    int status = 0;
    Medium* medium = nullptr;
    m_sensor->ElectricField(xm[0], xm[1], xm[2], ex, ey, ez, medium, status);
    if (status == 0 && m_sensor->IsInArea(xm[0], xm[1], xm[2])) {
      x1 = xm;
      t1 += dt;
    }
  }
}

bool AvalancheMC::CheckStepCrossing(const std::array<double, 3>& x0,
                                    const double t0,
                                    std::array<double, 3>& x1, double& t1,
                                    int& status) const {
  const double ds = Dist(x0, x1);
  if (!(ds > 0.)) return false;
  std::array<double, 3> xc = x1;
  if (!m_sensor->CrossedInterface(x0[0], x0[1], x0[2], x1[0], x1[1], x1[2],
                                  xc[0], xc[1], xc[2])) {
    return false;
  }
  t1 = t0 + (t1 - t0) * Dist(x0, xc) / ds;
  x1 = xc;
  status = StatusLeftDriftMedium;
  return true;
}

void AvalancheMC::SampleBridgeCrossing(const std::array<double, 3>& x0,
                                       std::array<double, 3>& x1,
                                       const double t0, double& t1,
                                       const std::array<double, 3>& v,
                                       const double difl, const double dift,
                                       const double s) const {
  std::array<double, 3> amin, amax;
  if (!m_sensor->GetArea(amin[0], amin[1], amin[2], amax[0], amax[1], amax[2])) {
    return;
  }
  const double vmag = Mag(v);
  if (!(vmag > 0.)) return;
  for (size_t k = 0; k < 3; ++k) {
    double face = 0.;
    if (x1[k] < amin[k] && x0[k] >= amin[k]) {
      face = amin[k];
    } else if (x1[k] > amax[k] && x0[k] <= amax[k]) {
      face = amax[k];
    } else {
      continue;
    }
    const double ct2 = (v[k] / vmag) * (v[k] / vmag);
    const double sig2 = s * (difl * difl * ct2 + dift * dift * (1. - ct2));
    if (!(sig2 > 0.)) return;
    const double d0 = std::abs(x0[k] - face);
    const double d1 = std::abs(x1[k] - face);
    const double f = RndmBridgeHittingFraction(d0, d1, sig2);
    for (size_t j = 0; j < 3; ++j) x1[j] = x0[j] + f * (x1[j] - x0[j]);
    x1[k] = face;
    t1 = t0 + f * (t1 - t0);
    return;
  }
}

bool AvalancheMC::SampleBridgeExit(const std::array<double, 3>& x0,
                                   const std::array<double, 3>& x1,
                                   const std::array<double, 3>& v,
                                   const double difl, const double dift,
                                   const double s, double& fExit,
                                   std::array<double, 3>& xExit,
                                   int& axis, double& dFace) const {
  std::array<double, 3> amin, amax;
  if (!m_sensor->GetArea(amin[0], amin[1], amin[2], amax[0], amax[1], amax[2])) {
    return false;
  }
  // Direction cosines of the drift direction (axis of the
  // longitudinal diffusion).
  std::array<double, 3> u = {0., 0., 0.};
  const double vmag = Mag(v);
  if (vmag > 0.) {
    for (size_t k = 0; k < 3; ++k) u[k] = v[k] / vmag;
  }
  // Neglect exit probabilities below exp(-30) ~ 1e-13.
  constexpr double argMax = 30.;
  for (size_t k = 0; k < 3; ++k) {
    // Variance of the diffusion along this axis.
    const double ct2 = u[k] * u[k];
    const double sig2 = s * (difl * difl * ct2 + dift * dift * (1. - ct2));
    if (!(sig2 > 0.)) continue;
    // Test the two faces normal to this axis. Both endpoints are on
    // the inside, so the reflection-principle probability that the
    // bridge between them touched the face is exp(-2 d0 d1 / sig2).
    for (const double face : {amin[k], amax[k]}) {
      const double d0 = std::abs(x0[k] - face);
      const double d1 = std::abs(x1[k] - face);
      const double arg = 2. * d0 * d1 / sig2;
      if (arg > argMax) continue;
      if (RndmUniform() > std::exp(-arg)) continue;
      // The bridge touched this face. Sample the fraction of the step at
      // which it first did so -- the gain credited to this step and the
      // exit time both depend on it -- and place the exit point on the
      // face there.
      fExit = RndmBridgeHittingFraction(d0, d1, sig2);
      for (size_t j = 0; j < 3; ++j) {
        xExit[j] = x0[j] + fExit * (x1[j] - x0[j]);
      }
      xExit[k] = face;
      axis = k;
      dFace = face - x0[k];
      return true;
    }
  }
  return false;
}

bool AvalancheMC::ComputeGainLoss(const Particle ptype, size_t& w,
                                  std::vector<Point>& path, int& status,
                                  std::vector<Seed>& stack,
                                  const bool sc) const {
  if (ptype == Particle::Hole && !m_useMultiplicationHole) return false;

  const size_t nPoints = path.size();
  std::vector<double> alps, etas;

  // The integrals were accumulated step by step along the drift line.
  alps.resize(nPoints);
  etas.resize(nPoints);
  for (size_t i = 0; i < nPoints; ++i) {
    alps[i] = path[i].alpha;
    etas[i] = path[i].eta;
  }

  // Opposite-charge particle produced in the avalanche.
  Particle other = Particle::Electron;
  if (ptype == Particle::Electron) {
    other = sc ? Particle::Hole : Particle::Ion;
  }

  // Interpolate a point between path[i] and path[i+1].
  auto interpPoint = [&](const size_t idx, const double f1) {
    const double f0 = 1. - f1;
    Point p;
    p.x = f0 * path[idx].x + f1 * path[idx + 1].x;
    p.y = f0 * path[idx].y + f1 * path[idx + 1].y;
    p.z = f0 * path[idx].z + f1 * path[idx + 1].z;
    p.t = f0 * path[idx].t + f1 * path[idx + 1].t;
    return p;
  };

  // Number of carriers in the group; losses persist along the line.
  std::size_t ne = w;
  // Loop over the drift line.
  for (size_t i = 0; i < nPoints - 1; ++i) {
    // Guard against non-finite integrals (a NaN passes all range
    // checks downstream and ends up as a huge ionisation count).
    if (!std::isfinite(alps[i]) || !std::isfinite(etas[i])) {
      std::cerr << m_className + "::ComputeGainLoss: Non-finite gain/loss "
                << "integral; skipping the step.\n";
      continue;
    }
    // No gain or loss, skip the step.
    if (alps[i] < Small && etas[i] < Small) continue;

    // Subdivide the step such that the gain and loss probabilities
    // per substep stay small; creation positions are then resolved
    // at the level of a substep.
    const double nSub = std::ceil((alps[i] + etas[i]) / m_gainStepMax);
    const int nDiv = std::max(static_cast<int>(std::min(nSub, 1.e8)), 1);
    // Attachment probability of a carrier over a substep.
    const double q = std::max(etas[i] / nDiv, 0.);
    const double patt = -std::expm1(-q);
    // Apportion the ionisation integral among the substeps according
    // to the local Townsend coefficient, such that the creation
    // positions follow the actual ionisation profile even if the
    // field varies strongly within the step. The sum of the substep
    // integrals is kept equal to the integral over the step.
    const int stride = (nDiv + 31) / 32;
    std::vector<double> prof;
    double norm = nDiv;
    if (nDiv > 1 && alps[i] > 0.) {
      const int nProbe = (nDiv + stride - 1) / stride;
      prof.assign(nProbe, 0.);
      norm = 0.;
      for (int m = 0; m < nProbe; ++m) {
        const double f1 = std::min((m + 0.5) * stride, double(nDiv)) / nDiv;
        const Point pm = interpPoint(i, f1);
        std::array<double, 3> x = {pm.x, pm.y, pm.z};
        std::array<double, 3> e, b;
        Medium* medium = nullptr;
        if (GetField(x, e, b, medium) == 0) {
          prof[m] = std::max(GetTownsend(ptype, medium, x, e, b), 0.);
        }
        norm += prof[m] * std::min(stride, nDiv - m * stride);
      }
      if (!(norm > 0.)) {
        // Fall back to a uniform distribution over the step.
        prof.clear();
        norm = nDiv;
      }
    }
    // Loop over the substeps.
    for (int j = 0; j < nDiv; ++j) {
      // Ionisation integral for this substep.
      const double p =
          std::max(alps[i], 0.) * (prof.empty() ? 1. : prof[j / stride]) / norm;
      // Sample the number of ionisations by the carriers in the group.
      // First-generation ionisations are Poisson distributed;
      // descendants multiply along their own drift lines.
      const auto gain = static_cast<std::size_t>(RndmPoisson(ne * p));
      const std::size_t loss = SampleBinomial(ne, patt);
      // Create electron-hole (or electron-ion) pairs, co-located at
      // positions sampled within the substep. The new carriers are
      // re-drifted (and further multiplied) from their creation points.
      std::size_t nNew = gain;
      while (nNew > 0) {
        const std::size_t wNew = std::min(nNew, w);
        const double f1 = (j + RndmUniform()) / nDiv;
        const Point pNew = interpPoint(i, f1);
        stack.push_back(MakeSeed(pNew, ptype, wNew));
        stack.push_back(MakeSeed(pNew, other, wNew));
        nNew -= wNew;
      }
      // Check if the group has survived.
      if (loss >= ne) {
        status = StatusAttached;
        path.resize(i + 2);
        path[i + 1] = interpPoint(i, (j + 0.5) / nDiv);
        return true;
      }
      ne -= loss;
    }
  }

  // Record the number of carriers that survived attachment.
  w = ne;
  return true;
}

void AvalancheMC::MergeParticles(int desiredNeighbours,
                                 const double radius) {
  if (desiredNeighbours < 1) {
    std::cerr << m_className + "::MergeParticles: "
              << "Desired neighbours to merge can't be 0 or negative.\n";
    return;
  }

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

      std::array<double, 3> e = {0., 0., 0.};
      std::array<double, 3> b = {0., 0., 0.};
      Medium* m = nullptr;
      int status = GetField(p.x, e, b, m);
      if (status != 0) {
        std::cerr << m_className + "::MergeParticles: "
                  << PrintVec(p.x) + " is not in a valid drift region.\n";
        continue;
      }
      GetVelocity(Particle::Electron, m, p.x, e, b, p.v);

      sp.push_back(p);
    }
  }
  m_electrons.clear();
  CreateSuperParticles(sp, desiredNeighbours, m_mergeScheme, m_sensor,
                       radius, m_debug);
  for (const auto& p : sp) AddElectron(p.x[0], p.x[1], p.x[2], p.t, p.w);

  sp.clear();
  for (const auto& hole : m_holes) {
    if (hole.status == StatusAlive || hole.status == StatusOutsideTimeWindow) {
      SuperParticle p;

      p.x[0] = hole.path.back().x;
      p.x[1] = hole.path.back().y;
      p.x[2] = hole.path.back().z;
      p.t = hole.path.back().t;
      p.w = hole.weight;

      std::array<double, 3> e = {0., 0., 0.};
      std::array<double, 3> b = {0., 0., 0.};
      Medium* m = nullptr;
      int status = GetField(p.x, e, b, m);
      if (status != 0) {
        std::cerr << m_className + "::MergeParticles: "
                  << PrintVec(p.x) + " is not in a valid drift region.\n";
        continue;
      }
      GetVelocity(Particle::Hole, m, p.x, e, b, p.v);

      sp.push_back(p);
    }
  }
  m_holes.clear();
  CreateSuperParticles(sp, desiredNeighbours, m_mergeScheme, m_sensor,
                       radius, m_debug);
  for (const auto& p : sp) AddHole(p.x[0], p.x[1], p.x[2], p.t, p.w);

  sp.clear();
  for (const auto& ion : m_ions) {
    if (ion.status == StatusAlive || ion.status == StatusOutsideTimeWindow) {
      SuperParticle p;

      p.x[0] = ion.path.back().x;
      p.x[1] = ion.path.back().y;
      p.x[2] = ion.path.back().z;
      p.t = ion.path.back().t;
      p.w = ion.weight;

      std::array<double, 3> e = {0., 0., 0.};
      std::array<double, 3> b = {0., 0., 0.};
      Medium* m = nullptr;
      int status = GetField(p.x, e, b, m);
      if (status != 0) {
        std::cerr << m_className + "::MergeParticles: "
                  << PrintVec(p.x) + " is not in a valid drift region.\n";
        continue;
      }
      GetVelocity(Particle::Ion, m, p.x, e, b, p.v);

      sp.push_back(p);
    }
  }
  m_ions.clear();
  CreateSuperParticles(sp, desiredNeighbours, m_mergeScheme, m_sensor,
                       radius, m_debug);
  for (const auto& p : sp) AddIon(p.x[0], p.x[1], p.x[2], p.t, p.w);

  sp.clear();
  for (const auto& negativeIon : m_negativeIons) {
    if (negativeIon.status == StatusAlive ||
        negativeIon.status == StatusOutsideTimeWindow) {
      SuperParticle p;

      p.x[0] = negativeIon.path.back().x;
      p.x[1] = negativeIon.path.back().y;
      p.x[2] = negativeIon.path.back().z;
      p.t = negativeIon.path.back().t;
      p.w = negativeIon.weight;

      std::array<double, 3> e = {0., 0., 0.};
      std::array<double, 3> b = {0., 0., 0.};
      Medium* m = nullptr;
      int status = GetField(p.x, e, b, m);
      if (status != 0) {
        std::cerr << m_className + "::MergeParticles: "
                  << PrintVec(p.x) + " is not in a valid drift region.\n";
        continue;
      }
      GetVelocity(Particle::NegativeIon, m, p.x, e, b, p.v);

      sp.push_back(p);
    }
  }
  m_negativeIons.clear();
  CreateSuperParticles(sp, desiredNeighbours, m_mergeScheme, m_sensor,
                       radius, m_debug);
  for (const auto& p : sp) AddNegativeIon(p.x[0], p.x[1], p.x[2], p.t, p.w);
}

void AvalancheMC::ComputeSignal(const double q,
                                const std::vector<Point>& path) const {
  const size_t nPoints = path.size();
  if (nPoints < 2) return;

  std::vector<double> ts;
  std::vector<std::array<double, 3>> xs;

  for (const auto& p : path) {
    ts.push_back(p.t);
    xs.push_back({p.x, p.y, p.z});
  }

  if (m_useWeightingPotential) {
    m_sensor->AddSignalWeightingPotential(q, ts, xs);
  } else {
    constexpr bool integrate = false;
    m_sensor->AddSignalWeightingField(q, ts, xs, integrate);
  }
}

void AvalancheMC::ComputeInducedCharge(const double q,
                                       const std::vector<Point>& path) const {
  if (path.size() < 2) return;
  const auto& p0 = path.front();
  const auto& p1 = path.back();
  m_sensor->AddInducedCharge(q, p0.x, p0.y, p0.z, p1.x, p1.y, p1.z);
}

void AvalancheMC::PrintError(const std::string& fcn, const std::string& par,
                             const Particle ptype,
                             const std::array<double, 3>& x) const {
  const std::string ehi = ptype == Particle::Electron ? "electron"
                          : ptype == Particle::Hole   ? "hole"
                                                      : "ion";
  std::cerr << m_className + "::" + fcn + ": Error calculating " + ehi + " "
            << par + " at " + PrintVec(x) << ".\n";
}

double AvalancheMC::LocateDiscontinuity(const std::array<double, 3>& xa,
                                        const std::array<double, 3>& ea,
                                        const std::array<double, 3>& xb,
                                        const std::array<double, 3>& eb) const {
  const double dE = Dist(ea, eb);
  if (dE <= 0.05 * std::max(Mag(ea), Mag(eb))) return -1.;
  double fLo = 0., fHi = 1.;
  bool discontinuous = false;
  constexpr int nBisect = 8;
  for (int it = 0; it < nBisect; ++it) {
    const double fm = 0.5 * (fLo + fHi);
    std::array<double, 3> xm, em, bm;
    for (size_t k = 0; k < 3; ++k) xm[k] = xa[k] + fm * (xb[k] - xa[k]);
    Medium* mm = nullptr;
    if (GetField(xm, em, bm, mm) != 0) break;
    const double dma = Dist(em, ea);
    const double dmb = Dist(em, eb);
    // Smooth variation: the midpoint field lies in between.
    if (it == 0 && std::min(dma, dmb) > 0.1 * dE) break;
    discontinuous = true;
    if (dma <= dmb) {
      fLo = fm;
    } else {
      fHi = fm;
    }
  }
  return discontinuous ? 0.5 * (fLo + fHi) : -1.;
}

void AvalancheMC::ComputeAlphaEtaStep(const Particle ptype,
                                      const std::array<double, 3>& x0,
                                      const std::array<double, 3>& v0,
                                      const double dt, double& aint,
                                      double& eint) const {
  constexpr size_t nG = 6;
  auto tg = Numerics::GaussLegendreNodes6();
  auto wg = Numerics::GaussLegendreWeights6();

  const double vmag = Mag(v0);
  aint = 0.;
  eint = 0.;
  // Skip zero-length steps (e. g. collapsed to the starting point
  // when terminating a drift line at a boundary); the diffusion
  // correction below would otherwise divide by zero.
  if (!(vmag * dt > 0.)) return;

  for (size_t j = 0; j < nG; ++j) {
    const double f = 0.5 * (1. + tg[j]);

    std::array<double, 3> x;
    for (size_t k = 0; k < 3; ++k) x[k] = x0[k] + f * dt * v0[k];

    std::array<double, 3> e, b;
    Medium* medium = nullptr;
    if (GetField(x, e, b, medium) != 0) continue;

    const double alpha = GetTownsend(ptype, medium, x, e, b);
    aint += wg[j] * alpha;

    if (m_useAttachment) {
      double eta = GetAttachment(ptype, medium, x, e, b);
      // A negative value is a rate per unit time; convert it to a
      // coefficient per unit path length, as the
      // integral below is taken over the path length.
      if (eta < 0.) eta = std::abs(eta) / vmag;
      eint += wg[j] * eta;
    }
  }

  const double ds = vmag * dt;
  aint *= 0.5 * ds;
  eint *= 0.5 * ds;

  if (m_debug) {
    std::cout << m_className << "::ComputeAlphaEtaStep: Step from "
              << PrintVec(x0) << " over dt = " << dt << ":\n";
    std::cout << "    Integrated alpha = " << aint << ", eta = " << eint
              << "\n";
  }
}

void AvalancheMC::Print() const {
  std::cout << m_className << "::Print:\n";
  if (!m_sensor) {
    std::cout << "    Sensor:          not set. Which transport parameters "
              << "come from a map\n"
              << "                     cannot be determined without one.\n";
  } else {
    std::cout << "    Sensor:          " << m_sensor->GetNumberOfComponents()
              << " component(s), " << m_sensor->GetNumberOfElectrodes()
              << " electrode(s)\n";
  }

  std::cout << "    Stepping:        ";
  switch (m_stepModel) {
    case StepModel::FixedTime:
      std::cout << "fixed time steps of " << m_tMc << " ns\n";
      break;
    case StepModel::FixedDistance:
      std::cout << "fixed distance steps of " << m_dMc << " cm\n";
      break;
    case StepModel::Automatic:
      std::cout << "automatic (component hint; a few eV of work by the "
                << "field; else 1% of the drift area, else 10 um)\n";
      break;
    case StepModel::UserDistance:
      std::cout << "distance from a user-supplied function\n";
      break;
  }
  std::cout << "                     at most " << m_maxDriftSteps
            << " steps per drift line\n";
  std::cout << "    Trajectory:      ";
  std::printf("Heun steps (target accuracy %g)\n", m_epsStep);

  auto onOff = [](const bool on) { return on ? "on" : "off"; };
  std::printf("    %-16s %-3s  (within-step exits from the Brownian bridge:"
              " %s)\n", "Diffusion:", onOff(m_useDiffusion),
              onOff(m_useBridge));
  std::printf("    %-16s %-3s  (holes: %s), max gain/loss per substep %g\n",
              "Multiplication:", onOff(m_useMultiplication),
              onOff(m_useMultiplicationHole), m_gainStepMax);
  std::printf("    %-16s %-3s\n", "Attachment:", onOff(m_useAttachment));
  std::printf("    %-16s %-3s", "Recombination:", onOff(m_useRecombination));
  if (m_useRecombination) {
    // Switched on but with a zero coefficient it does nothing, which is the
    // default and is easily mistaken for recombination being simulated.
    std::printf("  (coefficient %g cm3/ns%s)", m_alphaRecombination,
                m_alphaRecombination > 0. ? "" : " - has no effect");
  }


  // For each transport parameter, report whether a map is requested and
  // whether any of the components actually provides one.
  std::cout << "    Transport parameters:\n";
  const std::size_t nComponents =
      m_sensor ? m_sensor->GetNumberOfComponents() : 0;
  auto source = [&](const std::string& name, const bool useMap,
                    bool (Component::*has)() const) {
    std::string provider;
    for (std::size_t i = 0; i < nComponents; ++i) {
      const auto cmp = m_sensor->GetComponent(i);
      if (cmp && (cmp->*has)()) {
        provider = cmp->GetName();
        break;
      }
    }
    std::printf("      %-14s ", name.c_str());
    if (!useMap) {
      std::cout << "from the medium (map not requested)\n";
    } else if (provider.empty()) {
      std::cout << "from the medium (requested, but no component provides "
                << "a map)\n";
    } else {
      std::cout << "from a map      (provided by " << provider << ")\n";
    }
  };
  source("velocity", m_useVelocityMap, &Component::HasVelocityMap);
  source("mobility", m_useMobilityMap, &Component::HasMobilityMap);
  source("Townsend", m_useTownsendMap, &Component::HasTownsendMap);
  source("attachment", m_useAttachmentMap, &Component::HasAttachmentMap);
  source("ion density", m_useDensityMap, &Component::HasIonDensityMap);

  std::printf("    %-16s %-3s", "Signal:", onOff(m_doSignal));
  if (m_doSignal) {
    std::printf("  from the weighting %s\n",
                m_useWeightingPotential ? "potential" : "field");
    std::printf("    %-16s %-3s  scaling factors e/h/ion: %g / %g / %g\n", "",
                "", m_scaleE, m_scaleH, m_scaleI);
  } else {
    std::printf("\n");
  }
  std::printf("    %-16s %-3s\n", "Induced charge:", onOff(m_doInducedCharge));

  std::cout << "    Time window:     ";
  if (m_hasTimeWindow) {
    std::cout << m_tMin << " - " << m_tMax << " ns\n";
  } else {
    std::cout << "not set\n";
  }
  std::cout << "    Avalanche limit: ";
  if (m_sizeCut > 0) {
    std::cout << m_sizeCut << " carriers\n";
  } else {
    std::cout << "none\n";
  }
  std::cout << "    Drift lines:     "
            << (m_storeDriftLines ? "stored" : "end points only") << "\n";
  std::cout << "    Threads:         " << m_nThreads << "\n";
}

void AvalancheMC::EnableMultithreading(const unsigned nThreads) {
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
}
}  // namespace Garfield
