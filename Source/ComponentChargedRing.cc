#include "Garfield/ComponentChargedRing.hh"

#if defined(_OPENMP)
#include <omp.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>

#include "Garfield/EllipticIntegrals.hh"
#include "Garfield/Exceptions.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/Medium.hh"
#include "Math/IFunction.h"
#include "Math/Integrator.h"
#include "TMath.h"

namespace {

void EvalPoly2(double x, double& r1, double& r2) {

  // Power-series coefficients.
  constexpr size_t nTaylorOrder = 11;
  constexpr std::array<double, nTaylorOrder> ellipticKCoeffs = {{
      1.0,
      0.25,
      9.0 / 64.0,
      25.0 / 256.0,
      1225.0 / 16384.0,
      3969.0 / 65536.0,
      53361.0 / 1048576.0,
      184041.0 / 4194304.0,
      41409225.0 / 1073741824.0,
      147744025.0 / 4294967296.0,
      2133423721.0 / 68719476736.0}};
  constexpr std::array<double, nTaylorOrder> ellipticECoeffs = {{
      1.0,
      -0.25,
      -3.0 / 64.0,
      -5.0 / 256.0,
      -175.0 / 16384.0,
      -441.0 / 65536.0,
      -4851.0 / 1048576.0,
      -14157.0 / 4194304.0,
      -2760615.0 / 1073741824.0,
      -8690825.0 / 4294967296.0,
      -112285459.0 / 68719476736.0}};

  r1 = ellipticKCoeffs[nTaylorOrder - 1];
  r2 = ellipticECoeffs[nTaylorOrder - 1];
  for (int i = nTaylorOrder - 2; i >= 0; --i) {
    r1 = r1 * x + ellipticKCoeffs[i];
    r2 = r2 * x + ellipticECoeffs[i];
  }
}

/// Integrands of correction factors
struct IntegrandRFunc : public ROOT::Math::IGenFunction {
  double r, rho, z, z0, d, a;

  double DoEval(double k) const override {
    if (k * d == 0.0) return 0.0;

    const double J0Rho = TMath::BesselJ0(k * rho);
    const double J1R = TMath::BesselJ1(k * r);
    const double sD = -std::expm1(-2.0 * k * d);
    const double sZ = -std::expm1(-2.0 * k * z);
    const double sZ0 = -std::expm1(-2.0 * k * z0);

    // exp[-k*d(2*n+1)]sinh(k*z)sinh(k*z0) / sinh(k*d)
    //  = 0.5*exp(-k*a)[1 - exp(-2*k*z)][1 - exp(-2*k*z0)] / [1 - exp(-2*k*d)]
    const double fR = 0.5 * std::exp(-k * a) * sZ * sZ0 / sD;

    return k * fR * J1R * J0Rho;
  }

  ROOT::Math::IGenFunction* Clone() const override {
    return new IntegrandRFunc(*this);
  }
};

struct IntegrandZFunc : public ROOT::Math::IGenFunction {
  double r, rho, z, z0, d, a;

  double DoEval(double k) const override {
    if (k * d == 0.0) return 0.0;

    const double J0R = TMath::BesselJ0(k * r);
    const double J0Rho = TMath::BesselJ0(k * rho);
    const double sD = -std::expm1(-2.0 * k * d);
    const double cZ = 1.0 + std::exp(-2.0 * k * z);
    const double sZ0 = -std::expm1(-2.0 * k * z0);

    // exp[-k*d(2*n+1)]cosh(k*z)sinh(k*z0) / sinh(k*d)
    //   = 0.5*exp(-k*a)[1 + exp(-2*k*z)][1 - exp(-2*k*z0)] / [1 - exp(-2*k*d)]
    const double fZ = 0.5 * std::exp(-k * a) * cZ * sZ0 / sD;

    return k * fZ * J0R * J0Rho;
  }

  ROOT::Math::IGenFunction* Clone() const override {
    return new IntegrandZFunc(*this);
  }
};

}  // namespace

namespace Garfield {

ComponentChargedRing::ComponentChargedRing() : Component("ChargedRing") {}

void ComponentChargedRing::SetMedium(Medium* medium) {
  if (!medium) throw Exception("Medium can't be nullptr");
  m_medium = medium;
  const double eps = m_medium->GetDielectricConstant();
  m_q0 = ElementaryCharge / (TwoPi * FourPiEpsilon0 * eps);
}

Medium* ComponentChargedRing::GetMedium(const double x, const double y,
                                        const double z) {
  if (!m_hasArea) return Component::GetMedium(x, y, z);
  return InArea(x, y, z) ? m_medium : nullptr;
}

void ComponentChargedRing::ElectricField(const double x, const double y,
                                         const double z, double& ex, double& ey,
                                         double& ez, Medium*& m, int& status) {
  m = GetMedium(x, y, z);
  if (!m) {
    status = -6;
    return;
  }

  status = m->IsDriftable() ? 0 : -5;

  if (!m_bCentreSet) {
    std::cerr << m_className << "::ElectricField: Centre not set.\n";
    return;
  }

  // assume cylindrical axis is y rather than z
  const double dx = x - m_centre[0];
  const double dz = z - m_centre[1];
  const double r = std::sqrt(dx * dx + dz * dz);

  double eFieldR = 0.0;
  ey = 0.0;

  if (m_useParallel) {
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) reduction(+ : eFieldR, ey)
#endif
    for (int i = 0; i < static_cast<int>(m_nRings); ++i) {
      const auto& ring = m_vRings[i];
      double eY_temp = 0.0;
      double eR_temp = 0.0;
      GetChargedRingField(ring, r, y, eY_temp, eR_temp);
      eFieldR += eR_temp;
      ey += eY_temp;
    }
  } else {
    // Fallback: sequential
    for (const auto& ring : m_vRings) {
      double eY_temp = 0.0;
      double eR_temp = 0.0;
      GetChargedRingField(ring, r, y, eY_temp, eR_temp);
      eFieldR += eR_temp;
      ey += eY_temp;
    }
  }

  // Convert field from cylindrical to Cartesian coordinates.
  const double r_inv = r == 0. ? 0. : 1. / r;
  ex = eFieldR * dx * r_inv;
  ez = eFieldR * dz * r_inv;
}

void ComponentChargedRing::ElectricField(const double x, const double y,
                                         const double z, double& ex, double& ey,
                                         double& ez, double& v, Medium*& m,
                                         int& status) {
  m = GetMedium(x, y, z);
  if (!m) {
    if (m_debug) {
      std::cout << m_className << "::ElectricField: No medium at (" << x << ", "
                << y << ", " << z << ").\n";
    }
    status = -6;
    return;
  }

  if (m->IsDriftable()) {
    status = 0;
  } else {
    status = -5;
  }

  ElectricField(x, y, z, ex, ey, ez, m, status);
  v = 0.;
}

bool ComponentChargedRing::GetBoundingBox(double& xmin, double& ymin,
                                          double& zmin, double& xmax,
                                          double& ymax, double& zmax) {
  if (!m_hasArea) {
    return Component::GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax);
  }
  xmin = m_xmin[0];
  ymin = m_xmin[1];
  zmin = m_xmin[2];
  xmax = m_xmax[0];
  ymax = m_xmax[1];
  zmax = m_xmax[2];
  return true;
}

void ComponentChargedRing::SetArea(const double xmin, const double ymin,
                                   const double zmin, const double xmax,
                                   const double ymax, const double zmax) {
  m_xmin[0] = std::min(xmin, xmax);
  m_xmin[1] = std::min(ymin, ymax);
  m_xmin[2] = std::min(zmin, zmax);
  m_xmax[0] = std::max(xmin, xmax);
  m_xmax[1] = std::max(ymin, ymax);
  m_xmax[2] = std::max(zmin, zmax);
  m_hasArea = true;
}

void ComponentChargedRing::UnsetArea() {
  m_xmin.fill(0.);
  m_xmax.fill(0.);
  m_hasArea = false;
}

void ComponentChargedRing::Reset() {
  UnsetArea();
  m_medium = nullptr;
  m_bCentreSet = false;
  ClearActiveRings();
}

void ComponentChargedRing::GetEllipticIntegrals(double x, double& K,
                                                double& E) const {
  // from x = 0 to 10 it is in steps of 1e-3. From 10 to 1e4 in steps of 1. Then
  // in steps of 1000 until 1e7.

  std::size_t arg;
  double invStep;

  if (x < 1.e1) {
    invStep = 1000.;
    arg = static_cast<int>(x * invStep);
  } else if (x < 1.e4) {
    invStep = 1.;
    arg = static_cast<int>(x - 10.) + 10000;
  } else if (x < 1.e7) {
    invStep = 0.001;
    arg = static_cast<int>((x - 1e4) * invStep) + 19990;
  } else {
    if (m_debug) {
      std::cerr << m_className
                << "::GetEllipticIntegrals: Value not included in list.\n";
    }
    K = m_elliptic.back()[1];
    E = m_elliptic.back()[2];
    return;
  }
  if (arg + 1 > static_cast<int>(elliptic_size)) {
    std::cerr << m_className << "::GetEllipticIntegrals: value out of range\n";
    return;
  }
  // Linear interpolation:
  const std::array<double, 3>& ell_arg = m_elliptic[arg];
  const std::array<double, 3>& ell_arg1 = m_elliptic[arg + 1];
  const double f = (x - ell_arg[0]) * invStep;
  K = ell_arg[1] + f * (ell_arg1[1] - ell_arg[1]);
  E = ell_arg[2] + f * (ell_arg1[2] - ell_arg[2]);
}



void ComponentChargedRing::GetEllipticIntegralsTaylor(const double x, 
                                                      double& K,
                                                      double& E) {
  // Horner evaluation: P(x) = a0 + a1 x + ... + aN x^N
  const double xm = -std::max(x, 0.0);

  double polyK, polyE;
  EvalPoly2(xm, polyK, polyE);

  constexpr double factor = 0.5 * Pi;
  K = factor * polyK;
  E = factor * polyE;
}

bool ComponentChargedRing::AddChargedRing(const double x, const double y,
                                          const double z, const double N) {
  if (m_mirrRings && (y <= 0 || y >= m_d)) return false;

  const double dx = x - m_centre[0];
  const double dz = z - m_centre[1];
  const double r = std::sqrt(dx * dx + dz * dz);

  const double q = N * m_q0;
  bool mirrorRing = false;

  CheckNearbyRings(Ring(y, r, q, mirrorRing));

  // Adding mirror rings
  if (m_nMirror == 0) return true;
  mirrorRing = true;

  CheckNearbyRings(Ring(-y, r, -q, mirrorRing));

  for (unsigned int n = 1; n <= m_nMirror; ++n) {
    const double shift = 2.0 * n * m_d;
    for (double s : {-1.0, +1.0}) {
      CheckNearbyRings(Ring(y + s * shift, r, q, mirrorRing));
      CheckNearbyRings(Ring(-y + s * shift, r, -q, mirrorRing));
    }
  }

  m_nRings = m_vRings.size();
#if defined(_OPENMP)
  const std::size_t minRingsPerThread = 1e3;
  const int nThreads = omp_get_max_threads();
  m_useParallel =
      (m_nRings >= minRingsPerThread * static_cast<std::size_t>(nThreads));
#else
  m_useParallel = false;
#endif

  return true;
}

void ComponentChargedRing::CheckNearbyRings(const Ring& ring) {
  if (m_checkedNearbyRings) {
    int idx = 0;
    double tolerance = !m_fdSpacingTolerance ? m_dSpacingTolerance
                                             : m_fdSpacingTolerance(ring.z);

    for (auto& existing : m_vRings) {
      if (std::abs(existing.z - ring.z) < tolerance &&
          std::abs(existing.r - ring.r) < tolerance) {
        existing.charge += ring.charge;

        // factor of 0.1 allows for the smearing of charge
        if (std::abs(existing.charge) < 0.1 * m_q0) {
          if (m_debug) {
            std::cout << m_className
                      << "::CheckNearbyRings: Deleted ring of charge 0 at r = "
                      << ring.r << ", z = " << ring.z << ".\n";
          }
          m_vRings[idx] = m_vRings.back();
          m_vRings.pop_back();
        }
        return;
      }
      ++idx;
    }
  }
  // not found → insert
  m_vRings.push_back(ring);
  if (m_debug) {
    std::cout << m_className << "::CheckNearbyRings: Added ring of charge "
              << ring.charge << " at r = " << ring.r << ", z = " << ring.z
              << ".\n";
  }
}

void ComponentChargedRing::GetChargedRingField(
    const ComponentChargedRing::Ring& ring, double r, double z, double& eFieldZ,
    double& eFieldR) const {
  // field called exactly on a ring
  // This will cause the interpolation spiking but should almost never happen
  // as the field will rarely be called exactly on the charge
  // except when plotting.
  const double ring_r = ring.r;
  const double ring_z = ring.z;
  if (r == ring_r && z == ring_z) {
    eFieldZ = 0.;
    eFieldR = 0.;
    return;
  }

  double tolerance = !m_fdSpacingTolerance ? m_dSpacingTolerance
                                           : m_fdSpacingTolerance(ring_z);
  if (ring_r > tolerance) {
    // charged ring
    if (std::abs(r - ring_r) < m_dSelfFieldTolerance &&
        std::abs(z - ring_z) < m_dSelfFieldTolerance) {
      double offsetR = (r > ring_r ? 1.01 : -1.01) * m_dSelfFieldTolerance;
      double offsetZ = (z > ring_z ? 1.01 : -1.01) * m_dSelfFieldTolerance;
      r = ring_r + offsetR;
      z = ring_z + offsetZ;
    }

    double dz = z - ring_z;  //< I double-checked that's the right sign

    const double dr = r - ring_r;                // 1
    const double r_sum = r + ring_r;             // 1
    double dz2 = dz * dz;                        // 1
    const double a2 = r_sum * r_sum + dz2;       // 1
    const double b2 = dr * dr + dz2;             // 1
    const double b = std::sqrt(b2);              // 1
    const double c2 = dr * r_sum - dz2;          // 2

    // parameter for elliptic integrals
    //< x < 0, i.e. never near x = 1 (singularity)
    const double x = r > Small ? 4. * r * ring_r / b2 : 0.;

    // calculation of elliptic integrals and fields (up to prefactor)
    double EllE, EllK;
    // For x < 0.8: use fast Taylor; otherwise use table lookup
    if (x < 0.8) {
      GetEllipticIntegralsTaylor(x, EllK, EllE);
    } else {
      GetEllipticIntegrals(x, EllK, EllE);
    }
    double charge_over_a2b = 2. * ring.charge / (a2 * b);
    eFieldZ = EllE * 2. * dz * charge_over_a2b;
    // if ri = 0?
    if (r < Small) {
      eFieldR = 0.;
    } else {
      eFieldR = (c2 * EllE + a2 * EllK) * charge_over_a2b / r;
    }
    if (m_corrFactor && !ring.mirror)
      EvaluateCorrFactor(ring, r, z, eFieldZ, eFieldR);
    return;
  }

  // coulomb ball
  if (r > m_dSelfFieldTolerance ||
      std::abs(z - ring_z) > m_dSelfFieldTolerance) {
    GetCoulombBallField(ring, r, z, eFieldZ, eFieldR);
    return;
  }
  double offsetR = 1.01 * m_dSelfFieldTolerance;
  double offsetZ = (z > ring_z ? 1.01 : -1.01) * m_dSelfFieldTolerance;
  GetCoulombBallField(ring, offsetR, ring_z + offsetZ, eFieldZ, eFieldR);
  if (m_corrFactor && !ring.mirror)
    EvaluateCorrFactor(ring, r, z, eFieldZ, eFieldR);
  return;
}

void ComponentChargedRing::GetCoulombBallField(
    const ComponentChargedRing::Ring& ring, const double r, const double z,
    double& eFieldZ, double& eFieldR) {
  const double d = std::sqrt((z - ring.z) * (z - ring.z) + r * r);
  const double f = TwoPi * ring.charge / (d * d * d);

  eFieldR = f * r;
  eFieldZ = f * (z - ring.z);
}

bool ComponentChargedRing::GetVoltageRange(double& vmin, double& vmax) {
  if (m_debug) std::cout << "GetVoltageRange not implemented.\n";
  vmin = 0.;
  vmax = vmin;
  return false;
}

void ComponentChargedRing::UpdatePeriodicity() {
  if (m_debug) {
    std::cerr << m_className << "::UpdatePeriodicity:\n"
              << "    Periodicities are not supported.\n";
  }
}

void ComponentChargedRing::EnableParallelPlate(const double d,
                                               unsigned const int nMirror,
                                               const bool corrFactor) {
  if (d <= 0) {
    std::cerr << m_className << "::EnableParallelPlate:\n"
              << "    ParallelPlate not set!\n"
              << "    d can only be larger then zero.\n";
    return;
  }

  if (nMirror <= 0) {
    std::cerr << m_className << "::EnableParallelPlate:\n"
              << "    ParallelPlate not set!\n"
              << "    nMirror can only be larger then zero.\n";
    return;
  }

  m_mirrRings = true;
  m_d = d;
  m_nMirror = nMirror;
  m_corrFactor = corrFactor;

  std::cerr << m_className << "::EnableParallelPlate:\n"
            << "    Parallel plate for y in (" << 0 << "," << d << ") cm.\n"
            << "    Using " << 4 * m_nMirror + 1 << " mirror charges.\n";
  return;
}

void ComponentChargedRing::EvaluateCorrFactor(
    const ComponentChargedRing::Ring& ring, double r, double z, double& eFieldZ,
    double& eFieldR) const {
  using namespace ROOT::Math;

  if (z < 0. || z > m_d) {
    if (m_debug) {
      std::cerr << m_className << "::EvaluateCorrFactor:\n"
                << "    Evaluation point outside the parallel plate gap.\n";
    }
    return;
  }

  // kGAUSS is adaptive and MathCore native, non-native options (e.g. kADAPTIVE)
  // are only thread-safe if `ROOT::EnableThreadSafety()` has been called
  thread_local IntegratorOneDim integrate(IntegrationOneDim::kGAUSS);
  integrate.SetRelTolerance(m_precision);

  // Decay rate of the integrands
  const double a = 2. * (m_nMirror + 1) * m_d - (z + ring.z);

  thread_local IntegrandRFunc funcR;
  funcR.r = r;
  funcR.rho = ring.r;
  funcR.z = z;
  funcR.z0 = ring.z;
  funcR.d = m_d;
  funcR.a = a;

  thread_local IntegrandZFunc funcZ;
  funcZ.r = r;
  funcZ.rho = ring.r;
  funcZ.z = z;
  funcZ.z0 = ring.z;
  funcZ.d = m_d;
  funcZ.a = a;

  double kRMax, kZMax;
  GetkBound(a, std::abs(ring.charge), kZMax, kRMax);

  // GaussIntegrator::Status() only reports whether Integral() was called,
  // not whether it converged, so compare the error estimate instead.
  auto warnIfNotConverged = [&](const double result, const char* which) {
    if (!m_debug) return;
    if (integrate.Error() > m_precision * std::max(std::abs(result), 1.)) {
      std::cerr << m_className << "::EvaluateCorrFactor:\n"
                << "    " << which << " correction integral may not have "
                << "reached the requested tolerance (error estimate "
                << integrate.Error() << ", r = " << r << ", z = " << z
                << ", ring at (" << ring.r << ", " << ring.z << ")).\n";
    }
  };

  constexpr double FourPi = 2. * TwoPi;
  const double corrR = integrate.Integral(funcR, 0.0, kRMax);
  warnIfNotConverged(corrR, "Radial");
  eFieldR -= ring.charge * FourPi * corrR;

  const double corrZ = integrate.Integral(funcZ, 0.0, kZMax);
  warnIfNotConverged(corrZ, "Axial");
  eFieldZ += ring.charge * FourPi * corrZ;

  return;
}

void ComponentChargedRing::GetkBound(const double a, const double q,
                                     double& kZMax, double& kRMax) const {
  constexpr double FourPi = 2. * TwoPi;

  // For non-mirror rings, k > 0 and z, z0 <= d:
  //    |f_R(k)| <= (k/2)*exp(-a*k)
  //    |f_Z(k)| <=  k*exp(-a*k)
  //
  // Truncating at k = K leaves a tail bounded by
  //    4pi*q*(a*K + 1)*exp(-a*K) / a^2
  // in `Z`, half that in `R`
  //
  // With u = a*K, keeping `Z` below `m_error` reads
  //    (1 + u)*exp(-u) = eps
  const double eps0 = a * a * m_error / (FourPi * q);

  // Solves (1 + u)*exp(-u) = eps by linearizing u = L0 + log(1 + u)
  // around L0 = -log(eps). Overestimates `u`, keeping the truncated
  // integration tail strictly below `m_error`.
  auto solve = [a](const double eps) {
    // `eps` is NaN or tail already within tolerance
    if (!(eps > 0.) || eps >= 1.) return 0.;

    const double L0 = -std::log(eps);
    const double u = (1. + L0) / L0 * (L0 + std::log1p(L0) - L0 / (1. + L0));
    return u / a;
  };

  constexpr double kMin = 1.;
  kRMax = std::clamp(solve(2. * eps0), kMin, m_kmax);
  kZMax = std::clamp(solve(eps0), kMin, m_kmax);

  return;
}

void ComponentChargedRing::SetSpacingToleranceFunction(double (*f)(double y)) {
  if (!f) throw Exception("f is nullptr");
  m_fdSpacingTolerance = f;
}

}  // namespace Garfield
