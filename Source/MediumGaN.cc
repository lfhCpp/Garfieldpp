#include "Garfield/MediumGaN.hh"

#include <cmath>

#include "Garfield/Exceptions.hh"
#include "Garfield/GarfieldConstants.hh"

namespace Garfield {

MediumGaN::MediumGaN() : Medium() {
  m_className = "MediumGaN";
  m_name = "GaN";

  // J. Wang et al.,
  // Review of using gallium nitride for ionizing radiation detection,
  // Appl. Phys. Rev. 2 (2015),
  // http://dx.doi.org/10.1063/1.4929913

  Medium::SetTemperature(300.);
  SetDielectricConstant(8.9);
  Medium::SetAtomicNumber(19);
  Medium::SetAtomicWeight(41.865);
  Medium::SetMassDensity(6.15);

  m_driftable = true;
  m_ionisable = true;
  m_microscopic = false;

  m_w = 8.9;
  m_fano = 0.1;

  UpdateTransportParameters();
}

void MediumGaN::SetTemperature(const double t) {
  Medium::SetTemperature(t);
  UpdateTransportParameters();
}

void MediumGaN::GetComponent(const std::size_t i, std::string& label,
                             double& f) {
  if (i == 0) {
    label = "Ga";
    f = 0.5;
  } else if (i == 1) {
    label = "N";
    f = 0.5;
  } else
    throw Exception("Index out of range");
}

bool MediumGaN::ElectronVelocity(const double ex, const double ey,
                                 const double ez, const double bx,
                                 const double by, const double bz, double& vx,
                                 double& vy, double& vz) {
  vx = vy = vz = 0.;
  if (!m_eVelE.empty()) {
    // Interpolation in user table.
    return Medium::ElectronVelocity(ex, ey, ez, bx, by, bz, vx, vy, vz);
  }
  // Calculate the mobility, using Eq. (6) of
  // - F. Schwierz, Solid-State Electronics 49 (2005), 889
  //   https://doi.org/10.1016/j.sse.2005.03.006
  // the same paper the low-field mobility comes from,
  //   v(E) = (mu0 E + vsat (E / Ec)^n1) /
  //          (1 + n2 (E / Ec)^n3 + (E / Ec)^n1),
  // with the values fitted there to Monte Carlo and experimental data.
  // The five parameters follow the temperature; they are set, together with
  // the low-field mobility, in UpdateTransportParameters.
  const double emag = sqrt(ex * ex + ey * ey + ez * ez);
  const double e0 = emag / m_eCritField;
  const double e1 = pow(e0, m_eExpN1);
  const double den = 1. + e1 + m_eExpN2 * pow(e0, m_eExpN3);
  // At zero field the second term in the numerator is 0 / 0; there the
  // mobility is the low-field one.
  const double mu =
      emag > Small ? -(m_eMobility + m_eSatVel * e1 / emag) / den
                   : -m_eMobility;
  const double b2 = bx * bx + by * by + bz * bz;
  if (b2 < Small) {
    vx = mu * ex;
    vy = mu * ey;
    vz = mu * ez;
  } else {
    Langevin(ex, ey, ez, bx, by, bz, mu, m_eHallFactor * mu, vx, vy, vz);
  }
  return true;
}

bool MediumGaN::ElectronTownsend(const double ex, const double ey,
                                 const double ez, const double bx,
                                 const double by, const double bz,
                                 double& alpha) {
  alpha = 0.;
  if (!m_eAlp.empty()) {
    // Interpolation in user table.
    return Medium::ElectronTownsend(ex, ey, ez, bx, by, bz, alpha);
  }
  const double emag = sqrt(ex * ex + ey * ey + ez * ez);
  if (emag > Small) {
    alpha = m_eImpactA * exp(-m_eImpactB / emag);
  }
  return true;
}

bool MediumGaN::ElectronAttachment(const double ex, const double ey,
                                   const double ez, const double bx,
                                   const double by, const double bz,
                                   double& eta) {
  eta = 0.;
  if (!m_eAtt.empty()) {
    // Interpolation in user table.
    return Medium::ElectronAttachment(ex, ey, ez, bx, by, bz, eta);
  }
  return true;
}

bool MediumGaN::HoleVelocity(const double ex, const double ey, const double ez,
                             const double bx, const double by, const double bz,
                             double& vx, double& vy, double& vz) {
  vx = vy = vz = 0.;
  if (!m_hVelE.empty()) {
    // Interpolation in user table.
    return Medium::HoleVelocity(ex, ey, ez, bx, by, bz, vx, vy, vz);
  }
  // Calculate the mobility.
  const double emag = sqrt(ex * ex + ey * ey + ez * ez);
  // Values for saturation velocity and exponent from Sentaurus Synopsys.
  constexpr double vsat = 7.e-3;
  constexpr double beta = 0.725;
  constexpr double invbeta = 1. / beta;
  const double r = m_hMobility * emag / vsat;
  const double mu = m_hMobility / pow(1. + pow(r, beta), invbeta);
  const double b2 = bx * bx + by * by + bz * bz;
  if (b2 < Small) {
    vx = mu * ex;
    vy = mu * ey;
    vz = mu * ez;
  } else {
    Langevin(ex, ey, ez, bx, by, bz, mu, m_hHallFactor * mu, vx, vy, vz);
  }
  return true;
}

bool MediumGaN::HoleTownsend(const double ex, const double ey, const double ez,
                             const double bx, const double by, const double bz,
                             double& alpha) {
  alpha = 0.;
  if (!m_hAlp.empty()) {
    // Interpolation in user table.
    return Medium::HoleTownsend(ex, ey, ez, bx, by, bz, alpha);
  }
  const double emag = sqrt(ex * ex + ey * ey + ez * ez);
  if (emag > Small) {
    alpha = m_hImpactA * exp(-m_hImpactB / emag);
  }
  return true;
}

bool MediumGaN::HoleAttachment(const double ex, const double ey,
                               const double ez, const double bx,
                               const double by, const double bz, double& eta) {
  eta = 0.;
  if (!m_hAtt.empty()) {
    // Interpolation in user table.
    return Medium::HoleAttachment(ex, ey, ez, bx, by, bz, eta);
  }
  return true;
}

void MediumGaN::SetElectronConcentration(const double c) {
  if (c < 0.) throw Exception("Concentration cannot be negative");
  m_eDensity = c;
  UpdateTransportParameters();
}

void MediumGaN::SetLowFieldMobility(const double mue, const double muh) {
  if (mue <= 0. || muh <= 0.)
    throw Exception("mue muh Mobilities must be greater than zero");
  m_eMobility = mue;
  m_hMobility = muh;
  m_userMobility = true;
  UpdateTransportParameters();
}

void MediumGaN::UnsetLowFieldMobility() {
  m_userMobility = false;
  UpdateTransportParameters();
}

void MediumGaN::UpdateTransportParameters() {
  const double t = m_temperature / 300.;

  // High-field electron transport. Eq. (7) and Table 2 of Schwierz give the
  // temperature dependence of the five parameters of Eq. (6) as a quadratic
  // in T, normalised so that it is one at 300 K (it comes out as 1.0000 for
  // all five, to the four digits the constants are quoted to).
  // - F. Schwierz, Solid-State Electronics 49 (2005), 889
  auto scale = [this](const double a, const double b, const double c) {
    return a + b * m_temperature + c * m_temperature * m_temperature;
  };
  m_eSatVel = 1.27e-2 * scale(0.94475, 5.5183e-4, -1.2256e-6);
  m_eCritField = 172.e3 * scale(0.8604, 3.88e-4, 2.5778e-7);
  m_eExpN1 = 4.19 * scale(1.099, -3.1373e-4, -5.280e-8);
  m_eExpN2 = 3.24 * scale(3.99, -1.338e-2, 1.1373e-5);
  m_eExpN3 = 0.885 * scale(1.211, -1.52e-3, 2.727e-6);

  // A mobility set by the user replaces the low-field parameterisation, but
  // not the shape of the velocity-field curve above.
  if (m_userMobility) return;

  // Electron low field mobility.
  // - F. Schwierz, Solid-State Electronics 49 (2005), 889
  //   https://doi.org/10.1016/j.sse.2005.03.006
  const double eMuMin = 0.080e-6 * pow(t, -0.2);
  const double eMuMax = 1.405e-6 * pow(t, -2.85);
  const double cRef = 7.78e16 * pow(t, 1.3);
  const double alpha = 0.71 * pow(t, 0.31);
  const double den = 1. + pow(m_eDensity / cRef, alpha);
  m_eMobility = eMuMin + (eMuMax - eMuMin) / den;
  // Low-field mobility for holes (using only the lattice mobility).
  // - T. TMnatsakanov et al., Solid-State Electronics 47 (2003), 111
  //   https://doi.org/10.1016/S0038-1101(02)00256-3
  m_hMobility = 0.170e-6 * pow(t, -5.);
}
}  // namespace Garfield
