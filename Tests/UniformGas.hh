#ifndef G_TEST_UNIFORM_GAS_H
#define G_TEST_UNIFORM_GAS_H

/// A medium with field-independent transport parameters, for tests that
/// compare a transport calculation with its analytic counterpart.
///
///   Testing::UniformGas gas;
///   gas.m_alpha = 300.;   // Townsend coefficient [1/cm]
///
/// Setting m_e0 makes the Townsend coefficient proportional to the field,
/// which is what a space-charge calculation needs in order to have an
/// effect.

#include <cmath>

#include "Garfield/Medium.hh"

namespace Testing {

/// Gas with field-independent transport parameters.
class UniformGas : public Garfield::Medium {
 public:
  UniformGas() {
    m_name = "UniformGas";
    m_driftable = true;
    m_ionisable = true;
  }
  bool IsGas() const override { return true; }

  /// Drift velocity of a carrier of charge sign q [cm/ns].
  void Velocity(const double q, const double vd, const double ex,
                const double ey, const double ez, double& vx, double& vy,
                double& vz) const {
    const double emag = sqrt(ex * ex + ey * ey + ez * ez);
    if (emag < 1.e-20) {
      vx = vy = vz = 0.;
      return;
    }
    const double s = q * vd / emag;
    vx = s * ex;
    vy = s * ey;
    vz = s * ez;
  }

  bool ElectronVelocity(const double ex, const double ey, const double ez,
                        const double, const double, const double, double& vx,
                        double& vy, double& vz) override {
    // The drift velocity is antiparallel to the electric field.
    Velocity(-1., m_vd, ex, ey, ez, vx, vy, vz);
    return true;
  }
  bool ElectronTownsend(const double ex, const double ey, const double ez,
                        const double, const double, const double,
                        double& alpha) override {
    alpha = m_alpha;
    // Optionally, let the Townsend coefficient scale with the field, so
    // that the space-charge field has an effect on the multiplication.
    if (m_e0 > 0.) {
      alpha *= sqrt(ex * ex + ey * ey + ez * ez) / m_e0;
    }
    return true;
  }
  bool ElectronAttachment(const double, const double, const double,
                          const double, const double, const double,
                          double& eta) override {
    eta = m_eta;
    return true;
  }
  using Garfield::Medium::ElectronDiffusion;  // keep the tensor overload
  bool ElectronDiffusion(const double, const double, const double, const double,
                         const double, const double, double& dl,
                         double& dt) override {
    dl = m_dl;
    dt = m_dt;
    return true;
  }

  // Ions drift along the field, electrons against it; a test that gets the
  // sign wrong would otherwise still see the carrier arrive. (No holes: this
  // is a gas.)
  bool IonVelocity(const double ex, const double ey, const double ez,
                   const double, const double, const double, double& vx,
                   double& vy, double& vz) override {
    Velocity(1., m_vdi, ex, ey, ez, vx, vy, vz);
    return true;
  }
  bool IonDiffusion(const double, const double, const double, const double,
                    const double, const double, double& dl,
                    double& dt) override {
    dl = m_dl;
    dt = m_dt;
    return true;
  }

  double m_vd = 0.01;     ///< electron drift velocity [cm/ns]
  double m_vdi = 1.e-4;   ///< ion drift velocity [cm/ns]
  double m_alpha = 300.;  ///< Townsend coefficient [1/cm]
  double m_eta = 100.;    ///< attachment coefficient [1/cm]
  double m_dl = 0.002;    ///< longitudinal diffusion [sqrt(cm)]
  double m_dt = 0.002;    ///< transverse diffusion [sqrt(cm)]
  /// Field at which the Townsend coefficient is m_alpha (0: no dependence).
  double m_e0 = 0.;
};

}  // namespace Testing

#endif
