#include "Garfield/Sensor.hh"

#include <TGraph.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

#include "Garfield/Component.hh"
#include "Garfield/Medium.hh"
#include "Garfield/Exceptions.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/Numerics.hh"
#include "Garfield/Random.hh"
#include "Garfield/Shaper.hh"
#include "Garfield/ViewBase.hh"
#include "Garfield/ViewSignal.hh"

namespace {

/// Index of the signal bin a time falls in. The index is floored, so that a
/// time before the start of the window comes out negative (truncation would
/// map the last bin-width before the window to bin 0), and clamped to one bin
/// outside the window at either end. The callers only ever fill bins inside
/// the window and use the index to walk the bin edges from the point they
/// start at; the clamp leaves those edges in place, and it keeps the walk from
/// running over millions of bins for a drift line that starts long before the
/// window.
int TimeBin(const double t, const double tStart, const double invStep,
            const std::size_t nBins) {
  const double bin = std::floor((t - tStart) * invStep);
  if (bin < -1.) return -1;
  if (bin > double(nBins)) return int(nBins);
  return int(bin);
}

/// A component that cannot evaluate the weighting potential at a point
/// returns NaN (see Component::WeightingPotential). A step with such an
/// end point is skipped instead of being credited with a jump to or from
/// zero, which is not the same statement as "nothing is induced here".
bool Defined(const double wp) { return !std::isnan(wp); }

double Interpolate(const std::vector<double> &y, const std::vector<double> &x,
                   const double xx, const std::size_t order) {
  if (xx < x.front() || xx > x.back()) return 0.;
  if (order > 1) {
    return Garfield::Numerics::Divdif(y, x, x.size(), xx, order);
  }
  return Garfield::Numerics::LinearInterpolation(y, x, xx);
}

double Trapezoid2(const std::vector<std::pair<double, double>> &f) {
  const size_t n = f.size();
  if (n < 2) return -1.;
  double sum = 0.;
  const double x0 = f[0].first;
  const double y0 = f[0].second;
  const double x1 = f[1].first;
  const double y1 = f[1].second;
  // Scale the function such that the peak amplitude is unity.
  double ymax = y0;
  for (size_t i = 0; i < n; ++i) {
    if (f[i].second > ymax) ymax = f[i].second;
  }
  if (fabs(ymax) < Garfield::Small) return -1.;
  const double scale = 1. / (ymax * ymax);
  if (n == 2) {
    sum = (x1 - x0) * (y0 * y0 + y1 * y1);
  } else if (n == 3) {
    const double x2 = f[2].first;
    const double y2 = f[2].second;
    sum = (x1 - x0) * y0 * y0 + (x2 - x0) * y1 * y1 + (x2 - x1) * y2 * y2;
  } else {
    sum = (x1 - x0) * y0 * y0 + (f[2].first - x0) * y1 * y1;
    const double xm = f[n - 2].first;
    const double ym = f[n - 2].second;
    const double xn = f[n - 1].first;
    const double yn = f[n - 1].second;
    sum += (xn - f[n - 3].first) * ym * ym + (xn - xm) * yn * yn;
    if (n > 4) {
      for (size_t k = 2; k < n - 2; ++k) {
        const double y = f[k].second;
        sum += (f[k + 1].first - f[k - 1].first) * y * y;
      }
    }
  }
  return 0.5 * sum * scale;
}

}  // namespace

namespace Garfield {

Sensor::Sensor(Component *comp) { AddComponent(comp); }

void Sensor::AddComponent(Component *cmp) {
  if (!cmp) throw Exception("::AddComponent: Null pointer.");
  m_components.push_back(std::make_tuple(cmp, true, true));
}

void Sensor::FillBin(Electrode &electrode, const std::size_t bin,
                     const double signal, const bool electron,
                     const bool delayed) {
  std::lock_guard<std::mutex> guard(m_mutex);
  electrode.signal[bin] += signal;
  if (delayed) electrode.delayedSignal[bin] += signal;
  if (!m_storeCarrierSignals) return;
  if (electron) {
    electrode.electronSignal[bin] += signal;
    if (delayed) electrode.delayedElectronSignal[bin] += signal;
  } else {
    electrode.ionSignal[bin] += signal;
    if (delayed) electrode.delayedIonSignal[bin] += signal;
  }
}

void Sensor::FillBins(Electrode &electrode, const std::size_t bin0,
                      const std::vector<double> &signal, const bool electron,
                      const bool delayed) {
  if (signal.empty() || bin0 >= m_nTimeBins) return;
  const size_t nBins = std::min(signal.size(), m_nTimeBins - bin0);
  auto add = [&](std::vector<double> &target) {
    for (size_t i = 0; i < nBins; ++i) target[bin0 + i] += signal[i];
  };
  std::lock_guard<std::mutex> guard(m_mutex);
  add(electrode.signal);
  if (delayed) add(electrode.delayedSignal);
  if (!m_storeCarrierSignals) return;
  if (electron) {
    add(electrode.electronSignal);
    if (delayed) add(electrode.delayedElectronSignal);
  } else {
    add(electrode.ionSignal);
    if (delayed) add(electrode.delayedIonSignal);
  }
}

std::vector<std::vector<double> *> Sensor::SignalArrays(Electrode &electrode) {
  // The total signal may contain contributions that cannot be attributed to
  // a charge carrier (noise, or a signal imported using SetSignal), so it
  // cannot be reconstructed from the individual contributions and has to be
  // processed in its own right.
  std::vector<std::vector<double> *> arrays = {&electrode.signal,
                                               &electrode.delayedSignal};
  if (m_storeCarrierSignals) {
    arrays.push_back(&electrode.electronSignal);
    arrays.push_back(&electrode.ionSignal);
    arrays.push_back(&electrode.delayedElectronSignal);
    arrays.push_back(&electrode.delayedIonSignal);
  }
  return arrays;
}

void Sensor::ElectricField(const double x, const double y, const double z,
                           double &ex, double &ey, double &ez, double &v,
                           Medium *&medium, int &status) {
  ex = ey = ez = v = 0.;
  status = -10;
  medium = nullptr;
  double fx = 0., fy = 0., fz = 0., p = 0.;
  Medium *med = nullptr;
  int stat = 0;
  // Add up electric field contributions from all components.
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    std::get<0>(cmp)->ElectricField(x, y, z, fx, fy, fz, p, med, stat);
    if (status != 0) {
      status = stat;
      medium = med;
    }
    if (stat == 0) {
      ex += fx;
      ey += fy;
      ez += fz;
      v += p;
    }
  }
}

void Sensor::ElectricField(const double x, const double y, const double z,
                           double &ex, double &ey, double &ez, Medium *&medium,
                           int &status) {
  ex = ey = ez = 0.;
  status = -10;
  medium = nullptr;
  double fx = 0., fy = 0., fz = 0.;
  Medium *med = nullptr;
  int stat = 0;
  // Add up electric field contributions from all components.
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    std::get<0>(cmp)->ElectricField(x, y, z, fx, fy, fz, med, stat);
    if (status != 0) {
      status = stat;
      medium = med;
    }
    if (stat == 0) {
      ex += fx;
      ey += fy;
      ez += fz;
    }
  }
}

void Sensor::MagneticField(const double x, const double y, const double z,
                           double &bx, double &by, double &bz, int &status) {
  bx = by = bz = 0.;
  double fx = 0., fy = 0., fz = 0.;
  // Add up contributions. Most setups have no magnetic field at all, and
  // this is called at every step of a drift line, so ask each component
  // whether it has one before asking for its value. The question is asked
  // afresh every time, so a component that acquires a magnetic field after
  // having been added to the sensor is picked up.
  for (const auto &cmp : m_components) {
    if (!std::get<2>(cmp)) continue;
    if (!std::get<0>(cmp)->HasMagneticField()) continue;
    std::get<0>(cmp)->MagneticField(x, y, z, fx, fy, fz, status);
    if (status != 0) continue;
    bx += fx;
    by += fy;
    bz += fz;
  }
}

bool Sensor::ElectronVelocity(const double x, const double y, const double z,
                              const double ex, const double ey, const double ez,
                              const double bx, const double by, const double bz,
                              Medium *medium, const bool useMaps, double &vx,
                              double &vy, double &vz) {
  vx = vy = vz = 0.;
  // Prefer a component-provided velocity map, if requested and available.
  if (useMaps) {
    for (const auto &cmp : m_components) {
      if (!std::get<1>(cmp)) continue;
      auto c = std::get<0>(cmp);
      if (c->HasVelocityMap() && c->ElectronVelocity(x, y, z, vx, vy, vz)) {
        return true;
      }
    }
  }
  // Otherwise look up the velocity in the medium at the local field.
  if (!medium) return false;
  return medium->ElectronVelocity(ex, ey, ez, bx, by, bz, vx, vy, vz);
}

bool Sensor::ElectronVelocity(const double x, const double y, const double z,
                              double &vx, double &vy, double &vz) {
  double ex = 0., ey = 0., ez = 0., bx = 0., by = 0., bz = 0.;
  Medium *medium = nullptr;
  int status = 0;
  ElectricField(x, y, z, ex, ey, ez, medium, status);
  MagneticField(x, y, z, bx, by, bz, status);
  return ElectronVelocity(x, y, z, ex, ey, ez, bx, by, bz, medium,
                          m_useTransportMaps, vx, vy, vz);
}

bool Sensor::HoleVelocity(const double x, const double y, const double z,
                          const double ex, const double ey, const double ez,
                          const double bx, const double by, const double bz,
                          Medium *medium, const bool useMaps, double &vx,
                          double &vy, double &vz) {
  vx = vy = vz = 0.;
  if (useMaps) {
    for (const auto &cmp : m_components) {
      if (!std::get<1>(cmp)) continue;
      auto c = std::get<0>(cmp);
      if (c->HasVelocityMap() && c->HoleVelocity(x, y, z, vx, vy, vz)) {
        return true;
      }
    }
  }
  if (!medium) return false;
  return medium->HoleVelocity(ex, ey, ez, bx, by, bz, vx, vy, vz);
}

bool Sensor::HoleVelocity(const double x, const double y, const double z,
                          double &vx, double &vy, double &vz) {
  double ex = 0., ey = 0., ez = 0., bx = 0., by = 0., bz = 0.;
  Medium *medium = nullptr;
  int status = 0;
  ElectricField(x, y, z, ex, ey, ez, medium, status);
  MagneticField(x, y, z, bx, by, bz, status);
  return HoleVelocity(x, y, z, ex, ey, ez, bx, by, bz, medium,
                      m_useTransportMaps, vx, vy, vz);
}

bool Sensor::IonVelocity(const double /*x*/, const double /*y*/,
                         const double /*z*/, const double ex, const double ey,
                         const double ez, const double bx, const double by,
                         const double bz, Medium *medium, double &vx,
                         double &vy, double &vz) {
  // Ions have no component map; always use the medium.
  vx = vy = vz = 0.;
  if (!medium) return false;
  return medium->IonVelocity(ex, ey, ez, bx, by, bz, vx, vy, vz);
}

bool Sensor::IonVelocity(const double x, const double y, const double z,
                         double &vx, double &vy, double &vz) {
  double ex = 0., ey = 0., ez = 0., bx = 0., by = 0., bz = 0.;
  Medium *medium = nullptr;
  int status = 0;
  ElectricField(x, y, z, ex, ey, ez, medium, status);
  MagneticField(x, y, z, bx, by, bz, status);
  return IonVelocity(x, y, z, ex, ey, ez, bx, by, bz, medium, vx, vy, vz);
}

bool Sensor::NegativeIonVelocity(const double /*x*/, const double /*y*/,
                                 const double /*z*/, const double ex,
                                 const double ey, const double ez,
                                 const double bx, const double by,
                                 const double bz, Medium *medium, double &vx,
                                 double &vy, double &vz) {
  // Negative ions have no component map; always use the medium.
  vx = vy = vz = 0.;
  if (!medium) return false;
  return medium->NegativeIonVelocity(ex, ey, ez, bx, by, bz, vx, vy, vz);
}

bool Sensor::NegativeIonVelocity(const double x, const double y, const double z,
                                 double &vx, double &vy, double &vz) {
  double ex = 0., ey = 0., ez = 0., bx = 0., by = 0., bz = 0.;
  Medium *medium = nullptr;
  int status = 0;
  ElectricField(x, y, z, ex, ey, ez, medium, status);
  MagneticField(x, y, z, bx, by, bz, status);
  return NegativeIonVelocity(x, y, z, ex, ey, ez, bx, by, bz, medium, vx, vy,
                             vz);
}

bool Sensor::ElectronTownsend(const double x, const double y, const double z,
                              const double ex, const double ey, const double ez,
                              const double bx, const double by, const double bz,
                              Medium *medium, const bool useMaps,
                              double &alpha) {
  alpha = 0.;
  if (useMaps) {
    for (const auto &cmp : m_components) {
      if (!std::get<1>(cmp)) continue;
      auto c = std::get<0>(cmp);
      if (c->HasTownsendMap() && c->ElectronTownsend(x, y, z, alpha)) {
        return true;
      }
    }
  }
  if (!medium) return false;
  return medium->ElectronTownsend(ex, ey, ez, bx, by, bz, alpha);
}

bool Sensor::ElectronTownsend(const double x, const double y, const double z,
                              double &alpha) {
  double ex = 0., ey = 0., ez = 0., bx = 0., by = 0., bz = 0.;
  Medium *medium = nullptr;
  int status = 0;
  ElectricField(x, y, z, ex, ey, ez, medium, status);
  MagneticField(x, y, z, bx, by, bz, status);
  return ElectronTownsend(x, y, z, ex, ey, ez, bx, by, bz, medium,
                          m_useTransportMaps, alpha);
}

bool Sensor::HoleTownsend(const double x, const double y, const double z,
                          const double ex, const double ey, const double ez,
                          const double bx, const double by, const double bz,
                          Medium *medium, const bool useMaps, double &alpha) {
  alpha = 0.;
  if (useMaps) {
    for (const auto &cmp : m_components) {
      if (!std::get<1>(cmp)) continue;
      auto c = std::get<0>(cmp);
      if (c->HasTownsendMap() && c->HoleTownsend(x, y, z, alpha)) return true;
    }
  }
  if (!medium) return false;
  return medium->HoleTownsend(ex, ey, ez, bx, by, bz, alpha);
}

bool Sensor::HoleTownsend(const double x, const double y, const double z,
                          double &alpha) {
  double ex = 0., ey = 0., ez = 0., bx = 0., by = 0., bz = 0.;
  Medium *medium = nullptr;
  int status = 0;
  ElectricField(x, y, z, ex, ey, ez, medium, status);
  MagneticField(x, y, z, bx, by, bz, status);
  return HoleTownsend(x, y, z, ex, ey, ez, bx, by, bz, medium,
                      m_useTransportMaps, alpha);
}

bool Sensor::ElectronAttachment(const double x, const double y, const double z,
                                const double ex, const double ey,
                                const double ez, const double bx,
                                const double by, const double bz, Medium *medium,
                                const bool useMaps, double &eta) {
  eta = 0.;
  if (useMaps) {
    for (const auto &cmp : m_components) {
      if (!std::get<1>(cmp)) continue;
      auto c = std::get<0>(cmp);
      if (c->HasAttachmentMap() && c->ElectronAttachment(x, y, z, eta)) {
        return true;
      }
    }
  }
  if (!medium) return false;
  return medium->ElectronAttachment(ex, ey, ez, bx, by, bz, eta);
}

bool Sensor::ElectronAttachment(const double x, const double y, const double z,
                                double &eta) {
  double ex = 0., ey = 0., ez = 0., bx = 0., by = 0., bz = 0.;
  Medium *medium = nullptr;
  int status = 0;
  ElectricField(x, y, z, ex, ey, ez, medium, status);
  MagneticField(x, y, z, bx, by, bz, status);
  return ElectronAttachment(x, y, z, ex, ey, ez, bx, by, bz, medium,
                            m_useTransportMaps, eta);
}

bool Sensor::HoleAttachment(const double x, const double y, const double z,
                            const double ex, const double ey, const double ez,
                            const double bx, const double by, const double bz,
                            Medium *medium, const bool useMaps, double &eta) {
  eta = 0.;
  if (useMaps) {
    for (const auto &cmp : m_components) {
      if (!std::get<1>(cmp)) continue;
      auto c = std::get<0>(cmp);
      if (c->HasAttachmentMap() && c->HoleAttachment(x, y, z, eta)) return true;
    }
  }
  if (!medium) return false;
  return medium->HoleAttachment(ex, ey, ez, bx, by, bz, eta);
}

bool Sensor::HoleAttachment(const double x, const double y, const double z,
                            double &eta) {
  double ex = 0., ey = 0., ez = 0., bx = 0., by = 0., bz = 0.;
  Medium *medium = nullptr;
  int status = 0;
  ElectricField(x, y, z, ex, ey, ez, medium, status);
  MagneticField(x, y, z, bx, by, bz, status);
  return HoleAttachment(x, y, z, ex, ey, ez, bx, by, bz, medium,
                        m_useTransportMaps, eta);
}

void Sensor::WeightingField(const double x, const double y, const double z,
                            double &wx, double &wy, double &wz,
                            const std::string &label) {
  wx = wy = wz = 0.;
  // Add up field contributions from all components.
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) {
      double fx = 0., fy = 0., fz = 0.;
      electrode.comp->WeightingField(x, y, z, fx, fy, fz, label);
      wx += fx;
      wy += fy;
      wz += fz;
    }
  }
}

double Sensor::WeightingPotential(const double x, const double y,
                                  const double z, const std::string &label) {
  double v = 0.;
  // Add up contributions from all components. A component that cannot
  // answer at this point returns NaN, which propagates through the sum:
  // the weighting potential of the electrode is undefined there too.
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) {
      v += electrode.comp->WeightingPotential(x, y, z, label);
    }
  }
  return v;
}

double Sensor::DelayedWeightingPotential(const double x, const double y,
                                         const double z, const double t,
                                         const std::string &label) {
  double v = 0.;
  // Add up contributions from all components.
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) {
      v += electrode.comp->DelayedWeightingPotential(x, y, z, t, label);
    }
  }
  return v;
}

Medium *Sensor::GetMedium(const double x, const double y, const double z) {
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    Medium *medium = std::get<0>(cmp)->GetMedium(x, y, z);
    if (medium) return medium;
  }
  return nullptr;
}

bool Sensor::SetArea(const bool verbose) {
  std::lock_guard<std::mutex> guard(m_mutex);
  if (!GetBoundingBox(m_xMinUser, m_yMinUser, m_zMinUser, m_xMaxUser,
                      m_yMaxUser, m_zMaxUser)) {
    std::cerr << m_className << "::SetArea: Bounding box is not known.\n";
    return false;
  }

  if (verbose || m_debug) {
    std::cout << m_className << "::SetArea:\n"
              << "    " << m_xMinUser << " < x [cm] < " << m_xMaxUser << "\n"
              << "    " << m_yMinUser << " < y [cm] < " << m_yMaxUser << "\n"
              << "    " << m_zMinUser << " < z [cm] < " << m_zMaxUser << "\n";
  }
  if (std::isinf(m_xMinUser) || std::isinf(m_xMaxUser)) {
    std::cerr << m_className << "::SetArea: Warning. Infinite x-range.\n";
  }
  if (std::isinf(m_yMinUser) || std::isinf(m_yMaxUser)) {
    std::cerr << m_className << "::SetArea: Warning. Infinite y-range.\n";
  }
  if (std::isinf(m_zMinUser) || std::isinf(m_zMaxUser)) {
    std::cerr << m_className << "::SetArea: Warning. Infinite z-range.\n";
  }
  m_hasUserArea = true;
  return true;
}

bool Sensor::SetArea(const double xmin, const double ymin, const double zmin,
                     const double xmax, const double ymax, const double zmax) {
  std::lock_guard<std::mutex> guard(m_mutex);
  if (fabs(xmax - xmin) < Small || fabs(ymax - ymin) < Small ||
      fabs(zmax - zmin) < Small) {
    std::cerr << m_className << "::SetArea: Invalid range.\n";
    return false;
  }

  m_xMinUser = std::min(xmin, xmax);
  m_yMinUser = std::min(ymin, ymax);
  m_zMinUser = std::min(zmin, zmax);
  m_xMaxUser = std::max(xmax, xmin);
  m_yMaxUser = std::max(ymax, ymin);
  m_zMaxUser = std::max(zmax, zmin);

  m_hasUserArea = true;
  return true;
}

bool Sensor::GetArea(double &xmin, double &ymin, double &zmin, double &xmax,
                     double &ymax, double &zmax) {
  if (!m_hasUserArea) {
    // Not defined yet: take the bounding box of the sensor. Only one thread
    // is to do that, and the others are to wait for it rather than read
    // half-written bounds.
    std::lock_guard<std::mutex> guard(m_areaMutex);
    if (!m_hasUserArea && !SetArea()) return false;
  }

  xmin = m_xMinUser;
  ymin = m_yMinUser;
  zmin = m_zMinUser;
  xmax = m_xMaxUser;
  ymax = m_yMaxUser;
  zmax = m_zMaxUser;

  return true;
}

bool Sensor::IsInArea(const double x, const double y, const double z) {
  if (!m_hasUserArea) {
    // See GetArea: computed on demand, by one thread at a time.
    std::lock_guard<std::mutex> guard(m_areaMutex);
    if (!m_hasUserArea && !SetArea()) {
      std::cerr << m_className << "::IsInArea: User area could not be set.\n";
      return false;
    }
  }

  if (x >= m_xMinUser && x <= m_xMaxUser && y >= m_yMinUser &&
      y <= m_yMaxUser && z >= m_zMinUser && z <= m_zMaxUser) {
    return true;
  }

  if (m_debug) {
    std::cout << m_className << "::IsInArea: (" << x << ", " << y << ", " << z
              << ") "
              << " is outside.\n";
  }
  return false;
}

bool Sensor::IsInside(const double x, const double y, const double z) {
  double ex = 0., ey = 0., ez = 0.;
  Medium *medium = nullptr;
  int status = 0;
  ElectricField(x, y, z, ex, ey, ez, medium, status);
  if (status != 0 || !medium) return false;

  return true;
}

bool Sensor::CrossedWire(const double x0, const double y0, const double z0,
                         const double x1, const double y1, const double z1,
                         double &xc, double &yc, double &zc, const bool centre,
                         double &rc) {
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    if (std::get<0>(cmp)->CrossedWire(x0, y0, z0, x1, y1, z1, xc, yc, zc,
                                      centre, rc)) {
      return true;
    }
  }
  return false;
}

bool Sensor::InTrapRadius(const double q0, const double x0, const double y0,
                          double z0, double &xw, double &yw, double &rw) {
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    if (std::get<0>(cmp)->InTrapRadius(q0, x0, y0, z0, xw, yw, rw)) {
      return true;
    }
  }
  return false;
}

bool Sensor::CrossedPlane(const double x0, const double y0, const double z0,
                          const double x1, const double y1, const double z1,
                          double &xc, double &yc, double &zc) {
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    if (std::get<0>(cmp)->CrossedPlane(x0, y0, z0, x1, y1, z1, xc, yc, zc)) {
      return true;
    }
  }
  return false;
}


bool Sensor::CrossedInterface(const double x0, const double y0,
                              const double z0, const double x1,
                              const double y1, const double z1,
                              double &xc, double &yc, double &zc) {
  // Return the crossing closest to the starting point.
  bool crossed = false;
  double d2Best = std::numeric_limits<double>::max();
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    double xt = 0., yt = 0., zt = 0.;
    if (std::get<0>(cmp)->CrossedInterface(x0, y0, z0, x1, y1, z1, xt, yt,
                                           zt)) {
      const double d2 = (xt - x0) * (xt - x0) + (yt - y0) * (yt - y0) +
                        (zt - z0) * (zt - z0);
      if (d2 < d2Best) {
        d2Best = d2;
        xc = xt;
        yc = yt;
        zc = zt;
      }
      crossed = true;
    }
  }
  return crossed;
}

bool Sensor::HasInterfaceCrossings() const {
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    if (std::get<0>(cmp)->HasInterfaceCrossings()) return true;
  }
  return false;
}

double Sensor::StepSizeHint() {
  double dmin = std::numeric_limits<double>::max();
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    const double d = std::get<0>(cmp)->StepSizeHint();
    if (d > 0.) dmin = std::min(dmin, d);
  }
  return dmin < std::numeric_limits<double>::max() ? dmin : -1.;
}

double Sensor::StepSizeHint(const double x, const double y, const double z) {
  double dmin = std::numeric_limits<double>::max();
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    const double d = std::get<0>(cmp)->StepSizeHint(x, y, z);
    if (d > 0.) dmin = std::min(dmin, d);
  }
  return dmin < std::numeric_limits<double>::max() ? dmin : -1.;
}

double Sensor::IntegrateFluxLine(const double x0, const double y0,
                                 const double z0, const double x1,
                                 const double y1, const double z1,
                                 const double xp, const double yp,
                                 const double zp, const std::size_t nI,
                                 const int isign) {
  double q = 0.;
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    q += std::get<0>(cmp)->IntegrateFluxLine(x0, y0, z0, x1, y1, z1, xp, yp, zp,
                                             nI, isign);
  }
  return q;
}

Component *Sensor::GetComponent(const std::size_t i) const {
  if (i >= m_components.size()) {
    std::cerr << m_className << "::GetComponent: Index out of range.\n";
    return nullptr;
  };
  return std::get<0>(m_components[i]);
}

void Sensor::EnableComponent(const std::size_t i, const bool on) {
  if (i >= m_components.size()) {
    std::cerr << m_className << "::EnableComponent: Index out of range.\n";
    return;
  };
  std::get<1>(m_components[i]) = on;
}

void Sensor::EnableMagneticField(const std::size_t i, const bool on) {
  if (i >= m_components.size()) {
    std::cerr << m_className << "::EnableMagneticField: Index out of range.\n";
    return;
  };
  std::get<2>(m_components[i]) = on;
}

bool Sensor::HasMagneticField() const {
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp) || !std::get<2>(cmp)) continue;
    if (std::get<0>(cmp)->HasMagneticField()) return true;
  }
  return false;
}

void Sensor::AddElectrode(Component *cmp, const std::string &label) {
  if (!cmp) {
    std::cerr << m_className << "::AddElectrode: Null pointer.\n";
    return;
  }
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) {
      std::cout << m_className << "::AddElectrode:\n"
                << "    Warning: An electrode with label \"" << label
                << "\" exists already. Weighting fields will be summed up.\n";
      break;
    }
  }

  // Say so if the component does not know this electrode: its weighting
  // potential is then zero everywhere and the signal comes out empty, which
  // is easy to mistake for a physics result. Components that do not
  // enumerate their electrodes return an empty list; there is nothing to
  // check in that case.
  const auto labels = cmp->GetElectrodeLabels();
  if (!labels.empty() &&
      std::find(labels.begin(), labels.end(), label) == labels.end()) {
    std::cerr << m_className << "::AddElectrode:\n"
              << "    Warning: The component does not have an electrode with "
              << "label \"" << label << "\".\n"
              << "    The weighting field of this electrode will be zero. "
              << "Known labels:";
    for (const auto &known : labels) std::cerr << " \"" << known << "\"";
    std::cerr << ".\n";
  }

  Electrode electrode;
  electrode.comp = cmp;
  electrode.label = label;
  electrode.signal.assign(m_nTimeBins, 0.);
  electrode.electronSignal.assign(m_nTimeBins, 0.);
  electrode.ionSignal.assign(m_nTimeBins, 0.);
  electrode.delayedSignal.assign(m_nTimeBins, 0.);
  electrode.delayedElectronSignal.assign(m_nTimeBins, 0.);
  electrode.delayedIonSignal.assign(m_nTimeBins, 0.);
  m_electrodes.push_back(std::move(electrode));
  std::cout << m_className << "::AddElectrode:\n"
            << "    Added readout electrode \"" << label << "\".\n"
            << "    All signals are reset.\n";
  ClearSignal();
}

void Sensor::AddElectrodes(Component *cmp) {
  if (!cmp) {
    std::cerr << m_className << "::AddElectrodes: Null pointer.\n";
    return;
  }
  const std::vector<std::string> labels = cmp->GetElectrodeLabels();
  for (const auto &label : labels) {
    AddElectrode(cmp, label);
  }
}

void Sensor::ClearElectrodes() {
  std::lock_guard<std::mutex> guard(m_mutex);
  m_electrodes.clear();
}

void Sensor::Clear() {
  std::lock_guard<std::mutex> guard(m_mutex);
  m_components.clear();
  m_electrodes.clear();
  m_nTimeBins = 200;
  m_tStart = 0.;
  m_tStep = 10.;
  m_nEvents = 0;
  m_hasUserArea = false;
  m_fTransfer = nullptr;
  m_shaper = nullptr;
  m_fTransferTab.clear();
  m_fTransferSq = -1.;
  m_fTransferDerivativeSq = -1.;
  m_fTransferFFT.clear();
}

bool Sensor::GetVoltageRange(double &vmin, double &vmax) {
  // We don't know the range yet.
  bool set = false;
  // Loop over the components.
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    double umin = 0., umax = 0.;
    if (!std::get<0>(cmp)->GetVoltageRange(umin, umax)) continue;
    if (set) {
      vmin = std::min(umin, vmin);
      vmax = std::max(umax, vmax);
    } else {
      vmin = umin;
      vmax = umax;
      set = true;
    }
  }

  // Warn if we still don't know the range.
  if (!set) {
    std::cerr << m_className << "::GetVoltageRange:\n"
              << "    Sensor voltage range not known.\n";
    vmin = vmax = 0.;
    return false;
  }

  if (m_debug) {
    std::cout << m_className << "::GetVoltageRange: " << vmin << " < V < "
              << vmax << ".\n";
  }
  return true;
}

void Sensor::ClearSignal() {
  for (auto &electrode : m_electrodes) {
    electrode.charge = 0.;
    electrode.signal.assign(m_nTimeBins, 0.);
    electrode.delayedSignal.assign(m_nTimeBins, 0.);
    electrode.electronSignal.assign(m_nTimeBins, 0.);
    electrode.ionSignal.assign(m_nTimeBins, 0.);
    electrode.delayedElectronSignal.assign(m_nTimeBins, 0.);
    electrode.delayedIonSignal.assign(m_nTimeBins, 0.);
    electrode.integrated = false;
  }
  m_nEvents = 0;
}

void Sensor::AddSignalWeightingPotential(
    const double q, const std::vector<double> &ts,
    const std::vector<std::array<double, 3>> &xs) {
  std::vector<double> qs(ts.size(), 1.);
  AddSignalWeightingPotential(q, ts, xs, qs);
}

void Sensor::AddSignalWeightingPotential(
    const double q, const std::vector<double> &ts,
    const std::vector<std::array<double, 3>> &xs,
    const std::vector<double> &qs) {
  const size_t ns = ts.size();
  if (ns < 2) return;
  if (xs.size() != ns || qs.size() != ns) {
    std::cerr << m_className << "::AddSignalWeightingPotential:\n"
              << "    Mismatch in vector sizes.\n";
    return;
  }
  if (m_debug) std::cout << m_className << "::AddSignalWeightingPotential: ";

  std::vector<int> bins(ns);
  const double invBinSize = 1. / m_tStep;
  for (size_t i = 0; i < ns; ++i) {
    bins[i] = TimeBin(ts[i], m_tStart, invBinSize, m_nTimeBins);
  }
  std::vector<double> qm(ns - 1);
  for (size_t i = 0; i < ns - 1; ++i) {
    qm[i] = q * 0.5 * (qs[i] + qs[i + 1]);
  }
  const bool electron = q < 0;

  for (auto &electrode : m_electrodes) {
    const std::string &lbl = electrode.label;
    const auto cmp = electrode.comp;
    if (m_debug) std::cout << "  Electrode " << electrode.label << ":\n";
    // Evaluate the weighting potential only where it is needed. Consecutive
    // steps that stay within the same signal bin and carry the same charge
    // add up to qm * (wp[last] - wp[first]) in that bin; the weighting
    // potentials at the points in between cancel. This is exact, not an
    // approximation - but it does mean that a drift line which leaves the
    // region where the weighting potential is defined and comes back within
    // one bin is no longer noticed.
    size_t iwp = ns;
    double vwp = 0.;
    auto wpAt = [&](const size_t i) {
      if (i != iwp) {
        vwp = cmp->WeightingPotential(xs[i][0], xs[i][1], xs[i][2], lbl);
        iwp = i;
      }
      return vwp;
    };
    // Loop over the drift line, merging steps that share a signal bin.
    size_t i = 0;
    while (i < ns - 1) {
      size_t j = i + 1;
      if (bins[j] == bins[i]) {
        // Extend the step as long as the points stay in the same bin and the
        // charge does not change (the comparison is meant to be exact).
        while (j + 1 < ns && bins[j + 1] == bins[i] && qm[j] == qm[i]) ++j;
      }
      // Skip steps outside the time window.
      if (bins[i] >= (int)m_nTimeBins || bins[j] < 0) {
        i = j;
        continue;
      }
      const double wp0 = wpAt(i);
      const double wp1 = wpAt(j);
      if (bins[i] == bins[j]) {
        // Step is confined within one signal bin.
        if (Defined(wp0) && Defined(wp1)) {
          FillBin(electrode, bins[i], qm[i] * (wp1 - wp0), electron, false);
        } else if (j > i + 1) {
          // The drift line leaves the region where the weighting potential is
          // defined. Add the contributions of the individual steps.
          double wpa = wp0;
          for (size_t k = i; k < j; ++k) {
            const double wpb = k + 1 == j
                                   ? wp1
                                   : cmp->WeightingPotential(
                                         xs[k + 1][0], xs[k + 1][1],
                                         xs[k + 1][2], lbl);
            if (Defined(wpa) && Defined(wpb)) {
              FillBin(electrode, bins[i], qm[k] * (wpb - wpa), electron, false);
            }
            wpa = wpb;
          }
        }
        i = j;
        continue;
      }
      // Step extends over more than one time bin (j = i + 1).
      const double dt = ts[j] - ts[i];
      if (dt > Small && Defined(wp0) && Defined(wp1)) {
        // Compute the induced charge and split it over the bins it spans.
        const double charge = qm[i] * (wp1 - wp0);
        const double invdt = 1. / dt;
        double t0 = ts[i];
        double t1 = m_tStart + (bins[i] + 1) * m_tStep;
        for (int k = bins[i]; k <= bins[j]; ++k) {
          const double f = (t1 - t0) * invdt;
          if (k >= 0 && k < (int)m_nTimeBins) {
            FillBin(electrode, k, f * charge, electron, false);
          }
          t0 = t1;
          t1 = std::min(t0 + m_tStep, ts[j]);
        }
      }
      i = j;
    }
  }

  CountOneEvent();

  if (!m_delayedSignal) return;

  // Calculate the signals for each electrode.
  for (auto &electrode : m_electrodes) {
    const std::string &lbl = electrode.label;
    const auto cmp = electrode.comp;
    const auto &dtimes = cmp->DelayedSignalTimes(lbl);
    if (dtimes.empty()) continue;
    const size_t nt = dtimes.size();
    std::vector<double> dwp0(nt, 0.);
    std::vector<double> dwp1(nt, 0.);
    // The delayed response can reach any bin after the one the drift line
    // starts in, so the whole window is buffered; it is added to the signal
    // once, instead of taking the lock for every step and every delay time.
    std::vector<double> buffer(m_nTimeBins, 0.);
    cmp->DelayedWeightingPotentials(xs[0][0], xs[0][1], xs[0][2], lbl, dwp0);
    for (size_t i = 0; i < ns - 1; ++i) {
      cmp->DelayedWeightingPotentials(xs[i + 1][0], xs[i + 1][1], xs[i + 1][2],
                                      lbl, dwp1);
      double tPrev = ts[i];
      int binPrev = bins[i];
      double chargePrev = 0.;
      for (size_t j = 0; j < nt; ++j) {
        const double t = ts[i] + dtimes[j];
        const double charge = qm[i] * (dwp1[j] - dwp0[j]);
        const double delta = charge - chargePrev;
        const int bin = TimeBin(t, m_tStart, invBinSize, m_nTimeBins);
        const double dt = t - tPrev;
        if (dt < Small) continue;
        if (bin == binPrev) {
          // Interval is confined within one signal bin.
          if (bin >= 0 && bin < (int)m_nTimeBins) buffer[bin] += delta;
        } else {
          // Interval extends over more than one time bin.
          const double invdt = 1. / dt;
          double t0 = tPrev;
          double t1 = m_tStart + (binPrev + 1) * m_tStep;
          for (int k = binPrev; k <= bin; ++k) {
            const double f = (t1 - t0) * invdt;
            if (k >= 0 && k < (int)m_nTimeBins) buffer[k] += f * delta;
            t0 = t1;
            t1 = std::min(t0 + m_tStep, t);
          }
        }
        tPrev = t;
        binPrev = bin;
        chargePrev = charge;
      }
      dwp0.swap(dwp1);
    }
    FillBins(electrode, 0, buffer, electron, true);
  }
}

void Sensor::AddSignalWeightingField(
    const double q, const std::vector<double> &ts,
    const std::vector<std::array<double, 3>> &xs,
    const bool integrateWeightingField) {
  const size_t ns = ts.size();
  if (ns < 2) return;
  if (xs.size() != ns) {
    std::cerr << m_className << "::AddSignalWeightingField:\n"
              << "    Mismatch in size of time and coordinate vectors.\n";
    return;
  }
  if (m_debug) std::cout << m_className << "::AddSignalWeightingField: ";

  std::vector<int> bins(ns);
  const double invBinSize = 1. / m_tStep;
  for (size_t i = 0; i < ns; ++i) {
    bins[i] = TimeBin(ts[i], m_tStart, invBinSize, m_nTimeBins);
  }
  const bool electron = q < 0;

  // Compute the average velocity over each step.
  std::vector<std::array<double, 3>> vs(ns - 1);
  for (size_t i = 0; i < ns - 1; ++i) {
    vs[i].fill(0.);
    const double dt = ts[i + 1] - ts[i];
    if (dt < Small) {
      if (m_debug) std::cout << "Time step too small.\n";
      continue;
    }
    const double invdt = 1. / dt;
    vs[i][0] = (xs[i + 1][0] - xs[i][0]) * invdt;
    vs[i][1] = (xs[i + 1][1] - xs[i][1]) * invdt;
    vs[i][2] = (xs[i + 1][2] - xs[i][2]) * invdt;
  }

  // Abscissae and weights for 6-point Gaussian integration
  constexpr size_t nG = 6;
  auto tG = Numerics::GaussLegendreNodes6();
  auto wG = Numerics::GaussLegendreWeights6();
  std::array<double, nG> sG;
  for (size_t i = 0; i < nG; ++i) sG[i] = 0.5 * (1. + tG[i]);

  // Range of signal bins the drift line covers. The contributions are
  // accumulated there and added to the signal in one go, so that the lock is
  // taken once per drift line instead of once per step.
  const auto range = std::minmax_element(bins.begin(), bins.end());
  const int binFirst = std::max(*range.first, 0);
  const int binLast = std::min(*range.second, (int)m_nTimeBins - 1);
  const size_t nUsed = binLast >= binFirst ? binLast - binFirst + 1 : 0;

  for (auto &electrode : m_electrodes) {
    const std::string &lbl = electrode.label;
    const auto cmp = electrode.comp;
    if (m_debug) std::cout << "  Electrode " << electrode.label << ":\n";
    std::vector<double> buffer(nUsed, 0.);
    // Add a contribution to a bin, ignoring bins outside the time window.
    auto fill = [&](const int bin, const double value) {
      if (bin >= binFirst && bin <= binLast) buffer[bin - binFirst] += value;
    };
    for (size_t i = 0; nUsed > 0 && i < ns - 1; ++i) {
      const double dt = ts[i + 1] - ts[i];
      if (dt < Small) continue;
      const double x0 = xs[i][0];
      const double y0 = xs[i][1];
      const double z0 = xs[i][2];
      const double dx = xs[i + 1][0] - x0;
      const double dy = xs[i + 1][1] - y0;
      const double dz = xs[i + 1][2] - z0;
      // Compute the weighting field.
      double wx = 0., wy = 0., wz = 0.;
      if (integrateWeightingField) {
        for (size_t j = 0; j < nG; ++j) {
          const double x = x0 + sG[j] * dx;
          const double y = y0 + sG[j] * dy;
          const double z = z0 + sG[j] * dz;
          double fx = 0., fy = 0., fz = 0.;
          cmp->WeightingField(x, y, z, fx, fy, fz, lbl);
          wx += wG[j] * fx;
          wy += wG[j] * fy;
          wz += wG[j] * fz;
        }
        wx *= 0.5;
        wy *= 0.5;
        wz *= 0.5;
      } else {
        cmp->WeightingField(x0 + 0.5 * dx, y0 + 0.5 * dy, z0 + 0.5 * dz, wx, wy,
                            wz, lbl);
      }
      if (m_debug) {
        std::cout << "    Weighting field: (" << wx << ", " << wy << ", " << wz
                  << ")\n";
      }
      // Calculate the induced current.
      double current = -q * (wx * vs[i][0] + wy * vs[i][1] + wz * vs[i][2]);
      if (bins[i] == bins[i + 1]) {
        // Segment is confined within one signal bin.
        fill(bins[i], current * dt);
        continue;
      }
      // Segment extends over more than one time bin.
      double t0 = ts[i];
      double t1 = m_tStart + (bins[i] + 1) * m_tStep;
      for (int j = bins[i]; j <= bins[i + 1]; ++j) {
        fill(j, current * (t1 - t0));
        t0 = t1;
        t1 = std::min(t0 + m_tStep, ts[i + 1]);
      }
    }
    FillBins(electrode, binFirst, buffer, electron, false);
  }

  CountOneEvent();

  if (!m_delayedSignal) return;

  for (auto &electrode : m_electrodes) {
    const std::string &lbl = electrode.label;
    const auto cmp = electrode.comp;
    const auto &dtimes = cmp->DelayedSignalTimes(lbl);
    if (dtimes.empty()) continue;
    const size_t nt = dtimes.size();
    std::vector<double> td(nt, 0.);
    std::vector<double> id(nt, 0.);
    for (size_t i = 0; i < ns - 1; ++i) {
      const double dx = xs[i + 1][0] - xs[i][0];
      const double dy = xs[i + 1][1] - xs[i][1];
      const double dz = xs[i + 1][2] - xs[i][2];
      const double dt = ts[i + 1] - ts[i];

      if (dt < Small) {
        if (m_debug) {
          std::cout << m_className << "::AddSignalWeightingField (delayed): "
                    << "Skipping segment " << i << " with dt = " << dt << "\n";
        }
        continue;
      }
      const double invdt = 1. / dt;

      for (size_t k = 0; k < nt; ++k) {
        td[k] = ts[i] + dtimes[k];
        const double step = std::min(dtimes[k], dt);
        const double scale = step * invdt;
        double sum = 0.;
        for (size_t j = 0; j < 6; ++j) {
          const double t = dtimes[k] - sG[j] * step;
          const double s = sG[j] * scale;
          const double x = xs[i][0] + s * dx;
          const double y = xs[i][1] + s * dy;
          const double z = xs[i][2] + s * dz;
          // Calculate the delayed weighting field.
          double wx = 0., wy = 0., wz = 0.;
          cmp->DelayedWeightingField(x, y, z, t, wx, wy, wz, lbl);
          sum += (wx * vs[i][0] + wy * vs[i][1] + wz * vs[i][2]) * wG[j];
        }
        id[k] = -q * 0.5 * sum * step;
      }
      FillSignal(electrode, q, td, id, m_nAvgDelayedSignal, true);
    }
  }
}

void Sensor::AddSignalWeightingField(
    const double q, const std::vector<double> &ts,
    const std::vector<std::array<double, 3>> &xs,
    const std::vector<std::array<double, 3>> &vs, const std::vector<double> &ns,
    const int navg) {
  // Don't do anything if there are no points on the signal.
  if (ts.size() < 2) return;
  if (ts.size() != xs.size() || ts.size() != vs.size()) {
    std::cerr << m_className
              << "::AddSignalWeightingField: Mismatch in vector size.\n";
    return;
  }
  const bool aval = ns.size() == ts.size();
  const size_t nPoints = ts.size();
  if (m_debug) {
    std::cout << m_className << "::AddSignalWeightingField: Adding a "
              << nPoints << "-vector (charge " << q << ").\n";
  }

  CountOneEvent();
  for (auto &electrode : m_electrodes) {
    const std::string &lbl = electrode.label;
    const auto cmp = electrode.comp;
    std::vector<double> signal(nPoints, 0.);
    for (size_t i = 0; i < nPoints; ++i) {
      // Calculate the weighting field at this point.
      double wx = 0., wy = 0., wz = 0.;
      cmp->WeightingField(xs[i][0], xs[i][1], xs[i][2], wx, wy, wz, lbl);
      // Calculate the induced current at this point.
      signal[i] = -q * (vs[i][0] * wx + vs[i][1] * wy + vs[i][2] * wz);
      if (aval) signal[i] *= ns[i];
    }
    FillSignal(electrode, q, ts, signal, navg);
  }

  if (!m_delayedSignal) return;
  // Locations and weights for 6-point Gaussian integration
  constexpr size_t nG = 6;
  auto tG = Numerics::GaussLegendreNodes6();
  auto wG = Numerics::GaussLegendreWeights6();
  std::array<double, nG> sG;
  for (size_t i = 0; i < nG; ++i) sG[i] = 0.5 * (1. + tG[i]);

  // Calculate the delayed signals for each electrode.
  for (auto &electrode : m_electrodes) {
    const std::string &lbl = electrode.label;
    const auto cmp = electrode.comp;
    const auto &dtimes = cmp->DelayedSignalTimes(lbl);
    if (dtimes.empty()) continue;
    const size_t nt = dtimes.size();
    for (size_t k = 0; k < nPoints - 1; ++k) {
      const double t0 = ts[k];
      const double t1 = ts[k + 1];
      const double dt = t1 - t0;
      if (dt < Small) continue;
      const double invdt = 1. / dt;
      const auto &x0 = xs[k];
      const auto &x1 = xs[k + 1];
      const auto &v = vs[k];
      // Number of charge carriers on this segment. The prompt part scales
      // the current at each point by ns and interpolates linearly in
      // between, so a segment carries the mean of its two ends - the same
      // convention as qm in AddSignalWeightingPotential.
      const double w = aval ? 0.5 * (ns[k] + ns[k + 1]) : 1.;
      std::vector<double> td(nt);
      for (size_t i = 0; i < nt; ++i) {
        td[i] = t0 + dtimes[i];
      }
      std::vector<double> id(nt, 0.);
      for (size_t i = 0; i < nt; ++i) {
        // Integrate over the drift line segment.
        const double step = std::min(dtimes[i], dt);
        const double scale = step * invdt;
        const double dx = scale * (x1[0] - x0[0]);
        const double dy = scale * (x1[1] - x0[1]);
        const double dz = scale * (x1[2] - x0[2]);
        double sum = 0.;
        for (size_t j = 0; j < nG; ++j) {
          const double t = dtimes[i] - sG[j] * step;
          const double x = x0[0] + sG[j] * dx;
          const double y = x0[1] + sG[j] * dy;
          const double z = x0[2] + sG[j] * dz;
          // Calculate the delayed weighting field.
          double wx = 0., wy = 0., wz = 0.;
          cmp->DelayedWeightingField(x, y, z, t, wx, wy, wz, lbl);
          sum += (wx * v[0] + wy * v[1] + wz * v[2]) * wG[j];
        }
        id[i] = -q * w * 0.5 * sum * step;
      }
      FillSignal(electrode, q, td, id, m_nAvgDelayedSignal, true);
    }
  }
}

void Sensor::FillSignal(Electrode &electrode, const double q,
                        const std::vector<double> &ts,
                        const std::vector<double> &is, const int navg,
                        const bool delayed) {
  const bool electron = q < 0.;
  // Interpolation order.
  constexpr std::size_t k = 1;
  // Bins the drift line can reach. The contributions are accumulated there
  // and added to the signal in one go, so that the lock is taken once per
  // drift line instead of once per bin.
  // The bounds are clamped as doubles: a drift line can be arbitrarily far
  // outside the window, and the conversion to an integer would overflow.
  const double invStep = 1. / m_tStep;
  const double lo =
      std::max(0., std::floor((ts.front() - m_tStart) * invStep) - 1.);
  const double hi = std::min(double(m_nTimeBins) - 1.,
                             std::floor((ts.back() - m_tStart) * invStep) + 1.);
  if (hi < lo) return;
  const std::size_t i0 = std::size_t(lo);
  const std::size_t i1 = std::size_t(hi);
  std::vector<double> buffer(i1 - i0 + 1, 0.);
  for (std::size_t i = i0; i <= i1; ++i) {
    const double t0 = m_tStart + i * m_tStep;
    const double t1 = t0 + m_tStep;
    if (ts.front() > t1) continue;
    if (ts.back() < t0) break;
    // Integration over this bin.
    const double tmin = std::max(ts.front(), t0);
    const double tmax = std::min(ts.back(), t1);
    double sum = 0.;
    if (navg <= 0) {
      sum += (tmax - tmin) * Interpolate(is, ts, 0.5 * (tmin + tmax), k);
    } else {
      // Simpson's rule over [tmin, tmax], which is the part of the bin that
      // the drift line actually covers. The sample points have to start at
      // tmin, not at the edge of the bin: in the first and the last bin of a
      // drift line the two differ, and taking t0 would both shift the
      // interval and push samples outside the drift line, dropping terms
      // from the sum without adjusting the weights.
      const double h = 0.5 * (tmax - tmin) / navg;
      for (int j = -navg; j <= navg; ++j) {
        const int jj = j + navg;
        // Guard against rounding at the ends of the interval.
        const double t = std::min(std::max(tmin + jj * h, ts.front()),
                                  ts.back());
        if (j == -navg || j == navg) {
          sum += Interpolate(is, ts, t, k);
        } else if (jj == 2 * (jj / 2)) {
          sum += 2 * Interpolate(is, ts, t, k);
        } else {
          sum += 4 * Interpolate(is, ts, t, k);
        }
      }
      sum *= h / 3.;
    }
    buffer[i - i0] = sum;
  }
  // Add the result to the signal.
  FillBins(electrode, i0, buffer, electron, delayed);
}

void Sensor::AddInducedCharge(const double q, const double x0, const double y0,
                              const double z0, const double x1, const double y1,
                              const double z1) {
  if (m_debug) std::cout << m_className << "::AddInducedCharge:\n";
  for (auto &electrode : m_electrodes) {
    // Calculate the weighting potential at the starting point.
    auto cmp = electrode.comp;
    const double w0 = cmp->WeightingPotential(x0, y0, z0, electrode.label);
    // Calculate the weighting potential at the end point.
    const double w1 = cmp->WeightingPotential(x1, y1, z1, electrode.label);
    if (Defined(w0) && Defined(w1)) {
      electrode.charge += q * (w1 - w0);
    }
    if (m_debug) {
      std::cout << "  Electrode " << electrode.label << ":\n"
                << "    Weighting potential at (" << x0 << ", " << y0 << ", "
                << z0 << "): " << w0 << "\n"
                << "    Weighting potential at (" << x1 << ", " << y1 << ", "
                << z1 << "): " << w1 << "\n"
                << "    Induced charge: " << electrode.charge << "\n";
    }
  }
}

void Sensor::SetTimeWindow(const double tstart, const double tstep,
                           const std::size_t nsteps) {
  m_tStart = tstart;
  if (tstep <= 0.) {
    std::cerr << m_className << "::SetTimeWindow: Start time out of range.\n";
  } else {
    m_tStep = tstep;
  }

  if (nsteps == 0) {
    std::cerr << m_className << "::SetTimeWindow: Invalid number of bins.\n";
  } else {
    m_nTimeBins = nsteps;
  }

  // The cached quantities derived from the transfer function are evaluated
  // on the time grid, so they have to be recomputed.
  m_fTransferSq = -1.;
  m_fTransferDerivativeSq = -1.;
  m_fTransferFFT.clear();

  if (m_debug) {
    std::cout << m_className << "::SetTimeWindow: " << m_tStart
              << " < t [ns] < " << m_tStart + m_nTimeBins * m_tStep << "\n"
              << "    Step size: " << m_tStep << " ns\n";
  }

  std::cout << m_className << "::SetTimeWindow: Resetting all signals.\n";
  for (auto &electrode : m_electrodes) {
    electrode.signal.assign(m_nTimeBins, 0.);
    electrode.electronSignal.assign(m_nTimeBins, 0.);
    electrode.ionSignal.assign(m_nTimeBins, 0.);
    electrode.delayedSignal.assign(m_nTimeBins, 0.);
    electrode.delayedElectronSignal.assign(m_nTimeBins, 0.);
    electrode.delayedIonSignal.assign(m_nTimeBins, 0.);
    electrode.integrated = false;
  }
  m_nEvents = 0;
  // Reset the cached FFT of the transfer function
  // because it depends on the number of time bins.
  m_fTransferFFT.clear();
}

double Sensor::GetElectronSignal(const std::string &label,
                                 const std::size_t bin) {
  if (m_nEvents == 0) return 0.;
  if (bin >= m_nTimeBins) return 0.;
  double sig = 0.;
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) sig += electrode.electronSignal[bin];
  }
  return ElementaryCharge * sig / (m_nEvents * m_tStep);
}

double Sensor::GetIonSignal(const std::string &label, const std::size_t bin) {
  if (m_nEvents == 0) return 0.;
  if (bin >= m_nTimeBins) return 0.;
  double sig = 0.;
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) sig += electrode.ionSignal[bin];
  }
  return ElementaryCharge * sig / (m_nEvents * m_tStep);
}

double Sensor::GetDelayedElectronSignal(const std::string &label,
                                        const std::size_t bin) {
  if (m_nEvents == 0) return 0.;
  if (bin >= m_nTimeBins) return 0.;
  double sig = 0.;
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) sig += electrode.delayedElectronSignal[bin];
  }
  return ElementaryCharge * sig / (m_nEvents * m_tStep);
}

double Sensor::GetDelayedIonSignal(const std::string &label,
                                   const std::size_t bin) {
  if (m_nEvents == 0) return 0.;
  if (bin >= m_nTimeBins) return 0.;
  double sig = 0.;
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) sig += electrode.delayedIonSignal[bin];
  }
  return ElementaryCharge * sig / (m_nEvents * m_tStep);
}

void Sensor::SetSignal(const std::string &label, const std::size_t bin,
                       const double signal) {
  if (bin >= m_nTimeBins) return;
  CountOneEvent();
  const double scale = m_nEvents * m_tStep / ElementaryCharge;
  for (auto &electrode : m_electrodes) {
    if (electrode.label == label) {
      electrode.signal[bin] = scale * signal;
      break;
    }
  }
}

void Sensor::SetSignal(const std::string &label, const std::vector<double> &ts,
                       const std::vector<double> &is) {
  constexpr double q = -1.;
  constexpr int navg = 0;
  CountOneEvent();
  for (auto &electrode : m_electrodes) {
    if (electrode.label == label) {
      FillSignal(electrode, q, ts, is, navg, false);
      break;
    }
  }
}

double Sensor::GetSignal(const std::string &label, const std::size_t bin) {
  if (m_nEvents == 0) return 0.;
  if (bin >= m_nTimeBins) return 0.;
  double sig = 0.;
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) sig += electrode.signal[bin];
  }
  return ElementaryCharge * sig / (m_nEvents * m_tStep);
}

double Sensor::GetSignal(const std::string &label, const std::size_t bin,
                         const int comp) {
  if (m_nEvents == 0) return 0.;
  if (bin >= m_nTimeBins) return 0.;
  double sig = 0.;
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) {
      switch (comp) {
        case 1: {
          sig += electrode.signal[bin] - electrode.delayedSignal[bin];
          break;
        }
        case 2: {
          sig += electrode.delayedSignal[bin];
          break;
        }
        default:
          sig += electrode.signal[bin];
      }
    }
  }
  return ElementaryCharge * sig / (m_nEvents * m_tStep);
}

double Sensor::GetPromptSignal(const std::string &label,
                               const std::size_t bin) {
  if (m_nEvents == 0) return 0.;
  if (bin >= m_nTimeBins) return 0.;
  double sig = 0.;
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label)
      sig += electrode.signal[bin] - electrode.delayedSignal[bin];
  }
  return ElementaryCharge * sig / (m_nEvents * m_tStep);
}

double Sensor::GetDelayedSignal(const std::string &label,
                                const std::size_t bin) {
  if (m_nEvents == 0) return 0.;
  if (bin >= m_nTimeBins) return 0.;
  double sig = 0.;
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) sig += electrode.delayedSignal[bin];
  }
  return ElementaryCharge * sig / (m_nEvents * m_tStep);
}

std::vector<double> Sensor::AccumulateSignal(const std::string &label,
                                             const SignalType type) {
  std::vector<double> sig(m_nTimeBins, 0.);
  if (m_nEvents == 0) return sig;
  for (const auto &electrode : m_electrodes) {
    if (electrode.label != label) continue;
    for (std::size_t i = 0; i < m_nTimeBins; ++i) {
      switch (type) {
        case SignalType::Prompt:
          sig[i] += electrode.signal[i] - electrode.delayedSignal[i];
          break;
        case SignalType::Delayed:
          sig[i] += electrode.delayedSignal[i];
          break;
        case SignalType::Electron:
          sig[i] += electrode.electronSignal[i];
          break;
        case SignalType::Ion:
          sig[i] += electrode.ionSignal[i];
          break;
        case SignalType::DelayedElectron:
          sig[i] += electrode.delayedElectronSignal[i];
          break;
        case SignalType::DelayedIon:
          sig[i] += electrode.delayedIonSignal[i];
          break;
        default:
          sig[i] += electrode.signal[i];
      }
    }
  }
  const double scale = ElementaryCharge / (m_nEvents * m_tStep);
  for (auto &x : sig) x *= scale;
  return sig;
}

std::vector<double> Sensor::GetSignal(const std::string &label) {
  return AccumulateSignal(label, SignalType::Total);
}

std::vector<double> Sensor::GetPromptSignal(const std::string &label) {
  return AccumulateSignal(label, SignalType::Prompt);
}

std::vector<double> Sensor::GetDelayedSignal(const std::string &label) {
  return AccumulateSignal(label, SignalType::Delayed);
}

std::vector<double> Sensor::GetElectronSignal(const std::string &label) {
  return AccumulateSignal(label, SignalType::Electron);
}

std::vector<double> Sensor::GetIonSignal(const std::string &label) {
  return AccumulateSignal(label, SignalType::Ion);
}

std::vector<double> Sensor::GetDelayedElectronSignal(
    const std::string &label) {
  return AccumulateSignal(label, SignalType::DelayedElectron);
}

std::vector<double> Sensor::GetDelayedIonSignal(const std::string &label) {
  return AccumulateSignal(label, SignalType::DelayedIon);
}

std::vector<double> Sensor::GetTimes() const {
  std::vector<double> ts(m_nTimeBins, 0.);
  for (std::size_t i = 0; i < m_nTimeBins; ++i) {
    ts[i] = m_tStart + (i + 0.5) * m_tStep;
  }
  return ts;
}

double Sensor::GetInducedCharge(const std::string &label) {
  if (m_nEvents == 0) return 0.;
  double charge = 0.;
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) charge += electrode.charge;
  }

  return charge / m_nEvents;
}

void Sensor::SetTransferFunction(std::function<double(double)> f) {
  if (!f) {
    std::cerr << m_className << "::SetTransferFunction: Empty function.\n";
    return;
  }
  m_fTransfer = f;
  m_shaper = nullptr;
  m_fTransferTab.clear();
  m_fTransferSq = -1.;
  m_fTransferDerivativeSq = -1.;
  m_fTransferFFT.clear();
}

void Sensor::SetTransferFunction(const std::vector<double> &times,
                                 const std::vector<double> &values) {
  if (times.empty() || values.empty()) {
    std::cerr << m_className << "::SetTransferFunction: Empty vector.\n";
    return;
  } else if (times.size() != values.size()) {
    std::cerr << m_className << "::SetTransferFunction:\n"
              << "    Time and value vectors must have same size.\n";
    return;
  }
  const auto n = times.size();
  m_fTransferTab.clear();
  for (std::size_t i = 0; i < n; ++i) {
    m_fTransferTab.emplace_back(std::make_pair(times[i], values[i]));
  }
  std::sort(m_fTransferTab.begin(), m_fTransferTab.end());
  m_fTransfer = nullptr;
  m_shaper = nullptr;
  m_fTransferSq = -1.;
  m_fTransferDerivativeSq = -1.;
  m_fTransferFFT.clear();
}

void Sensor::SetTransferFunction(Shaper &shaper) {
  m_shaper = &shaper;
  m_fTransfer = nullptr;
  m_fTransferTab.clear();
  m_fTransferSq = -1.;
  m_fTransferDerivativeSq = -1.;
  m_fTransferFFT.clear();
}

void Sensor::PlotTransferFunction() {
  const std::string name = ViewBase::FindUnusedCanvasName("cTransferFunction");
  std::vector<double> t;
  std::vector<double> f;
  for (std::size_t i = 0; i < m_nTimeBins; ++i) {
    // Positive time part.
    t.push_back(i * m_tStep);
    f.push_back(GetTransferFunction(i * m_tStep));
  }
  if (t.empty()) return;
  double fmin = *std::min_element(f.begin(), f.end());
  double fmax = *std::max_element(f.begin(), f.end());
  double df = fmax - fmin;
  if (fabs(df) < 1.e-6) {
    fmin -= 1.;
    fmax += 1.;
  } else {
    fmax += 0.1 * df;
    if (fmin < 0.) fmin -= 0.1 * df;
  }

  TCanvas *cf = new TCanvas(name.c_str(), "Transfer Function");
  cf->SetGridx();
  cf->SetGridy();
  cf->DrawFrame(0., fmin, m_nTimeBins * m_tStep, fmax,
                ";time [ns]; transfer function");
  TGraph graph;
  graph.SetLineWidth(4);
  graph.SetLineColor(kBlue + 2);
  graph.DrawGraph(t.size(), t.data(), f.data(), "l");
  gPad->Update();
}

double Sensor::InterpolateTransferFunctionTable(const double t) const {
  if (m_fTransferTab.empty()) return 0.;
  // Don't extrapolate beyond the range defined in the table.
  if (t < m_fTransferTab.front().first || t > m_fTransferTab.back().first) {
    return 0.;
  }
  // Find the proper interval in the table.
  const auto begin = m_fTransferTab.cbegin();
  const auto end = m_fTransferTab.cend();
  const auto it1 = std::upper_bound(begin, end, std::make_pair(t, 0.));
  if (it1 == end) return 0.;
  if (it1 == begin) return m_fTransferTab.front().second;
  const auto it0 = std::prev(it1);
  const double t0 = (*it0).first;
  const double t1 = (*it1).first;
  const double f = t0 == t1 ? 0. : (t - t0) / (t1 - t0);
  // Linear interpolation.
  return (*it0).second * (1. - f) + (*it1).second * f;
}

double Sensor::GetTransferFunction(const double t) {
  if (m_fTransfer) {
    return m_fTransfer(t);
  } else if (m_shaper) {
    return m_shaper->Shape(t);
  }
  return InterpolateTransferFunctionTable(t);
}

void Sensor::PrintTransferFunction() {
  std::cout << m_className << "::PrintTransferFunction:\n";
  if (m_fTransfer) {
    std::cout << "    User-defined function.";
  } else if (m_shaper) {
    std::string shaperType = "Unknown";
    if (m_shaper->IsUnipolar()) {
      shaperType = "Unipolar";
    } else if (m_shaper->IsBipolar()) {
      shaperType = "Bipolar";
    }
    std::size_t n = 1;
    double tp = 0.;
    m_shaper->GetParameters(n, tp);
    std::printf("    %s shaper with order %lu and %5.1f ns peaking time.\n",
                shaperType.c_str(), n, tp);
  } else if (!m_fTransferTab.empty()) {
    std::cout << "    Table with " << m_fTransferTab.size() << " entries.\n";
  } else {
    std::cout << "    No transfer function set.\n";
    return;
  }
  std::cout << "      Time [ns]    Transfer function\n";
  const double dt = m_nTimeBins * m_tStep / 10.;
  for (size_t i = 0; i < 10; ++i) {
    const double t = m_tStart + (i + 0.5) * dt;
    const double f = GetTransferFunction(t);
    std::printf("    %10.3f      %10.5f\n", t, f);
  }
}

bool Sensor::ConvoluteSignal(const std::string &label, const bool fft) {
  if (!m_fTransfer && !m_shaper && m_fTransferTab.empty()) {
    std::cerr << m_className << "::ConvoluteSignal: "
              << "Transfer function not set.\n";
    return false;
  }
  if (m_nEvents == 0) {
    std::cerr << m_className << "::ConvoluteSignal: No signals present.\n";
    return false;
  }

  if (fft) return ConvoluteSignalFFT(label);
  std::vector<double> cnvTab;
  MakeTransferFunctionTable(cnvTab);
  // Loop over all electrodes.
  for (auto &electrode : m_electrodes) {
    if (label != electrode.label) continue;
    ConvoluteSignal(electrode, cnvTab);
    return true;
  }
  return false;
}

bool Sensor::ConvoluteSignals(const bool fft) {
  if (!m_fTransfer && !m_shaper && m_fTransferTab.empty()) {
    std::cerr << m_className << "::ConvoluteSignals: "
              << "Transfer function not set.\n";
    return false;
  }
  if (m_nEvents == 0) {
    std::cerr << m_className << "::ConvoluteSignals: No signals present.\n";
    return false;
  }

  if (fft) return ConvoluteSignalFFT();
  std::vector<double> cnvTab;
  MakeTransferFunctionTable(cnvTab);
  // Loop over all electrodes.
  for (auto &electrode : m_electrodes) ConvoluteSignal(electrode, cnvTab);
  return true;
}

void Sensor::MakeTransferFunctionTable(std::vector<double> &cnvTab) {
  // Set the range where the transfer function is valid.
  constexpr double cnvMin = 0.;
  constexpr double cnvMax = 1.e10;

  cnvTab.assign(2 * m_nTimeBins - 1, 0.);
  const std::size_t offset = m_nTimeBins - 1;
  // Evaluate the transfer function.
  for (std::size_t i = 0; i < m_nTimeBins; ++i) {
    // Negative time part.
    double t = (-int(i)) * m_tStep;
    if (t < cnvMin || t > cnvMax) {
      cnvTab[offset - i] = 0.;
    } else {
      cnvTab[offset - i] = GetTransferFunction(t);
    }
    if (i == 0) continue;
    // Positive time part.
    t = i * m_tStep;
    if (t < cnvMin || t > cnvMax) {
      cnvTab[offset + i] = 0.;
    } else {
      cnvTab[offset + i] = GetTransferFunction(t);
    }
  }
}

void Sensor::ConvoluteSignal(Electrode &electrode,
                             const std::vector<double> &tab) {
  // Do the convolution. The transfer function is taken to be zero at
  // negative times, so only the bins up to j contribute. All signal arrays
  // are convoluted in the same pass, so that each value of the transfer
  // function is fetched only once.
  const auto arrays = SignalArrays(electrode);
  const std::size_t nArrays = arrays.size();
  const std::size_t offset = m_nTimeBins - 1;
  std::vector<const double *> in(nArrays, nullptr);
  std::vector<std::vector<double> > out(nArrays);
  for (std::size_t i = 0; i < nArrays; ++i) {
    in[i] = arrays[i]->data();
    out[i].assign(m_nTimeBins, 0.);
  }
  std::vector<double> sum(nArrays, 0.);
  for (std::size_t j = 0; j < m_nTimeBins; ++j) {
    std::fill(sum.begin(), sum.end(), 0.);
    for (std::size_t k = 0; k <= j; ++k) {
      const double w = tab[offset + j - k];
      if (w == 0.) continue;
      for (std::size_t i = 0; i < nArrays; ++i) sum[i] += w * in[i][k];
    }
    for (std::size_t i = 0; i < nArrays; ++i) out[i][j] = m_tStep * sum[i];
  }
  for (std::size_t i = 0; i < nArrays; ++i) arrays[i]->swap(out[i]);
  electrode.integrated = true;
}

bool Sensor::ConvoluteSignalFFT() {
  // The number of samples must be a power of 2 and at least
  // 2 * m_nTimeBins - 1, so that the (circular) FFT convolution
  // is equivalent to a linear one.
  const std::size_t nn = exp2(ceil(log2(2 * m_nTimeBins - 1)));

  if (!m_cacheTransferFunction || m_fTransferFFT.size() != 2 * (nn + 1)) {
    // (Re-)compute the FFT of the transfer function.
    m_fTransferFFT.assign(2 * (nn + 1), 0.);
    for (std::size_t i = 0; i < m_nTimeBins; ++i) {
      m_fTransferFFT[2 * i + 1] = GetTransferFunction(i * m_tStep);
    }
    FFT(m_fTransferFFT, false, nn);
  }

  for (auto &electrode : m_electrodes) {
    ConvoluteSignalFFT(electrode, m_fTransferFFT, nn);
  }
  return true;
}

bool Sensor::ConvoluteSignalFFT(const std::string &label) {
  // The number of samples must be a power of 2 and at least
  // 2 * m_nTimeBins - 1, so that the (circular) FFT convolution
  // is equivalent to a linear one.
  const std::size_t nn = exp2(ceil(log2(2 * m_nTimeBins - 1)));

  if (!m_cacheTransferFunction || m_fTransferFFT.size() != 2 * (nn + 1)) {
    // (Re-)compute the FFT of the transfer function.
    m_fTransferFFT.assign(2 * (nn + 1), 0.);
    for (std::size_t i = 0; i < m_nTimeBins; ++i) {
      m_fTransferFFT[2 * i + 1] = GetTransferFunction(i * m_tStep);
    }
    FFT(m_fTransferFFT, false, nn);
  }

  for (auto &electrode : m_electrodes) {
    if (label != electrode.label) continue;
    ConvoluteSignalFFT(electrode, m_fTransferFFT, nn);
    return true;
  }
  return false;
}

void Sensor::ConvoluteSignalFFT(Electrode &electrode,
                                const std::vector<double> &tab,
                                const std::size_t nn) {
  for (auto signal : SignalArrays(electrode)) {
    std::vector<double> g(2 * (nn + 1), 0.);
    for (std::size_t i = 0; i < m_nTimeBins; ++i) {
      g[2 * i + 1] = (*signal)[i];
    }
    FFT(g, false, nn);
    for (std::size_t i = 0; i < nn; ++i) {
      const double fr = tab[2 * i + 1];
      const double fi = tab[2 * i + 2];
      const double gr = g[2 * i + 1];
      const double gi = g[2 * i + 2];
      g[2 * i + 1] = fr * gr - fi * gi;
      g[2 * i + 2] = fr * gi + gr * fi;
    }
    FFT(g, true, nn);
    const double scale = m_tStep / nn;
    for (std::size_t i = 0; i < m_nTimeBins; ++i) {
      (*signal)[i] = scale * g[2 * i + 1];
    }
  }
  electrode.integrated = true;
}

bool Sensor::IntegrateSignals() {
  if (m_nEvents == 0) {
    std::cerr << m_className << "::IntegrateSignals: No signals present.\n";
    return false;
  }

  for (auto &electrode : m_electrodes) IntegrateSignal(electrode);
  return true;
}

bool Sensor::IntegrateSignal(const std::string &label) {
  if (m_nEvents == 0) {
    std::cerr << m_className << "::IntegrateSignal: No signals present.\n";
    return false;
  }

  for (auto &electrode : m_electrodes) {
    if (label != electrode.label) continue;
    IntegrateSignal(electrode);
    return true;
  }
  std::cerr << m_className << "::IntegrateSignal: Electrode " << label
            << " not found.\n";
  return false;
}

void Sensor::IntegrateSignal(Electrode &electrode) {
  for (auto signal : SignalArrays(electrode)) {
    for (std::size_t j = 0; j < m_nTimeBins; ++j) {
      (*signal)[j] *= m_tStep;
      if (j > 0) (*signal)[j] += (*signal)[j - 1];
    }
  }
  electrode.integrated = true;
}

bool Sensor::IsIntegrated(const std::string &label) const {
  for (const auto &electrode : m_electrodes) {
    if (electrode.label == label) return electrode.integrated;
  }
  return false;
}

bool Sensor::DelayAndSubtractFraction(const double td, const double f) {
  const int offset = int(td / m_tStep);
  const int nBins = m_nTimeBins;
  std::vector<double> tmp(m_nTimeBins, 0.);
  for (auto &electrode : m_electrodes) {
    for (auto signal : SignalArrays(electrode)) {
      for (std::size_t j = 0; j < m_nTimeBins; ++j) {
        const int bin = static_cast<int>(j) - offset;
        const double delayed = (bin < 0 || bin >= nBins) ? 0. : (*signal)[bin];
        tmp[j] = delayed - f * (*signal)[j];
      }
      signal->swap(tmp);
    }
  }
  return true;
}

void Sensor::AddWhiteNoise(const std::string &label, const double enc,
                           const bool poisson, const double q0) {
  if (!m_fTransfer && !m_shaper && m_fTransferTab.empty()) {
    std::cerr << m_className << "::AddWhiteNoise: Transfer function not set.\n";
    return;
  }
  CountOneEvent();

  const double f2 = TransferFunctionSq();
  if (f2 < 0.) {
    std::cerr << m_className << "::AddWhiteNoise:\n"
              << "  Could not calculate transfer function integral.\n";
    return;
  }

  for (auto &electrode : m_electrodes) {
    if (label != electrode.label) continue;
    AddWhiteNoise(electrode, enc, poisson, q0, f2);
    break;
  }
}

void Sensor::AddWhiteNoise(const double enc, const bool poisson,
                           const double q0) {
  if (!m_fTransfer && !m_shaper && m_fTransferTab.empty()) {
    std::cerr << m_className << "::AddWhiteNoise: Transfer function not set.\n";
    return;
  }
  CountOneEvent();

  const double f2 = TransferFunctionSq();
  if (f2 < 0.) {
    std::cerr << m_className << "::AddWhiteNoise:\n"
              << "  Could not calculate transfer function integral.\n";
    return;
  }

  for (auto &electrode : m_electrodes) {
    AddWhiteNoise(electrode, enc, poisson, q0, f2);
  }
}

void Sensor::AddWhiteNoise(Electrode &electrode, const double enc,
                           const bool poisson, const double q0,
                           const double f2) {
  // The signals are accumulated over m_nEvents events and divided by
  // m_nEvents when they are retrieved. Scale the noise accordingly, such
  // that the ENC of the signal returned by GetSignal is the requested one.
  const double scale = m_nEvents;
  if (poisson) {
    // Frequency of random delta pulses to model noise.
    const double nu = (enc * enc / (q0 * q0)) / f2;
    // Average number of delta pulses in a time bin.
    const double avg = nu * m_tStep;
    // Sample the number of pulses in each bin and subtract the mean.
    // Distributing a Poisson-distributed number of pulses uniformly over
    // the time bins is equivalent to sampling the number of pulses in each
    // bin from a Poisson distribution with mean nu * dt.
    const double offset = scale * q0 * avg;
    for (std::size_t j = 0; j < m_nTimeBins; ++j) {
      electrode.signal[j] += scale * q0 * RndmPoisson(avg) - offset;
    }
  } else {
    // Gaussian approximation.
    const double sigma = scale * enc * sqrt(m_tStep / f2);
    for (std::size_t j = 0; j < m_nTimeBins; ++j) {
      electrode.signal[j] += RndmGaussian(0., sigma);
    }
  }
}

void Sensor::AddSeriesNoise(const std::string &label, const double enc) {
  if (!m_fTransfer && !m_shaper && m_fTransferTab.empty()) {
    std::cerr << m_className << "::AddSeriesNoise: Transfer function not set.\n";
    return;
  }
  CountOneEvent();

  const double f2d = TransferFunctionDerivativeSq();
  if (f2d < 0.) {
    std::cerr << m_className << "::AddSeriesNoise:\n"
              << "  Could not calculate transfer function integral.\n";
    return;
  }

  for (auto &electrode : m_electrodes) {
    if (label != electrode.label) continue;
    AddSeriesNoise(electrode, enc, f2d);
    break;
  }
}

void Sensor::AddSeriesNoise(const double enc) {
  if (!m_fTransfer && !m_shaper && m_fTransferTab.empty()) {
    std::cerr << m_className << "::AddSeriesNoise: Transfer function not set.\n";
    return;
  }
  CountOneEvent();

  const double f2d = TransferFunctionDerivativeSq();
  if (f2d < 0.) {
    std::cerr << m_className << "::AddSeriesNoise:\n"
              << "  Could not calculate transfer function integral.\n";
    return;
  }

  for (auto &electrode : m_electrodes) {
    AddSeriesNoise(electrode, enc, f2d);
  }
}

void Sensor::AddSeriesNoise(Electrode &electrode, const double enc,
                            const double f2d) {
  // See AddWhiteNoise for the m_nEvents scaling.
  const double scale = m_nEvents;
  // Series noise is white noise differentiated by the input network.
  // Instead of convoluting the noise with the derivative of the transfer
  // function, we convolute the derivative of the noise with the transfer
  // function itself, which is equivalent (integration by parts) and does
  // not require the derivative of the transfer function to be evaluated.
  const double sigma = scale * enc / sqrt(m_tStep * f2d);
  double prev = 0.;
  for (std::size_t j = 0; j < m_nTimeBins; ++j) {
    const double a = RndmGaussian(0., sigma);
    electrode.signal[j] += a - prev;
    prev = a;
  }
}

std::function<double(double)> Sensor::NoiseSpectrum(const NoiseType type) {
  // A noise voltage at the input is converted to a noise current by the
  // detector capacitance, which brings in a factor omega.
  switch (type) {
    case NoiseType::Series:
      return [](const double omega) { return omega * omega; };
    case NoiseType::Flicker:
      return [](const double omega) { return omega; };
    case NoiseType::Parallel:
    default:
      break;
  }
  return [](const double) { return 1.; };
}

bool Sensor::ToNoiseType(const std::string &type, NoiseType &noiseType) const {
  std::string t = type;
  std::transform(t.begin(), t.end(), t.begin(), toupper);
  if (t == "PARALLEL" || t == "WHITE") {
    noiseType = NoiseType::Parallel;
  } else if (t == "SERIES") {
    noiseType = NoiseType::Series;
  } else if (t == "FLICKER" || t == "1/F") {
    noiseType = NoiseType::Flicker;
  } else {
    std::cerr << m_className << "::AddNoise: Unknown noise type \"" << type
              << "\".\n"
              << "    Expected \"parallel\", \"series\" or \"flicker\".\n";
    return false;
  }
  return true;
}

void Sensor::AddNoise(const std::string &label, const double enc,
                      const std::string &type) {
  NoiseType noiseType = NoiseType::Parallel;
  if (!ToNoiseType(type, noiseType)) return;
  AddNoise(label, enc, noiseType);
}

void Sensor::AddNoise(const double enc, const std::string &type) {
  NoiseType noiseType = NoiseType::Parallel;
  if (!ToNoiseType(type, noiseType)) return;
  AddNoise(enc, noiseType);
}

void Sensor::AddNoise(const std::string &label, const double enc,
                      const NoiseType type) {
  AddNoise(label, enc, NoiseSpectrum(type));
}

void Sensor::AddNoise(const double enc, const NoiseType type) {
  AddNoise(enc, NoiseSpectrum(type));
}

void Sensor::AddNoise(const std::string &label, const double enc,
                      std::function<double(double)> psd) {
  for (auto &electrode : m_electrodes) {
    if (label != electrode.label) continue;
    AddNoise(electrode, enc, psd);
    return;
  }
}

void Sensor::AddNoise(const double enc, std::function<double(double)> psd) {
  for (auto &electrode : m_electrodes) {
    if (!AddNoise(electrode, enc, psd)) return;
  }
}

bool Sensor::AddNoise(Electrode &electrode, const double enc,
                      const std::function<double(double)> &psd) {
  if (!m_fTransfer && !m_shaper && m_fTransferTab.empty()) {
    std::cerr << m_className << "::AddNoise: Transfer function not set.\n";
    return false;
  }
  if (!psd) {
    std::cerr << m_className << "::AddNoise: Spectrum not set.\n";
    return false;
  }
  // The noise generated here is the one at the output of the shaper, so it
  // must not be convoluted with the transfer function again.
  if (!electrode.integrated) {
    std::cerr << m_className << "::AddNoise:\n"
              << "    The signal on electrode " << electrode.label
              << " has not been convoluted with the transfer function.\n"
              << "    Call ConvoluteSignal(s) first, or use AddWhiteNoise "
              << "or AddSeriesNoise.\n";
    return false;
  }
  const double f2 = TransferFunctionSq();
  if (f2 < 0.) {
    std::cerr << m_className << "::AddNoise:\n"
              << "    Could not calculate transfer function integral.\n";
    return false;
  }
  CountOneEvent();

  // The number of samples must be a power of 2 and at least
  // 2 * m_nTimeBins - 1. The noise sequence is periodic with this length,
  // so it does not wrap around within the time window.
  const std::size_t nn = exp2(ceil(log2(2 * m_nTimeBins - 1)));

  // Transfer function in the frequency domain.
  if (!m_cacheTransferFunction || m_fTransferFFT.size() != 2 * (nn + 1)) {
    m_fTransferFFT.assign(2 * (nn + 1), 0.);
    for (std::size_t i = 0; i < m_nTimeBins; ++i) {
      m_fTransferFFT[2 * i + 1] = GetTransferFunction(i * m_tStep);
    }
    FFT(m_fTransferFFT, false, nn);
  }

  // Amplitude of the noise in each frequency bin, and the sums needed to
  // normalise it. With F the Fourier transform of the transfer function f,
  // the sums of |F|^2 and of psd * |F|^2 over the frequency bins, divided by
  // the number of samples, are the variance of the noise at the output for a
  // white and for the requested spectrum, respectively.
  const double dOmega = TwoPi / (nn * m_tStep);
  std::vector<double> amplitude(nn, 0.);
  double sumF = 0.;
  double sumP = 0.;
  for (std::size_t k = 0; k < nn; ++k) {
    const double re = m_fTransferFFT[2 * k + 1];
    const double im = m_fTransferFFT[2 * k + 2];
    const double mag2 = re * re + im * im;
    // Bins above the Nyquist frequency correspond to negative frequencies.
    const double omega = dOmega * (k <= nn / 2 ? k : nn - k);
    const double w = psd(omega);
    if (w < 0. || !std::isfinite(w)) {
      std::cerr << m_className << "::AddNoise:\n"
                << "    Spectral density is negative or not finite at omega = "
                << omega << " rad/ns.\n";
      return false;
    }
    amplitude[k] = sqrt(w * mag2);
    sumF += mag2;
    sumP += w * mag2;
  }
  if (sumF <= 0. || sumP <= 0.) {
    std::cerr << m_className << "::AddNoise:\n"
              << "    Transfer function or spectrum vanishes identically.\n";
    return false;
  }
  // Peak amplitude (gain) of the transfer function. The integral of the
  // transfer function squared is normalised to unit peak amplitude, so
  // sum |F|^2 / nn = sum f^2 = g^2 * f2 / dt.
  const double g = sqrt((sumF / nn) * m_tStep / f2);

  // Filter a sequence of Gaussian random numbers with the amplitude
  // calculated above.
  std::vector<double> noise(2 * (nn + 1), 0.);
  for (std::size_t i = 0; i < nn; ++i) noise[2 * i + 1] = RndmGaussian();
  FFT(noise, false, nn);
  for (std::size_t k = 0; k < nn; ++k) {
    noise[2 * k + 1] *= amplitude[k];
    noise[2 * k + 2] *= amplitude[k];
  }
  FFT(noise, true, nn);

  // Scale the sequence such that the noise at the output corresponds to the
  // requested ENC. As in AddWhiteNoise, the signals are accumulated over
  // m_nEvents events and divided by m_nEvents * m_tStep when retrieved.
  const double scale =
      enc * g * m_nEvents * m_tStep / (sqrt(sumP / nn) * nn);
  for (std::size_t j = 0; j < m_nTimeBins; ++j) {
    electrode.signal[j] += scale * noise[2 * j + 1];
  }
  return true;
}

double Sensor::TransferFunctionSq() {
  if (m_fTransferSq >= 0.) return m_fTransferSq;
  double integral = -1.;
  if (m_fTransfer) {
    std::function<double(double)> fsq = [this](double x) {
      const double y = m_fTransfer(x);
      return y * y;
    };
    constexpr double epsrel = 1.e-8;
    double err = 0.;
    std::size_t stat = 0;
    Numerics::QUADPACK::qagi(fsq, 0., 1, 0., epsrel, integral, err, stat);
    // Find the peak value.
    std::size_t imax = 0;
    double ymax = m_fTransfer(0.);
    for (std::size_t i = 0; i < m_nTimeBins; ++i) {
      const double y = m_fTransfer(m_tStep * (i + 0.5));
      if (y > ymax) {
        ymax = y;
        imax = i;
      }
    }
    double tmax = m_tStep * imax;
    for (std::size_t i = 0; i < 10; ++i) {
      const double y = m_fTransfer(tmax);
      if (y > ymax) ymax = y;
      tmax += 0.1 * m_tStep;
    }
    if (fabs(ymax) > Garfield::Small) {
      const double scale = 1. / (ymax * ymax);
      integral *= scale;
    }
  } else if (m_shaper) {
    integral = m_shaper->TransferFuncSq();
  } else {
    integral = Trapezoid2(m_fTransferTab);
  }
  if (m_cacheTransferFunction) m_fTransferSq = integral;
  return integral;
}

double Sensor::TransferFunctionDerivativeSq() {
  if (m_fTransferDerivativeSq >= 0.) return m_fTransferDerivativeSq;
  const double f2 = TransferFunctionSq();
  if (f2 < 0.) return -1.;
  // Sum up the transfer function squared and the squared finite differences
  // of the transfer function, on the same grid as used by the convolution
  // (where the transfer function is taken to be zero at negative times).
  // Taking the ratio of the two sums means that the normalisation of the
  // transfer function to unit peak amplitude - which is already included in
  // the integral of the transfer function squared - does not have to be
  // evaluated again, and that the result is consistent with the finite
  // difference which is actually applied to the noise sequence.
  double s0 = 0.;
  double s1 = 0.;
  double fPrev = 0.;
  for (std::size_t i = 0; i < m_nTimeBins; ++i) {
    const double f = GetTransferFunction(i * m_tStep);
    const double df = (f - fPrev) / m_tStep;
    s0 += f * f;
    s1 += df * df;
    fPrev = f;
  }
  if (s0 < Small) return -1.;
  const double integral = f2 * s1 / s0;
  if (m_cacheTransferFunction) m_fTransferDerivativeSq = integral;
  return integral;
}

bool Sensor::ComputeThresholdCrossings(const double thr,
                                       const std::string &label, int &n) {
  // Reset the list of threshold crossings.
  m_thresholdCrossings.clear();
  m_thresholdLevel = thr;
  n = 0;

  // Set the interpolation order.
  int iOrder = 1;

  if (m_nEvents == 0) {
    std::cerr << m_className << "::ComputeThresholdCrossings: "
              << "No signals present.\n";
    return false;
  }
  // Compute the total signal.
  std::vector<double> signal(m_nTimeBins, 0.);
  // Loop over the electrodes.
  bool foundLabel = false;
  for (const auto &electrode : m_electrodes) {
    if (electrode.label != label) continue;
    foundLabel = true;
    if (!electrode.integrated) {
      std::cerr << m_className << "::ComputeThresholdCrossings:\n    "
                << "Warning: signal on electrode " << label
                << " has not been integrated/convoluted.\n";
    }
    for (std::size_t i = 0; i < m_nTimeBins; ++i) {
      signal[i] += electrode.signal[i];
    }
  }
  if (!foundLabel) {
    std::cerr << m_className << "::ComputeThresholdCrossings: Electrode "
              << label << " not found.\n";
    return false;
  }
  const double scale = ElementaryCharge / (m_nEvents * m_tStep);
  for (std::size_t i = 0; i < m_nTimeBins; ++i) signal[i] *= scale;

  // Establish the range.
  const double vMin = *std::min_element(std::begin(signal), std::end(signal));
  const double vMax = *std::max_element(std::begin(signal), std::end(signal));
  if (m_debug) std::cout << m_className << "::ComputeThresholdCrossings:\n";
  if (thr < vMin || thr > vMax) {
    if (m_debug) {
      std::cout << "    Threshold outside the range [" << vMin << ", " << vMax
                << "]\n";
    }
    return true;
  }

  // Check both rising and falling edges.
  constexpr std::array<int, 2> directions = {1, -1};
  for (const auto dir : directions) {
    const bool up = dir > 0;
    if (m_debug) {
      if (up) {
        std::cout << "  Hunting for rising edges.\n";
      } else {
        std::cout << "  Hunting for falling edges.\n";
      }
    }
    // Initialise the vectors.
    std::vector<double> ts = {m_tStart + 0.5 * m_tStep};
    std::vector<double> vs = {signal[0]};
    // Scan the signal.
    for (std::size_t i = 1; i < m_nTimeBins; ++i) {
      // Compute the vector element.
      const double tNew = m_tStart + (i + 0.5) * m_tStep;
      const double vNew = signal[i];
      // If still increasing or decreasing, add to the vector.
      if ((up && vNew > vs.back()) || (!up && vNew < vs.back())) {
        ts.push_back(tNew);
        vs.push_back(vNew);
        continue;
      }
      // Otherwise see whether we crossed the threshold level.
      if ((vs[0] - thr) * (thr - vs.back()) >= 0. && ts.size() > 1 &&
          ((up && vs.back() > vs[0]) || (!up && vs.back() < vs[0]))) {
        // Compute the crossing time.
        double tcr = Numerics::Divdif(ts, vs, ts.size(), thr, iOrder);
        m_thresholdCrossings.emplace_back(std::make_pair(tcr, up));
        ts = {tNew};
        vs = {vNew};
      } else {
        // No crossing, simply reset the vector.
        ts = {tNew};
        vs = {vNew};
      }
    }
    // Check the final vector.
    if ((vs[0] - thr) * (thr - vs.back()) >= 0. && ts.size() > 1 &&
        ((up && vs.back() > vs[0]) || (!up && vs.back() < vs[0]))) {
      const double tcr = Numerics::Divdif(ts, vs, ts.size(), thr, iOrder);
      m_thresholdCrossings.emplace_back(std::make_pair(tcr, up));
    }
  }
  n = m_thresholdCrossings.size();

  if (m_debug) {
    std::cout << "  Found " << n << " crossings.\n";
    if (n > 0) std::cout << "      Time  [ns]    Direction\n";
    for (const auto &crossing : m_thresholdCrossings) {
      std::cout << "      " << crossing.first << "      ";
      if (crossing.second) {
        std::cout << "rising\n";
      } else {
        std::cout << "falling\n";
      }
    }
  }
  // Seems to have worked.
  return true;
}

bool Sensor::GetThresholdCrossing(const std::size_t i, double &time,
                                  double &level, bool &rise) const {
  level = m_thresholdLevel;

  if (i >= m_thresholdCrossings.size()) {
    std::cerr << m_className << "::GetThresholdCrossing: Index out of range.\n";
    time = m_tStart + m_nTimeBins * m_tStep;
    return false;
  }

  time = m_thresholdCrossings[i].first;
  rise = m_thresholdCrossings[i].second;
  return true;
}

bool Sensor::GetBoundingBox(double &xmin, double &ymin, double &zmin,
                            double &xmax, double &ymax, double &zmax) {
  // We don't know the range yet
  bool set = false;
  // Loop over the fields
  double x0, y0, z0, x1, y1, z1;
  for (const auto &cmp : m_components) {
    if (!std::get<1>(cmp)) continue;
    if (!std::get<0>(cmp)->GetBoundingBox(x0, y0, z0, x1, y1, z1)) continue;
    if (set) {
      if (x0 < xmin) xmin = x0;
      if (y0 < ymin) ymin = y0;
      if (z0 < zmin) zmin = z0;
      if (x1 > xmax) xmax = x1;
      if (y1 > ymax) ymax = y1;
      if (z1 > zmax) zmax = z1;
    } else {
      xmin = x0;
      ymin = y0;
      zmin = z0;
      xmax = x1;
      ymax = y1;
      zmax = z1;
      set = true;
    }
  }

  // Warn if we still don't know the range
  if (!set) {
    std::cerr << m_className << "::GetBoundingBox:\n"
              << "    Sensor bounding box not known.\n";
    xmin = ymin = zmin = 0.;
    xmax = ymax = zmax = 0.;
    return false;
  }

  if (m_debug) {
    std::cout << m_className << "::GetBoundingBox:\n"
              << "    " << xmin << " < x [cm] < " << xmax << "\n"
              << "    " << ymin << " < y [cm] < " << ymax << "\n"
              << "    " << zmin << " < z [cm] < " << zmax << "\n";
  }
  return true;
}

void Sensor::FFT(std::vector<double> &data, const bool inverse, const int nn) {
  // Replaces data[1..2*nn] by its discrete fourier transform
  // or replaces data[1..2*nn] by nn times its inverse discrete
  // fourier transform.
  // nn MUST be an integer power of 2 (this is not checked for!).

  const int n = 2 * nn;
  // Bit reversal.
  int j = 1;
  for (int i = 1; i < n; i += 2) {
    if (j > i) {
      // Exchange the two complex numbers.
      std::swap(data[j], data[i]);
      std::swap(data[j + 1], data[i + 1]);
    }
    int m = nn;
    while (m >= 2 && j > m) {
      j -= m;
      m >>= 1;
    }
    j += m;
  }

  const int isign = inverse ? -1 : 1;
  int mmax = 2;
  while (n > mmax) {
    const int step = 2 * mmax;
    const double theta = isign * TwoPi / mmax;
    double wtemp = sin(0.5 * theta);
    const double wpr = -2. * wtemp * wtemp;
    const double wpi = sin(theta);
    double wr = 1.;
    double wi = 0.;
    for (int m = 1; m < mmax; m += 2) {
      for (int i = m; i <= n; i += step) {
        j = i + mmax;
        double tr = wr * data[j] - wi * data[j + 1];
        double ti = wr * data[j + 1] + wi * data[j];
        data[j] = data[i] - tr;
        data[j + 1] = data[i + 1] - ti;
        data[i] += tr;
        data[i + 1] += ti;
      }
      wr = (wtemp = wr) * wpr - wi * wpi + wr;
      wi = wi * wpr + wtemp * wpi + wi;
    }
    mmax = step;
  }
}

void Sensor::PlotSignal(const std::string &label, TPad *pad,
                        const std::string optTotal, const std::string optPrompt,
                        const std::string optDelayed) {
  ViewSignal view(this);
  if (pad) view.SetCanvas(pad);
  view.PlotSignal(label, optTotal, optPrompt, optDelayed);
}

void Sensor::ExportSignal(const std::string &label, const std::string &name,
                          const bool chargeCarriers) const {
  const double scale = ElementaryCharge / (m_nEvents * m_tStep);
  for (const auto &electrode : m_electrodes) {
    if (electrode.label != label) continue;

    const std::string quantity = electrode.integrated ? "Charge" : "Signal";
    const std::string unit = electrode.integrated ? " [fC]" : " [fC/ns]";
    std::ofstream myfile;
    std::string filename = name + ".csv";
    myfile.open(filename);
    if (electrode.integrated) {
      myfile << "The cumulative induced charge.\n";
    } else {
      myfile << "The induced signal.\n";
    }
    myfile << "Time [ns]"
           << ",Total Prompt" << unit << ",Total Delayed" << unit << ", Total "
           << quantity << unit;
    if (chargeCarriers) {
      myfile << ",Electron Prompt" << unit << ",Electron Delayed" << unit
             << ",Electron " << quantity << unit << ",Ion Prompt" << unit
             << ",Ion Delayed" << unit << ",Ion " << quantity << unit;
    }
    myfile << "\n";
    myfile << std::setprecision(std::numeric_limits<long double>::digits10 + 1);
    for (std::size_t i = 0; i < m_nTimeBins; i++) {
      myfile << m_tStart + i * m_tStep << ","
             << scale * (electrode.signal[i] - electrode.delayedSignal[i])
             << "," << scale * electrode.delayedSignal[i] << ","
             << scale * electrode.signal[i];
      if (!chargeCarriers) {
        myfile << "\n";
        continue;
      }
      myfile << ","
             << scale * (electrode.electronSignal[i] -
                         electrode.delayedElectronSignal[i])
             << "," << scale * electrode.delayedElectronSignal[i] << ","
             << scale * electrode.electronSignal[i] << ","
             << scale * (electrode.ionSignal[i] - electrode.delayedIonSignal[i])
             << "," << scale * electrode.delayedIonSignal[i] << ","
             << scale * electrode.ionSignal[i] << "\n";
    }
    myfile.close();
    std::cout << m_className << "::ExportSignal: File '" << name
              << ".csv' exported.\n";
  }
}

double Sensor::GetTotalInducedCharge(const std::string &label) {
  for (const auto &electrode : m_electrodes) {
    if (electrode.label != label) continue;
    if (!electrode.integrated || m_nEvents == 0) return 0.;
    return ElementaryCharge * electrode.signal.back() / (m_nEvents * m_tStep);
  }
  return 0.;
}

std::vector<std::string> Sensor::GetElectrodeLabels() const {
  std::vector<std::string> labels;
  for (const auto &electrode : m_electrodes) {
    if (std::find(labels.begin(), labels.end(), electrode.label) ==
        labels.end()) {
      labels.push_back(electrode.label);
    }
  }
  return labels;
}

#ifndef USEGPU
double Sensor::CreateGPUTransferObject(SensorGPU *& /*sensor_gpu*/) {
  return 0;
}
#endif
}  // namespace Garfield
