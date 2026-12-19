#pragma once
#include <cmath>
#include <cstdint>
#include <vector>

#include "Garfield/FundamentalConstants.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/PenningTransfer.hh"
#ifdef __CUDACC__
#define GF_BATCH __host__ __device__
#else
#define GF_BATCH
#endif

namespace Garfield {
class MediumMagboltz;
inline constexpr int TableRadius = 4;
/// Frozen single-gas Magboltz tables. No B field, signals or secondary
/// transport. Time in ns, distances in cm, energy in eV. One independent stream
/// per seed.
class MicroscopicBatch {
 public:
  struct Vec {
    double x, y, z;
    GF_BATCH Vec operator+(Vec b) const { return {x + b.x, y + b.y, z + b.z}; }
    GF_BATCH Vec operator-(Vec b) const { return {x - b.x, y - b.y, z - b.z}; }
    GF_BATCH Vec operator*(double s) const { return {x * s, y * s, z * s}; }
    GF_BATCH double dot(Vec b) const { return x * b.x + y * b.y + z * b.z; }
  };
  struct Electron {
    Vec pos, dir;
    double t, energy, minZ;
    uint64_t rng;
    int element = -1, status = StatusAlive;
    unsigned collisions = 0, penning = 0, ionisations = 0;
    // SplitMix64 with open interval draws. Compaction never changes a stream.
    GF_BATCH double uniform() {
      uint64_t z = (rng += 0x9e3779b97f4a7c15ULL);
      z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
      z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
      return (double((z ^ (z >> 31)) >> 12) + 0.5) * 0x1p-52;
    }
    GF_BATCH Vec isotropic() {
      double phi = TwoPi * uniform(), c = 2. * uniform() - 1.;
      double s = sqrt(1. - c * c);
      return {s * cos(phi), s * sin(phi), c};
    }
  };
  static Electron Seed(Vec pos, double energy, uint64_t stream,
                       double time = 0.) {
    Electron p{pos, {}, time, energy, pos.z, stream};
    p.dir = p.isotropic();
    return p;
  }
  struct Level {
    int type, model;
    double loss, mass, s2, opal, probability, lambda;
  };
  struct Event {
    int level = -1;
    double secondary = 0.;
  };
  struct Table {
    const Level* levels;
    const double *rates, *cdf, *cut, *par;
    int bins, terms;
    double invStep, maximum, limit, threshold;
    GF_BATCH int bin(double e) const {
      return int(e * invStep) < bins ? int(e * invStep) : bins - 1;
    }
    GF_BATCH void collide(Electron& p, int b, Event* event = nullptr) const {
      const int i = b * terms;
      const double u = p.uniform();
      int lo = -1, hi = terms - 1;
      while (hi - lo > 1) {
        int j = (hi + lo) / 2;
        if (u < cdf[i + j])
          hi = j;
        else
          lo = j;
      }
      const Level& a = levels[hi];
      if (event && (a.type == ElectronCollisionTypeIonisation ||
                    a.type == ElectronCollisionTypeExcitation))
        event->level = hi;
      const double e = p.energy;
      double loss = a.loss;
      ++p.collisions;
      if (a.type == ElectronCollisionTypeVirtual) return;
      if (a.type == ElectronCollisionTypeAttachment) {
        p.status = StatusAttached;
        return;
      }
      if (a.type == ElectronCollisionTypeIonisation) {
        ++p.ionisations;
        if (e < loss) loss = e - 0.0001;
        const double es =
            a.opal > 0.
                ? a.opal * tan(p.uniform() * atan(0.5 * (e - loss) / a.opal))
                : p.uniform() * (e - loss);
        loss += fmax(Small, es);
        if (event) event->secondary = fmax(Small, es);
      } else if (a.type == ElectronCollisionTypeExcitation &&
                 a.probability > 0. && loss * a.mass > threshold &&
                 PenningTransfer::Energy(loss * a.mass, threshold,
                                         a.probability, p.uniform()) > 0.) {
        // Count the transfer but never add an electron in drift-only mode.
        ++p.penning;
      }
      if (e < loss) loss = e - 0.0001;
      double c = 1. - 2. * p.uniform();
      if (a.model == 1) {
        c = 1. - p.uniform() * cut[i + hi];
        if (p.uniform() > par[i + hi]) c = -c;
      } else if (a.model == 2)
        c = (c + par[i + hi]) / (1. + c * par[i + hi]);
      double arg = fmax(1. - a.mass * loss / e, Small);
      p.energy = fmax(
          e * (1. - loss / (a.mass * e) - 2. * (1. - c * sqrt(arg)) * a.s2),
          Small);
      double st = fmin(sqrt(e / p.energy * arg) / a.mass, 1.) *
                  sqrt(fmax(0., (1. - c) * (1. + c)));
      double ct = sqrt(fmax(0., (1. - st) * (1. + st)));
      if (c < 0. && c * c > (a.mass - 1.) * (a.mass - 1.) / arg) ct = -ct;
      double phi = TwoPi * p.uniform(), co = cos(phi), si = sin(phi);
      const Vec v = p.dir;
      const double r = sqrt(v.x * v.x + v.y * v.y);
      if (r > 0.)
        p.dir = {v.x * ct - st / r * (v.y * co + v.x * v.z * si),
                 v.y * ct + st / r * (v.x * co - v.y * v.z * si),
                 v.z * ct + r * st * si};
      else
        p.dir = {co * st, si * st, ct};
    }
    // Field(pos, cachedElement, out) returns 1 in gas, 0 outside, -1 on lookup
    // error.
    template <class Field>
    GF_BATCH void advance(Electron& p, Field field, double end, unsigned steps,
                          Event* event = nullptr) const {
      const double c1 = SpeedOfLight * sqrt(2. / ElectronMass),
                   c2 = c1 * c1 * .25;
      Vec E{};
      int ok = field(p.pos, p.element, E);
      if (ok != 1 || !(p.energy > 0.) || !(p.t <= end)) {
        p.status = StatusCalculationAbandoned;
        return;
      }
      for (unsigned n = 0; n < steps && !p.status; ++n) {
        if (p.t > end) {
          p.status = StatusOutsideTimeWindow;
          break;
        }
        Vec v = p.dir * (c1 * sqrt(p.energy));
        const double a1 = -v.dot(E), a2 = c2 * E.dot(E);
        double dt = 0., e = 0.;
        int b = 0;
#ifdef __CUDA_ARCH__
        // The energy is quadratic during a free flight. Over the next h,
        // |delta energy| <= |slope| h + a2 h^2. The majorant covers every
        // reachable bin, including paths that turn around inside the window.
        double until = 0., bound = limit;
        int center = 0;
#endif
        for (int trial = 0;; ++trial) {
          if (trial == 1000000) {
            p.status = StatusCalculationAbandoned;
            return;
          }
#ifdef __CUDA_ARCH__
          if (dt >= until) {
            const double current = fmax(Small, p.energy + (a1 + a2 * dt) * dt);
            if (!(current <= maximum)) { p.status = StatusCalculationAbandoned; return; }
            center = bin(current);
            bound = rates[bins + center];
            const double margin = (TableRadius - 0.01) / invStep;
            const double slope = fabs(a1 + 2. * a2 * dt);
            const double denom = slope + sqrt(slope * slope + 4. * a2 * margin);
            until = denom > 0. ? dt + 2. * margin / denom : INFINITY;
          }
          const double candidate = dt - log(p.uniform()) / bound;
          // No proposal in this window. Restart the exponential clock at
          // the boundary. The flight itself is neither ended nor subdivided.
          if (candidate >= until && (!event || until < end - p.t)) {
            dt = until;
            continue;
          }
          dt = candidate;
#else
          dt -= log(p.uniform()) / limit;
#endif
          if (event && dt >= end - p.t) {
            dt = end - p.t;
            e = fmax(Small, p.energy + (a1 + a2 * dt) * dt);
            break;
          }
          e = fmax(Small, p.energy + (a1 + a2 * dt) * dt);
          if (!(e <= maximum)) {
            p.status = StatusCalculationAbandoned;
            return;
          }
          b = bin(e);
#ifdef __CUDA_ARCH__
          if (abs(b - center) > TableRadius || rates[b] > bound) {
            p.status = StatusCalculationAbandoned;
            return;
          }
          if (p.uniform() * bound <= rates[b]) break;
#else
          if (p.uniform() * limit <= rates[b]) break;
#endif
        }
        const Vec dx = v * dt - E * (c2 * dt * dt);
        const Vec dest = p.pos + dx;
        Vec next{};
        ok = field(dest, p.element, next);
        if (ok < 0) {
          p.status = StatusCalculationAbandoned;
          return;
        }
        if (!ok) {
          double left = 0., right = 1.;
          for (double d = sqrt(dx.dot(dx)); d > BoundaryDistance; d *= .5) {
            double m = (left + right) * .5;
            int inside = field(p.pos + dx * m, p.element, next);
            if (inside < 0) {
              p.status = StatusCalculationAbandoned;
              return;
            }
            if (inside)
              left = m;
            else
              right = m;
          }
          p.pos = p.pos + dx * right;
          p.t += dt * right;
          p.minZ = fmin(p.minZ, p.pos.z);
          p.status = StatusLeftDriftMedium;
          return;
        }
        p.dir = p.dir * sqrt(p.energy / e) - E * (.5 * c1 * dt / sqrt(e));
        p.energy = e;
        p.pos = dest;
        p.minZ = fmin(p.minZ, dest.z);
        p.t += dt;
        E = next;
        if (event && p.t >= end) {
          p.status = StatusOutsideTimeWindow;
          return;
        }
        collide(p, b, event);
        if (event && event->level >= 0) return;
        if (!p.status && p.t > end) p.status = StatusOutsideTimeWindow;
      }
    }
  };
  explicit MicroscopicBatch(MediumMagboltz& gas);
  Table View() const {
    return {levels.data(),
            rates.data(),
            cdf.data(),
            cut.data(),
            par.data(),
            int(rates.size()),
            int(levels.size()),
            invStep,
            maximum,
            limit,
            threshold};
  }
  template <class Field>
  void DriftElectronsBatch(std::vector<Electron>& electrons, Field field,
                           double end) const {
    const auto tab = View();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
    for (size_t i = 0; i < electrons.size(); ++i) {
      auto& p = electrons[i];
      while (!p.status && p.collisions < 100000000u)
        tab.advance(p, field, end, 512);
      if (!p.status) p.status = StatusCalculationAbandoned;
    }
  }

 private:
  friend class MicroscopicCascade;
  MicroscopicBatch(MediumMagboltz&, bool detailed);
  std::vector<Level> levels;
  std::vector<double> rates, cdf, cut, par;
  double invStep, maximum, limit, threshold;
};
}  // namespace Garfield
#undef GF_BATCH
