#pragma once
#include <algorithm>
#include <stdexcept>

#include "Garfield/MicroscopicBatch.hh"
#ifdef __CUDACC__
#define GF_CASCADE __host__ __device__
#else
#define GF_CASCADE
#endif
namespace Garfield {
struct CascadeOptions {
  double end = 10000.;  // absolute time, ns
  unsigned capacity = 262144, steps = 512, maxTransitions = 100000;
  bool trapping = true;
};
/// Frozen Magboltz gas. Field must also implement distance(pos,dir) in cm
/// to the first opaque surface. No ion drift or field back-reaction.
class MicroscopicCascade {
 public:
  using B = MicroscopicBatch;
  using Vec = B::Vec;
  using Electron = B::Electron;
  /// Uniform field in an infinite parallel-plate gap, dimensions in cm.
  struct Gap {
    double zMin = 0., zMax = 1., ez = 141.;
    GF_CASCADE int operator()(Vec p, int&, Vec& e) const {
      e = {0., 0., ez};
      return p.z > zMin && p.z < zMax;
    }
    GF_CASCADE double distance(Vec p, Vec dir) const {
      return dir.z == 0. ? INFINITY
                         : ((dir.z > 0. ? zMax : zMin) - p.z) / dir.z;
    }
  };
  enum Origin {
    Primary,
    Impact,
    Auger,
    Fluorescence,
    Penning,
    Associative,
    Radiative,
    Photoelectric
  };
  enum Absorption { None, Line, Continuum, Photoionisation };
  struct Track {
    Electron p;
    Vec start;
    double time, energy;
    int parent = -1;
    Origin origin = Primary;
    bool photon = false;
    Absorption absorption = None;
    unsigned transitions = 0, quenched = 0, pending = 0;
    int absorbedLevel = -1;
    static Track Seed(Vec pos, double energy, uint64_t stream,
                      bool photon = false, double time = 0.) {
      Track t{B::Seed(pos, energy, stream, time), pos, time, energy};
      t.photon = photon;
      return t;
    }
  };
  using Tracks = std::vector<Track>;
  struct Channel {
    double cdf;
    int target, type;
  };
  struct State {
    double energy, rate, sigma, gamma, window, scale, cap;
    int begin, count, profile;
  };
  struct Shell {
    int state;
    double yield;
    unsigned n[3];
    double energy[3];
  };
  struct Counts {
    unsigned total, next, error;
  };
  struct Queue {
    Track* tracks;
    unsigned* next;
    Counts* count;
    CascadeOptions opt;
    GF_CASCADE static unsigned add(unsigned* a) {
#ifdef __CUDA_ARCH__
      return atomicAdd(a, 1u);
#else
      return __atomic_fetch_add(a, 1u, __ATOMIC_RELAXED);
#endif
    }
    GF_CASCADE void fail(unsigned code) const {
#ifdef __CUDA_ARCH__
      atomicCAS(&count->error, 0u, code);
#else
      unsigned zero = 0;
      __atomic_compare_exchange_n(&count->error, &zero, code, false,
                                  __ATOMIC_RELAXED, __ATOMIC_RELAXED);
#endif
    }
    GF_CASCADE void enqueue(unsigned id) const { next[add(&count->next)] = id; }
    GF_CASCADE void emit(int parent, Electron& source, double time,
                         double energy, Origin origin) const {
      unsigned id = add(&count->total);
      if (id >= opt.capacity) {
        fail(1);
        return;
      }
      Electron p{};
      p.t = time;
      p.pos = source.pos;
      p.minZ = p.pos.z;
      p.energy = fmax(Small, energy);
      // Hash a new stream, independent of queue allocation order.
      p.rng = uint64_t(source.uniform() * 0x1p52) * 0xd6e8feb86659fd93ULL;
      p.dir = p.isotropic();
      tracks[id] = {
          p, p.pos, time, p.energy, parent, origin, origin == Radiative};
      enqueue(id);
    }
  };
  static constexpr int intervals = 8192;
  struct Table {
    B::Table electrons;
    const Shell* shells;
    const State* states;
    const Channel* channels;
    const double *profiles, *cdf, *ion;
    int nStates, terms, linear, bins;
    double step, split, logStep, maximum;
    GF_CASCADE int bin(double e) const {
      if (e < split || maximum <= split) {
        int b = int(e / step);
        return b < linear ? b : linear - 1;
      }
      int b = linear + int(log(e / split) / logStep);
      return b < bins ? b : bins - 1;
    }
    GF_CASCADE double line(const State& s, double e, double previous) const {
      double d = fabs(e - s.energy);
      if (!profiles || s.profile < 0 || d > s.window) return 0.;
      double x = log1p(d / s.scale) * intervals / log1p(s.window / s.scale);
      int i = int(x);
      if (i >= intervals) i = intervals - 1;
      const double* a = profiles + s.profile + i;
      return fmin(a[0] + (a[1] - a[0]) * (x - i), fmax(0., s.cap - previous));
    }
    GF_CASCADE double rate(double e) const {
      double r = cdf[(bin(e) + 1) * terms - 1];
      for (int i = 0; i < nStates; ++i) r += line(states[i], e, r);
      return r;
    }
    GF_CASCADE void decay(int id, Track& track, int i, Queue q) const {
      auto& p = track.p;
      double t = p.t;
      while (i >= 0) {
        const State& s = states[i];
        if (s.rate <= 0 || !s.count) {
          ++track.quenched;
          return;
        }
        t -= log(p.uniform()) / s.rate;
        if (t > q.opt.end) {
          ++track.pending;
          return;
        }
        if (++track.transitions > q.opt.maxTransitions) {
          q.fail(2);
          return;
        }
        double u = p.uniform();
        Channel c{1., -1, 0};
        for (int k = 0; k < s.count; ++k)
          if (u <= channels[s.begin + k].cdf) {
            c = channels[s.begin + k];
            break;
          }
        i = c.target;
        double e = s.energy - (i >= 0 ? states[i].energy : 0.);
        if (c.type == 0) {
          if (i < 0 && s.window > 0.)
            for (int k = 0; k < 100; ++k) {
              double delta = s.gamma * tan(Pi * (p.uniform() - .5)) +
                             s.sigma * sqrt(-2. * log(p.uniform())) *
                                 cos(TwoPi * p.uniform());
              if (fabs(delta) < s.window && e + delta > Small) {
                e += delta;
                break;
              }
            }
          q.emit(id, p, t, e, Radiative);
        } else if (c.type == 1) {
          ++p.penning;
          q.emit(id, p, t, i < 0 ? e - electrons.threshold : e,
                 i < 0 ? Penning : Associative);
        } else if (i < 0)
          ++track.quenched;
      }
    }
    template <class Field>
    GF_CASCADE void photon(int id, Track& tr, Field field, Queue q) const {
      auto& p = tr.p;
      Vec tmp{};
      if (!(p.energy > 0. && p.energy <= maximum) ||
          field(p.pos, p.element, tmp) != 1) {
        q.fail(3);
        return;
      }
      double wall = field.distance(p.pos, p.dir);
      if (!(wall >= 0.)) {
        q.fail(3);
        return;
      }
      double r = rate(p.energy);
      double path = r > 0. ? -SpeedOfLight * log(p.uniform()) / r : INFINITY;
      double limit = (q.opt.end - p.t) * SpeedOfLight;
      double d = fmin(limit, fmin(path, wall));
      p.pos = p.pos + p.dir * d;
      p.minZ = fmin(p.minZ, p.pos.z);
      p.t += d / SpeedOfLight;
      if (limit <= wall && limit <= path) {
        p.status = StatusOutsideTimeWindow;
        return;
      }
      if (wall <= path) {
        p.status = StatusLeftDriftMedium;
        return;
      }
      p.status = StatusPhotonAbsorbed;
      ++p.collisions;
      double u = p.uniform() * r;
      const double* row = cdf + bin(p.energy) * terms;
      for (int j = 0; j < terms; ++j)
        if (u < row[j]) {
          tr.absorbedLevel = j;
          tr.absorption = Continuum;
          if (ion[j] >= 0.) {
            tr.absorption = Photoionisation;
            ++p.ionisations;
            q.emit(id, p, p.t, p.energy - ion[j], Photoelectric);
          }
          return;
        }
      double sum = row[terms - 1];
      for (int j = 0; j < nStates; ++j) {
        sum += line(states[j], p.energy, sum);
        if (u <= sum) {
          tr.absorption = Line;
          tr.absorbedLevel = j;
          decay(id, tr, j, q);
          return;
        }
      }
      q.fail(3);
    }
    template <class Field>
    GF_CASCADE void process(unsigned id, Field field, Queue q) const {
      Track tr = q.tracks[id];
      auto& p = tr.p;
      if (tr.photon)
        photon(id, tr, field, q);
      else {
        B::Event ev;
        if (!(p.energy > 0. && p.energy <= electrons.maximum)) {
          q.fail(4);
          return;
        }
        electrons.advance(p, field, q.opt.end, q.opt.steps, &ev);
        if (ev.level >= 0) {
          const Shell& s = shells[ev.level];
          if (ev.secondary > 0.) {
            q.emit(id, p, p.t, ev.secondary, Impact);
            bool fl = s.yield > Small && p.uniform() < s.yield;
            for (int k = fl ? 1 : 0; k < (fl ? 3 : 1); ++k)
              for (unsigned j = 0; j < s.n[k]; ++j)
                q.emit(id, p, p.t, s.energy[k] / s.n[k],
                       k == 2 ? Fluorescence : Auger);
          } else
            decay(id, tr, s.state, q);
        }
        if (p.status == StatusCalculationAbandoned ||
            p.collisions >= 100000000u)
          q.fail(4);
        else if (!p.status)
          q.enqueue(id);
      }
      q.tracks[id] = tr;
    }
  };
  explicit MicroscopicCascade(MediumMagboltz&, bool trapping = true);
  Table View() const;
  const B& GasTable() const { return gas; }
  static void Check(const Tracks&, CascadeOptions);
  static void CheckError(unsigned);
  template <class Field>
  Tracks Transport(const Tracks& seeds, Field field,
                   CascadeOptions opt = {}) const {
    Check(seeds, opt);
    auto t = View();
    if (!opt.trapping) t.profiles = nullptr;
    Tracks result(opt.capacity);
    std::copy(seeds.begin(), seeds.end(), result.begin());
    std::vector<unsigned> a(opt.capacity), b(opt.capacity);
    unsigned n = seeds.size();
    for (unsigned i = 0; i < n; ++i) a[i] = i;
    Counts count{n, 0, 0};
    while (n) {
      count.next = 0;
      Queue q{result.data(), b.data(), &count, opt};
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 8) if (n > 64)
#endif
      for (unsigned i = 0; i < n; ++i) t.process(a[i], field, q);
      CheckError(count.error);
      n = count.next;
      a.swap(b);
    }
    result.resize(count.total);
    return result;
  }
  template <class Field = Gap>
  static Tracks Run(MediumMagboltz& medium, const Tracks& seeds,
                    Field field = {}, CascadeOptions opt = {}) {
    return MicroscopicCascade(medium, opt.trapping)
        .Transport(seeds, field, opt);
  }

 private:
  friend class CudaMicroscopicCascade;
  B gas;
  Table table{};
  std::vector<State> states;
  std::vector<Shell> shells;
  std::vector<Channel> channels;
  std::vector<double> profiles, cdf, ion;
};
}  // namespace Garfield
#undef GF_CASCADE
