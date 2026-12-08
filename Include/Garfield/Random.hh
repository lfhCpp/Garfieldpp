#ifndef G_RANDOM_H
#define G_RANDOM_H

#include <cmath>
#include <cstdint>
#include <functional>
#include <type_traits>
#include <utility>

#include "Garfield/FundamentalConstants.hh"

// Access TLS at a fixed offset from the thread pointer
#if defined(__GNUC__) && defined(__ELF__)
#define GARFIELD_TLS_INITIAL_EXEC __attribute__((tls_model("initial-exec")))
#else
#define GARFIELD_TLS_INITIAL_EXEC
#endif

namespace Garfield {

/** Global random number generator.
  *
  * Each thread draws from a generator of its own. The generator of a thread
  * that was not given a stream (see UseStream) is seeded from the operating
  * system, i. e. its sequence is not reproducible.
  *
  * Setting the engine (or the seed) also records a master seed, from which
  * the seeds of the individual streams are derived. The transport classes
  * reserve a stream for each of their worker threads, so that a multithreaded
  * run started from a given seed is reproducible.
  */
class Random {
 public:
  Random() = default;
  /** Set the random number engine.
    *
    * The engine of the calling thread is replaced by a copy of the one passed
    * (subsequent changes to the caller's object have no effect). The engine
    * type is also recorded, and used for the generators of other streams;
    * if the engine carries a non-zero seed, that seed becomes the master seed.
    */
  template <typename T>
  static inline void SetEngine(T engine) {
    using seed_t = std::decay_t<decltype(std::declval<T&>().GetSeed())>;
    const std::uint64_t seed = static_cast<std::uint64_t>(engine.GetSeed());
    // Recipe for making an engine of the same type for another stream.
    SetFactory(
        [engine](const std::uint64_t s) -> Generator {
          T copy = engine;
          copy.SetSeed(static_cast<seed_t>(s));
          return [copy]() mutable { return copy.Draw(); };
        },
        seed);
    SetGenerator([engine]() mutable { return engine.Draw(); });
  }
  /** Set the master seed and (re-)seed the generator of the calling thread.
    * A seed of zero means that the seed is taken from the operating system.
    */
  static void SetSeed(const std::uint64_t seed);
  /** Return the master seed. If no seed was set, one is taken from the
    * operating system at this point (and kept), so that the run can be
    * repeated by passing the value returned here to SetSeed.
    */
  static std::uint64_t GetSeed();
  /** Reserve a random number stream.
    *
    * To be called from the thread that hands out the work (such that the
    * stream numbers are assigned in a reproducible order), and passed to
    * UseStream by the thread doing the work.
    */
  static std::uint64_t NewStream();
  /// Have the calling thread draw from the given stream.
  static void UseStream(const std::uint64_t stream);
  /// Draw a random number.
  inline double static Draw() noexcept {
#ifdef __CLING__
    return DrawOutOfLine();
#else
    Generator* g = current;
    return g ? (*g)() : DrawDefault();
#endif
  };

 private:
  using Generator = std::function<double(void)>;
  using Factory = std::function<Generator(std::uint64_t)>;
  /// Record how to make an engine for a stream, and the master seed.
  static void SetFactory(Factory factory, const std::uint64_t seed);
  /// Make the given generator the one of the calling thread.
  static void SetGenerator(Generator g);
  /// Give the calling thread a generator of the default engine, seeded
  /// from the OS, and draw from it.
  static double DrawDefault();
  /// Draw a random number (not inlined; used from interpreted code).
  static double DrawOutOfLine() noexcept;

  // Pointer to the current RNG; constant initialised in header
  // to eliminate TLS init overhead in every translation unit
  static inline thread_local Generator* current GARFIELD_TLS_INITIAL_EXEC =
      nullptr;
};

/// Draw a random number uniformly distributed in the range [0, 1).
inline double RndmUniform() { return Random::Draw(); }

/// Draw a random number uniformly distributed in the range (0, 1).
inline double RndmUniformPos() {
  double r = RndmUniform();
  while (r <= 0.) r = RndmUniform();
  return r;
}

/// Draw two Gaussian random variates with mean zero and standard deviation one.
inline std::pair<double, double> RndmGaussians() {
  // Box-Muller algorithm
  double u = 2. * RndmUniform() - 1.;
  double v = 2. * RndmUniform() - 1.;
  double r2 = u * u + v * v;
  while (r2 > 1.) {
    u = 2. * RndmUniform() - 1.;
    v = 2. * RndmUniform() - 1.;
    r2 = u * u + v * v;
  }
  const double p = sqrt(-2. * log(r2) / r2);
  return std::make_pair(u * p, v * p);
}

/// Draw a Gaussian random variate with mean zero and standard deviation one.
inline double RndmGaussian() {
  const auto r = RndmGaussians();
  return r.first;
}

/// Draw two Gaussian random variates with mean mu and standard deviation sigma.
inline std::pair<double, double> RndmGaussians(const double mu,
                                               const double sigma) {
  auto r = RndmGaussians();
  r.first = mu + sigma * r.first;
  r.second = mu + sigma * r.second;
  return r;
}

/// Draw a Gaussian random variate with mean mu and standard deviation sigma.
inline double RndmGaussian(const double mu, const double sigma) {
  return mu + sigma * RndmGaussian();
}

/// Draw a Lorentzian random variate with mean mu
/// and half-width at half maximum gamma.
inline double RndmLorentzian(const double mu, const double gamma) {
  return mu + gamma * tan(Pi * (RndmUniform() - 0.5));
}

/// Draw a random number according to a Voigt function with mean mu.
/// The Voigt function is a convolution of a
/// Gaussian (standard deviation sigma) and
/// a Lorentzian (half width gamma).
inline double RndmVoigt(const double mu, const double sigma,
                        const double gamma) {
  if (sigma <= 0.) return RndmLorentzian(mu, gamma);
  const double a = gamma / (Sqrt2 * sigma);
  const double x = RndmLorentzian(0., a) + RndmGaussian(0., 1. / Sqrt2);
  return mu + x * Sqrt2 * sigma;
}

/// Draw a random number from a geometric distribution.
inline std::size_t RndmYuleFurry(const double mean) {
  if (mean <= 0.) return 0;
  return 1 + static_cast<std::size_t>(std::log(RndmUniformPos()) /
                                      std::log1p(-1. / mean));
  /*
  const double u = RndmUniform();
  double p = 1. / mean;
  const double q = 1. - p;
  double sum = p;
  std::size_t k = 1;
  while (sum < u) {
    ++k;
    p *= q;
    sum += p;
  }
  return k;
  */
}

/// Draw a Polya distributed random number.
inline double RndmPolya(const double theta) {
  // Algorithm from Review of Particle Physics
  // C. Amsler et al, Phys. Lett. B 667 (2008)
  if (theta <= 0.) return -log(RndmUniformPos());
  const double c = 3 * (theta + 1.) - 0.75;
  double u1, u2, v1, v2, v3;
  double x;
  while (1) {
    u1 = RndmUniformPos();
    v1 = u1 * (1. - u1);
    if (v1 == 0.) continue;
    v2 = (u1 - 0.5) * sqrt(c / v1);
    x = theta + v2;
    if (x <= 0.) continue;
    u2 = RndmUniformPos();
    v3 = 64 * u2 * u2 * pow(v1, 3);
    if (v3 <= 1. - 2 * v2 * v2 / x ||
        log(v3) <= 2 * (theta * log(x / theta) - v2)) {
      return x / (theta + 1.);
    }
  }
}

/// Draw a random number from a Landau distribution.
double RndmLandau();
/// Draw a random number from a Vavilov distribution.
double RndmVavilov(const double rkappa, const double beta2);

/// Draw a random number from a Poisson distribution.
int RndmPoisson(const double mean);

/** Draw the number of electrons after an avalanche started by a single
  * electron over a distance dx, following Legler's model.
  *
  * \param dx distance travelled [cm]. A non-positive value returns one.
  * \param alpha Townsend coefficient [1/cm].
  * \param eta attachment coefficient [1/cm].
  *
  * The mean of the distribution is exp((alpha - eta) * dx).
  * A return value of zero means that the electron was attached.
  * Without attachment, the distribution is the geometric one sampled by
  * RndmYuleFurry(exp(alpha * dx)).
  */
std::size_t RndmLegler(const double dx, const double alpha, const double eta);

/** Sample the fraction of a step at which a Brownian bridge first touches
  * an absorbing face, given that it did touch it.
  * \param d0 distance of the starting point from the face (> 0)
  * \param d1 distance of the end point from the face (> 0)
  * \param sig2 variance of the bridge along the face normal over the step
  *
  * By the reflection principle the touching bridges correspond one-to-one
  * to the bridges from d0 to -d1, which cross the face with certainty; the
  * crossing time of those is sampled by bisection (six levels, i. e. to
  * 1/64 of the step). */
double RndmBridgeHittingFraction(const double d0, const double d1,
                                 const double sig2);

/// Draw a random energy needed to create a single electron in
/// a material asymptotic work function W and Fano factor F,
/// according to Igor Smirnov's phenomenological model.
double RndmHeedWF(const double w, const double f);

/// Draw a random (isotropic) direction vector.
inline void RndmDirection(double& dx, double& dy, double& dz,
                          const double length = 1.) {
  const double phi = TwoPi * RndmUniform();
  const double ctheta = 2 * RndmUniform() - 1.;
  const double stheta = sqrt(1. - ctheta * ctheta);
  dx = length * cos(phi) * stheta;
  dy = length * sin(phi) * stheta;
  dz = length * ctheta;
}
}  // namespace Garfield

#endif
