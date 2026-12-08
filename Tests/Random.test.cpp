// Tests of the random-number engines and of the distributions in Random.hh.
//
// The statistical checks compare the sample mean to the expected value with
// a tolerance of five times the standard error of the mean, estimated from
// the sample itself. They are therefore independent of the engine (and of
// the platform), at the price of not being sensitive to small biases.
// The distributions are sampled using the default engine (ROOT).

#include <TMath.h>

#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <future>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/RandomEngineSTL.hh"

using namespace Garfield;

namespace {

constexpr unsigned int nSamples = 200000;

struct Stats {
  double mean = 0.;
  double var = 0.;
  unsigned int n = 0;
  /// Standard error of the mean.
  double Error() const { return n > 0 ? sqrt(var / n) : 0.; }
};

/// Sample a function n times and return the mean and variance.
template <typename F>
Stats Accumulate(const unsigned int n, F draw) {
  double sum = 0.;
  double sum2 = 0.;
  for (unsigned int i = 0; i < n; ++i) {
    const double x = draw();
    sum += x;
    sum2 += x * x;
  }
  Stats stats;
  stats.n = n;
  stats.mean = sum / n;
  stats.var = sum2 / n - stats.mean * stats.mean;
  return stats;
}

/// Check the mean of a sample against the expected value (5 sigma) and its
/// variance against the expected one (with a relative tolerance).
void CheckMoments(const std::string& what, const Stats& stats,
                  const double mean, const double var, const double eps) {
  std::cout << "  " << what << ": mean = " << stats.mean << " +/- "
            << stats.Error() << " (expected " << mean
            << "), variance = " << stats.var << " (expected " << var << ").\n";
  EXPECT_NEAR(stats.mean, mean, 5 * stats.Error());
  EXPECT_CLOSE(stats.var, var, eps);
}

/// Draw a fixed number of values from the global generator.
std::vector<double> Sequence(const unsigned int n = 20) {
  std::vector<double> values;
  values.reserve(n);
  for (unsigned int i = 0; i < n; ++i) values.push_back(RndmUniform());
  return values;
}

/// Two engines initialised with the same seed must produce the same
/// sequence, and the seed must be reported back correctly.
template <typename Engine, typename Seed>
void TestSeeding(const std::string& name, const Seed seed1, const Seed seed2) {
  std::cout << name << ":\n";
  // Seed passed to the constructor.
  Engine engine1(seed1);
  Engine engine2(seed1);
  EXPECT_EQUAL(engine1.GetSeed(), seed1);
  bool identical = true;
  for (unsigned int i = 0; i < 100; ++i) {
    if (engine1.Draw() != engine2.Draw()) identical = false;
  }
  EXPECT_TRUE(identical);

  // Setting the seed after construction must give the same sequence.
  Engine engine3;
  engine3.SetSeed(seed1);
  EXPECT_EQUAL(engine3.GetSeed(), seed1);
  Engine engine4(seed1);
  identical = true;
  for (unsigned int i = 0; i < 100; ++i) {
    if (engine3.Draw() != engine4.Draw()) identical = false;
  }
  EXPECT_TRUE(identical);

  // A different seed must give a different sequence.
  Engine engine5(seed2);
  Engine engine6(seed1);
  bool different = false;
  for (unsigned int i = 0; i < 100; ++i) {
    if (engine5.Draw() != engine6.Draw()) different = true;
  }
  EXPECT_TRUE(different);

  // Draws must be in the range [0, 1).
  Engine engine(seed1);
  bool inRange = true;
  for (unsigned int i = 0; i < 10000; ++i) {
    const double r = engine.Draw();
    if (r < 0. || r >= 1.) inRange = false;
  }
  EXPECT_TRUE(inRange);
}

/// Setting the global engine must make the global stream reproducible.
void TestGlobalEngine() {
  std::cout << "Global engine:\n";
  RandomEngineRoot engine1(4242);
  Random::SetEngine(engine1);
  const auto seq1 = Sequence();
  RandomEngineRoot engine2(4242);
  Random::SetEngine(engine2);
  EXPECT_TRUE(seq1 == Sequence());

  RandomEngineSTL engine3(4242);
  Random::SetEngine(engine3);
  const auto seq3 = Sequence();
  RandomEngineSTL engine4(4242);
  Random::SetEngine(engine4);
  EXPECT_TRUE(seq3 == Sequence());
  // Different engines are not expected to give the same numbers.
  EXPECT_FALSE(seq1 == seq3);
}

/// Reserve a stream for each of nThreads workers and have each of them draw
/// a sequence, as the transport classes do.
std::vector<std::vector<double>> ParallelSequences(const unsigned int nThreads) {
  std::vector<std::uint64_t> streams(nThreads);
  for (auto& stream : streams) stream = Random::NewStream();
  std::vector<std::vector<double>> sequences(nThreads);
  std::vector<std::future<void>> futures;
  for (unsigned int i = 0; i < nThreads; ++i) {
    futures.push_back(std::async(std::launch::async, [i, &streams,
                                                      &sequences]() {
      Random::UseStream(streams[i]);
      sequences[i] = Sequence();
    }));
  }
  for (auto& future : futures) future.get();
  return sequences;
}

/// Worker threads must draw from streams that are reproducible (given the
/// master seed) and different from each other.
void TestStreams() {
  std::cout << "Streams:\n";
  constexpr unsigned int nThreads = 4;
  RandomEngineRoot engine(4711);
  Random::SetEngine(engine);
  EXPECT_EQUAL(Random::GetSeed(), std::uint64_t(4711));
  const auto seq1 = Sequence();
  const auto par1 = ParallelSequences(nThreads);

  // Setting the same seed again must reproduce both.
  Random::SetSeed(4711);
  EXPECT_TRUE(seq1 == Sequence());
  EXPECT_TRUE(par1 == ParallelSequences(nThreads));

  // The streams must not overlap with each other or with the main thread.
  for (unsigned int i = 0; i < nThreads; ++i) {
    EXPECT_FALSE(par1[i] == seq1);
    for (unsigned int j = i + 1; j < nThreads; ++j) {
      EXPECT_FALSE(par1[i] == par1[j]);
    }
  }

  // A different seed must give different streams.
  Random::SetSeed(4712);
  EXPECT_FALSE(par1 == ParallelSequences(nThreads));

  // The streams must use the engine set by the user.
  RandomEngineSTL engineSTL(4711);
  Random::SetEngine(engineSTL);
  const auto par2 = ParallelSequences(nThreads);
  Random::SetEngine(engineSTL);
  EXPECT_TRUE(par2 == ParallelSequences(nThreads));
  EXPECT_FALSE(par2 == par1);

  // A seed of zero means that the seed is taken from the operating system.
  // Reading it back must be enough to repeat the run.
  Random::SetSeed(0);
  const std::uint64_t seed = Random::GetSeed();
  EXPECT_FALSE(seed == 0);
  const auto par3 = ParallelSequences(nThreads);
  Random::SetSeed(seed);
  EXPECT_TRUE(par3 == ParallelSequences(nThreads));
}

void TestUniform() {
  std::cout << "Uniform:\n";
  CheckMoments("RndmUniform", Accumulate(nSamples, RndmUniform), 0.5, 1. / 12.,
               0.02);
  bool inRange = true;
  bool positive = true;
  for (unsigned int i = 0; i < nSamples; ++i) {
    const double r = RndmUniform();
    if (r < 0. || r >= 1.) inRange = false;
    if (RndmUniformPos() <= 0.) positive = false;
  }
  EXPECT_TRUE(inRange);
  EXPECT_TRUE(positive);
}

void TestGaussian() {
  std::cout << "Gaussian:\n";
  CheckMoments("RndmGaussian", Accumulate(nSamples, []() {
                 return RndmGaussian();
               }), 0., 1., 0.02);
  constexpr double mu = 2.;
  constexpr double sigma = 3.;
  CheckMoments("RndmGaussian(2, 3)", Accumulate(nSamples, []() {
                 return RndmGaussian(mu, sigma);
               }), mu, sigma * sigma, 0.02);
  // The two numbers returned by RndmGaussians are uncorrelated, so the
  // variance of their average is sigma^2 / 2.
  const auto stats = Accumulate(nSamples, []() {
    const auto pair = RndmGaussians(mu, sigma);
    return 0.5 * (pair.first + pair.second);
  });
  CheckMoments("RndmGaussians(2, 3)", stats, mu, 0.5 * sigma * sigma, 0.02);
}

void TestPoisson() {
  std::cout << "Poisson:\n";
  for (const double mean : {0.5, 4.5, 40.}) {
    bool nonNegative = true;
    const auto stats = Accumulate(nSamples, [&]() {
      const int k = RndmPoisson(mean);
      if (k < 0) nonNegative = false;
      return double(k);
    });
    // For a Poisson distribution the variance equals the mean.
    CheckMoments("RndmPoisson(" + std::to_string(mean) + ")", stats, mean, mean,
                 0.05);
    EXPECT_TRUE(nonNegative);
  }
}

void TestYuleFurry() {
  std::cout << "Yule-Furry:\n";
  // Geometric distribution on 1, 2, ... with p = 1 / mean; the variance is
  // mean * (mean - 1).
  constexpr double mean = 5.;
  bool positive = true;
  const auto stats = Accumulate(nSamples, [&]() {
    const std::size_t k = RndmYuleFurry(mean);
    if (k < 1) positive = false;
    return double(k);
  });
  CheckMoments("RndmYuleFurry(5)", stats, mean, mean * (mean - 1.), 0.1);
  EXPECT_TRUE(positive);
}

void TestLegler() {
  std::cout << "Legler:\n";
  // Mean and variance of Legler's distribution:
  //   <n>     = m = exp((alpha - eta) dx),
  //   Var(n)  = (1 + k) m (m - 1) / (1 - k) with k = eta / alpha,
  // and Var(n) = 2 alpha dx in the critical case alpha == eta.
  // The first case (eta = 0) is the Yule-Furry distribution with mean m.
  constexpr double dx = 0.01;
  constexpr std::array<double, 4> alpha = {100., 100., 20., 100.};
  constexpr std::array<double, 4> eta = {0., 20., 100., 100.};
  for (size_t i = 0; i < alpha.size(); ++i) {
    const double k = eta[i] / alpha[i];
    const double m = exp((alpha[i] - eta[i]) * dx);
    const double var = std::abs(k - 1.) < 1.e-8
                           ? 2. * alpha[i] * dx
                           : (1. + k) * m * (m - 1.) / (1. - k);
    const auto stats = Accumulate(nSamples, [&]() {
      return double(RndmLegler(dx, alpha[i], eta[i]));
    });
    CheckMoments("RndmLegler(alpha = " + std::to_string(int(alpha[i])) +
                     ", eta = " + std::to_string(int(eta[i])) + ")",
                 stats, m, var, 0.1);
  }

  // Attachment only: the electron survives with probability exp(-eta dx).
  bool binary = true;
  const auto stats = Accumulate(nSamples, [&]() {
    const std::size_t n = RndmLegler(dx, 0., 100.);
    if (n > 1) binary = false;
    return double(n);
  });
  const double m = exp(-100. * dx);
  CheckMoments("RndmLegler(alpha = 0, eta = 100)", stats, m,
               m * (1. - m), 0.05);
  EXPECT_TRUE(binary);

  // Neither multiplication nor attachment, or a vanishing distance:
  // nothing happens.
  bool unchanged = true;
  for (unsigned int i = 0; i < 1000; ++i) {
    if (RndmLegler(dx, 0., 0.) != 1) unchanged = false;
    if (RndmLegler(0., 100., 20.) != 1) unchanged = false;
    if (RndmLegler(-dx, 100., 20.) != 1) unchanged = false;
  }
  EXPECT_TRUE(unchanged);
}

void TestPolya() {
  std::cout << "Polya:\n";
  // The Polya distribution is normalised to a mean of one; its variance is
  // 1 / (theta + 1).
  for (const double theta : {0., 0.5, 2.}) {
    const auto stats = Accumulate(nSamples, [&]() { return RndmPolya(theta); });
    CheckMoments("RndmPolya(" + std::to_string(theta) + ")", stats, 1.,
                 1. / (theta + 1.), 0.05);
  }
}

void TestLorentzian() {
  std::cout << "Lorentzian:\n";
  // The moments of a Lorentzian are not defined; check the quartiles
  // instead (half of the sample is within gamma of the centre).
  constexpr double mu = 1.;
  constexpr double gamma = 2.;
  unsigned int nInside = 0;
  for (unsigned int i = 0; i < nSamples; ++i) {
    if (std::abs(RndmLorentzian(mu, gamma) - mu) < gamma) ++nInside;
  }
  const double f = double(nInside) / nSamples;
  const double err = sqrt(0.25 / nSamples);
  std::cout << "  fraction within gamma: " << f << " +/- " << err << ".\n";
  EXPECT_NEAR(f, 0.5, 5 * err);
}

void TestDirection() {
  std::cout << "Direction:\n";
  bool normalised = true;
  double sx = 0., sy = 0., sz = 0.;
  for (unsigned int i = 0; i < nSamples; ++i) {
    double dx = 0., dy = 0., dz = 0.;
    RndmDirection(dx, dy, dz);
    if (std::abs(dx * dx + dy * dy + dz * dz - 1.) > 1.e-9) normalised = false;
    sx += dx;
    sy += dy;
    sz += dz;
  }
  EXPECT_TRUE(normalised);
  // The distribution is isotropic, so the mean vector must vanish.
  // Each component has a variance of 1/3.
  const double err = sqrt(1. / (3. * nSamples));
  EXPECT_NEAR(sx / nSamples, 0., 5 * err);
  EXPECT_NEAR(sy / nSamples, 0., 5 * err);
  EXPECT_NEAR(sz / nSamples, 0., 5 * err);
  // Scaling.
  double dx = 0., dy = 0., dz = 0.;
  RndmDirection(dx, dy, dz, 3.);
  EXPECT_NEAR(sqrt(dx * dx + dy * dy + dz * dz), 3., 1.e-9);
}

void TestLandau() {
  std::cout << "Landau:\n";
  // The moments of a Landau distribution are not defined. Compare the
  // sampled cumulative distribution to the one calculated by ROOT.
  constexpr std::array<double, 5> x = {-1., 0., 1., 5., 20.};
  std::array<unsigned int, 5> nBelow = {0, 0, 0, 0, 0};
  bool finite = true;
  for (unsigned int i = 0; i < nSamples; ++i) {
    const double r = RndmLandau();
    if (!std::isfinite(r)) finite = false;
    for (size_t j = 0; j < x.size(); ++j) {
      if (r < x[j]) ++nBelow[j];
    }
  }
  EXPECT_TRUE(finite);
  for (size_t j = 0; j < x.size(); ++j) {
    const double f = double(nBelow[j]) / nSamples;
    const double expected = TMath::LandauI(x[j]);
    const double err = sqrt(expected * (1. - expected) / nSamples);
    std::cout << "  F(" << x[j] << ") = " << f << " +/- " << err
              << " (expected " << expected << ").\n";
    EXPECT_NEAR(f, expected, 5 * err);
  }
}

/// Report the time per draw (not a pass/fail criterion).
template <typename Engine, typename Seed>
void Benchmark(const std::string& name, const Seed seed) {
  constexpr unsigned int n = 1000000;
  Engine engine(seed);
  double sum = 0.;
  const auto t1 = std::chrono::high_resolution_clock::now();
  for (unsigned int i = 0; i < n; ++i) sum += engine.Draw();
  const auto t2 = std::chrono::high_resolution_clock::now();
  const auto dt =
      std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count();
  std::cout << "  " << name << ": " << double(dt) / n << " ns per draw"
            << " (sum = " << sum << ").\n";
}

}  // namespace

int main() {
  TestSeeding<RandomEngineRoot, UInt_t>("RandomEngineRoot", 156, 157);
  TestSeeding<RandomEngineSTL, std::mt19937::result_type>("RandomEngineSTL", 42,
                                                          43);
  TestGlobalEngine();
  TestStreams();

  // Sample the distributions using the default engine, with a fixed seed.
  RandomEngineRoot engine(1234567);
  Random::SetEngine(engine);
  TestUniform();
  TestGaussian();
  TestPoisson();
  TestYuleFurry();
  TestLegler();
  TestPolya();
  TestLorentzian();
  TestDirection();
  TestLandau();

  std::cout << "Timing:\n";
  Benchmark<RandomEngineRoot, UInt_t>("RandomEngineRoot", 156);
  Benchmark<RandomEngineSTL, std::mt19937::result_type>("RandomEngineSTL", 42);
  return TEST_SUMMARY("Random.test");
}
