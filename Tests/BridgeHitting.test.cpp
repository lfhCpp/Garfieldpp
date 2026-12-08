// First-hitting fraction of a Brownian bridge that touches an absorbing
// face (RndmBridgeHittingFraction): the bisection sampler is compared
// with the closed-form distribution that follows from the reflection
// principle. For a bridge from distance a to distance b over the step,
// with variance s2 along the face normal, conditioned on touching, the
// first-hitting fraction f has density
//   g(f) = a / sqrt(2 pi s2) f^(-3/2) (1 - f)^(-1/2)
//          exp(-a^2 / (2 s2 f) - b^2 / (2 s2 (1 - f)) + (a + b)^2 / (2 s2)),
// which integrates to one. The sampler resolves f to 1/64 of the step,
// so its empirical distribution is compared with the exact one at the
// bin edges, where the two must agree up to statistics.

#include <cmath>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/Random.hh"

using namespace Garfield;

namespace {

double Density(const double f, const double a, const double b,
               const double s2) {
  if (f <= 0. || f >= 1.) return 0.;
  return a / std::sqrt(2. * Pi * s2) * std::pow(f, -1.5) / std::sqrt(1. - f) *
         std::exp(-a * a / (2. * s2 * f) - b * b / (2. * s2 * (1. - f)) +
                  (a + b) * (a + b) / (2. * s2));
}

/// Exact distribution function at f, by Simpson on a fine grid.
double Cdf(const double f, const double a, const double b, const double s2) {
  constexpr int n = 20000;
  const double h = f / n;
  double sum = Density(0., a, b, s2) + Density(f, a, b, s2);
  for (int i = 1; i < n; ++i) {
    sum += (i % 2 ? 4. : 2.) * Density(i * h, a, b, s2);
  }
  return sum * h / 3.;
}

void Test(const double a, const double b, const double s2) {
  std::cout << "    a = " << a << ", b = " << b << ", s2 = " << s2
            << " (touch probability " << std::exp(-2. * a * b / s2) << ")\n";
  // The density must integrate to one.
  EXPECT_NEAR(Cdf(1., a, b, s2), 1., 1.e-3);
  constexpr int nSamples = 200000;
  constexpr int nBins = 64;
  std::vector<int> hist(nBins, 0);
  for (int i = 0; i < nSamples; ++i) {
    const double f = RndmBridgeHittingFraction(a, b, s2);
    if (!EXPECT_TRUE(f > 0. && f < 1.)) return;
    ++hist[std::min(int(f * nBins), nBins - 1)];
  }
  // Compare the empirical and exact distribution functions at the
  // bin edges. The statistical error is at most 0.5 / sqrt(nSamples).
  constexpr double tol = 0.005;
  int cum = 0;
  for (int k = 1; k < nBins; ++k) {
    cum += hist[k - 1];
    const double fk = double(k) / nBins;
    const double emp = double(cum) / nSamples;
    const double ref = Cdf(fk, a, b, s2);
    if (k % 8 == 0) {
      std::cout << "      f = " << fk << ": sampled " << emp << ", exact "
                << ref << "\n";
    }
    EXPECT_NEAR(emp, ref, tol);
  }
}

}  // namespace

int main() {
  Random::SetSeed(20260906);
  // Symmetric, start close to the face, end close to the face, and a
  // rare touch (small variance compared with the distances).
  Test(1., 1., 1.);
  Test(0.2, 2., 1.);
  Test(2., 0.2, 1.);
  Test(0.5, 0.5, 0.05);
  return TEST_SUMMARY("BridgeHitting.test");
}
