#include <cmath>
#include <iostream>
#include <vector>

#include "Assert.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/SuperParticle.hh"

using namespace Garfield;

namespace {

/// Gaussian cloud of nParticles unit-weight particles with the given
/// position and velocity spread (around a common drift velocity).
std::vector<SuperParticle> MakeCloud(const std::size_t nParticles,
                                     const double sigmaX,
                                     const double sigmaV) {
  std::vector<SuperParticle> p(nParticles);
  for (auto& particle : p) {
    for (std::size_t k = 0; k < 3; ++k) {
      particle.x[k] = RndmGaussian(0., sigmaX);
      particle.v[k] = RndmGaussian(0., sigmaV);
    }
    particle.v[2] += 5.e-3;  // Common drift along z.
    particle.t = 0.;
    particle.w = 1;
  }
  return p;
}

long TotalWeight(const std::vector<SuperParticle>& p) {
  long w = 0;
  for (const auto& particle : p) w += particle.w;
  return w;
}

std::array<double, 3> Momentum(const std::vector<SuperParticle>& p) {
  std::array<double, 3> mom = {0., 0., 0.};
  for (const auto& particle : p) {
    for (std::size_t k = 0; k < 3; ++k) mom[k] += particle.w * particle.v[k];
  }
  return mom;
}

double Energy(const std::vector<SuperParticle>& p) {
  double e = 0.;
  for (const auto& particle : p) {
    e += particle.w * (particle.v[0] * particle.v[0] +
                       particle.v[1] * particle.v[1] +
                       particle.v[2] * particle.v[2]);
  }
  return e;
}

void TestMerge(const MergeScheme scheme, const char* name) {
  std::cout << "Merge scheme: " << name << "\n";
  // Cloud well inside the 50 um fallback search radius, so that
  // merging is actually possible.
  constexpr std::size_t nParticles = 400;
  auto p = MakeCloud(nParticles, 10.e-4, 1.e-4);
  const long w0 = TotalWeight(p);
  const auto mom0 = Momentum(p);
  const double e0 = Energy(p);

  CreateSuperParticles(p, 20, scheme, nullptr);

  // Merging must conserve the total weight and reduce the particle count.
  EXPECT_EQUAL(TotalWeight(p), w0);
  EXPECT_LT(p.size(), nParticles);
  if (scheme == MergeScheme::ConserveMomentum) {
    const auto mom1 = Momentum(p);
    const double tol = 1.e-6 * std::fabs(mom0[2]);
    for (std::size_t k = 0; k < 3; ++k) EXPECT_NEAR(mom1[k], mom0[k], tol);
  } else if (scheme == MergeScheme::ConserveEnergy) {
    EXPECT_CLOSE(Energy(p), e0, 1.e-6);
  }
}

void TestSplit() {
  // A single isolated heavy particle has no neighbours, so its optimal
  // weight is one; it should be split (halved) up to the cap of three
  // splits per lineage, yielding eight particles.
  std::vector<SuperParticle> p(1);
  p[0].x = {0., 0., 0.};
  p[0].v = {0., 0., 5.e-3};
  p[0].t = 0.;
  p[0].w = 1000;

  CreateSuperParticles(p, 20, MergeScheme::ConserveEnergy, nullptr);

  EXPECT_EQUAL(TotalWeight(p), 1000L);
  if (!EXPECT_EQUAL(p.size(), std::size_t(8))) return;
  for (const auto& particle : p) EXPECT_EQUAL(particle.splits, 3);
}

void TestExplicitRadius() {
  // A user-requested search radius must override the automatic one.
  // With a radius much smaller than the inter-particle distance,
  // no particle sees enough neighbours and nothing is merged.
  constexpr std::size_t nParticles = 400;
  auto p = MakeCloud(nParticles, 10.e-4, 1.e-4);
  const long w0 = TotalWeight(p);
  CreateSuperParticles(p, 20, MergeScheme::ConserveEnergy, nullptr, 0.1e-4);
  EXPECT_EQUAL(p.size(), nParticles);
  EXPECT_EQUAL(TotalWeight(p), w0);
  // With a radius much larger than the cloud, merging must happen.
  CreateSuperParticles(p, 20, MergeScheme::ConserveEnergy, nullptr, 1.);
  EXPECT_LT(p.size(), nParticles);
  EXPECT_EQUAL(TotalWeight(p), w0);
}

void TestInvalidScheme() {
  // An invalid scheme must not merge (or lose) any particles.
  constexpr std::size_t nParticles = 10;
  auto p = MakeCloud(nParticles, 10.e-4, 1.e-4);
  const long w0 = TotalWeight(p);

  CreateSuperParticles(p, 5, static_cast<MergeScheme>(99), nullptr);

  EXPECT_EQUAL(p.size(), nParticles);
  EXPECT_EQUAL(TotalWeight(p), w0);
}

}  // namespace

int main() {
  RandomEngineRoot engine(1234567);
  Random::SetEngine(engine);

  TestMerge(MergeScheme::ConserveMomentum, "ConserveMomentum");
  TestMerge(MergeScheme::ConserveEnergy, "ConserveEnergy");
  TestMerge(MergeScheme::Random, "Random");
  TestSplit();
  TestExplicitRadius();
  TestInvalidScheme();
  return TEST_SUMMARY("SuperParticle.test");
}
