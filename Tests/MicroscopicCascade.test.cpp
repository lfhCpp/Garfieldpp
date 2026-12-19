#include "Garfield/MicroscopicCascade.hh"

#include <iostream>

#include "Assert.hh"
#include "Garfield/MediumMagboltz.hh"
using namespace Garfield;
using C = MicroscopicCascade;
struct Slab {
  int operator()(C::Vec p, int&, C::Vec& e) const {
    e = {0, 0, 141};
    return fabs(p.z) < 1.;
  }
  double distance(C::Vec p, C::Vec v) const {
    return v.z == 0. ? INFINITY : (copysign(1., v.z) - p.z) / v.z;
  }
};
int main() {
  MediumMagboltz m;
  m.SetComposition("Ar", 90., "CH4", 10.);
  m.SetMaxPhotonEnergy(200.);
  m.EnablePenningTransfer(.57, 0., "ar");
  C c(m);
  auto t = c.View();
  int level = -1;
  double err = 0;
  auto compare = [&](double e) {
    double ref = m.GetPhotonCollisionRate(e);
    err = std::max(err, fabs(t.rate(e) - ref) / std::max(1.e-20, ref));
  };
  for (int j = 1; j <= 20000; ++j) compare(j * .01);
  for (int i = 0; i < t.nStates; i++) {
    auto& s = t.states[i];
    if (s.profile < 0) continue;
    if (level < 0) level = i;
    for (int j = -1000; j <= 1000; ++j) compare(s.energy + j * s.scale * .01);
  }
  std::cout << "max relative rate error " << err << std::endl;
  EXPECT_TRUE(err < .0001);
  if (!EXPECT_TRUE(level >= 0)) return 1;
  // Compare the same set of excited levels with native Garfield sampling.
  std::vector<Medium::Secondary> secondaries;
  C::Track daughters[256]{};
  unsigned ids[256]{};
  int samples = 0;
  double photons[2]{}, electrons[2]{}, delays[2]{};
  for (int j = 0; j < t.electrons.terms; ++j) {
    int state = t.shells[j].state;
    if (state < 0) continue;
    for (int k = 0; k < 65536; ++k) {
      int last = -1;
      m.ComputeDeexcitation(j, last, secondaries);
      for (auto& s : secondaries) {
        photons[0] += s.type == Particle::Photon;
        electrons[0] += s.type == Particle::Electron;
        delays[0] += s.time;
      }
      C::Counts counts{};
      CascadeOptions limits;
      limits.capacity = 256;
      limits.end = 1.e12;
      auto parent = C::Track::Seed({0, 0, 0}, 20., (++samples) * 104729ULL);
      t.decay(0, parent, state, {daughters, ids, &counts, limits});
      C::CheckError(counts.error);
      for (unsigned i = 0; i < counts.total; ++i) {
        photons[1] += daughters[i].photon;
        electrons[1] += !daughters[i].photon;
        delays[1] += daughters[i].time;
      }
    }
  }
  std::cout << "native vs batch decays=" << samples << " photons=" << photons[0]
            << "/" << photons[1] << " electrons=" << electrons[0] << "/"
            << electrons[1] << " summed delay(ns)=" << delays[0] << "/"
            << delays[1] << std::endl;
  EXPECT_GT(samples, 10000);
  EXPECT_NEAR(photons[0], photons[1], .03 * photons[0]);
  EXPECT_NEAR(electrons[0], electrons[1], .03 * electrons[0]);
  EXPECT_NEAR(delays[0], delays[1], .06 * delays[0]);
  C::Tracks seeds;
  for (int i = 0; i < 4096; i++) {
    double e = i % 4 == 0   ? t.states[level].energy
               : i % 4 == 1 ? 18.
               : i % 4 == 2 ? 2.
                            : 35.;
    seeds.push_back(
        C::Track::Seed({0, 0, 0}, e, (i + 1) * 104729ULL, i % 4 != 3));
  }
  CascadeOptions o;
  o.end = 3.;
  o.capacity = 65536;
  auto results = c.Transport(seeds, Slab{}, o);
  int line = 0, escape = 0, photo = 0, rad = 0, impact = 0, pen = 0, trans = 0,
      quench = 0;
  for (size_t i = 0; i < results.size(); i++) {
    auto& r = results[i];
    EXPECT_TRUE(r.p.status != StatusAlive && r.p.t <= o.end + 1.e-10 &&
                r.p.t >= r.time);
    if (i >= seeds.size()) {
      EXPECT_TRUE(r.parent >= 0 && size_t(r.parent) < i);
      EXPECT_TRUE(r.time >= results[r.parent].time);
    }
    line += r.absorption == C::Line;
    escape += r.photon && r.p.status == StatusLeftDriftMedium;
    photo += r.origin == C::Photoelectric;
    rad += r.origin == C::Radiative;
    impact += r.origin == C::Impact;
    pen += r.p.penning;
    trans += r.transitions;
    quench += r.quenched;
  }
  std::cout << "tracks " << results.size() << " lines " << line << " escape "
            << escape << " photo " << photo << " rad " << rad << " impact "
            << impact << " pen " << pen << " transitions " << trans
            << " quench " << quench << std::endl;
  EXPECT_TRUE(line && escape && photo && rad && impact && pen && quench);
  o.capacity = seeds.size();
  EXPECT_THROW(c.Transport(seeds, Slab{}, o), std::overflow_error);
  C noTrap(m, false);
  EXPECT_TRUE(noTrap.View().rate(t.states[level].energy) <
              t.rate(t.states[level].energy));
  return TEST_SUMMARY("MicroscopicCascade.test");
}
