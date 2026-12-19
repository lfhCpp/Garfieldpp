#include "Garfield/MicroscopicBatch.hh"

#include <iostream>

#include "Assert.hh"
#include "Garfield/MediumMagboltz.hh"
using namespace Garfield;
using B = MicroscopicBatch;
struct Field {
  int operator()(B::Vec p, int&, B::Vec& e) const {
    e = {0., 0., 282.};
    return p.z > 0. && p.z < 1.;
  }
};
int main() {
  using namespace PenningTransfer;
  EXPECT_EQUAL(Energy(15, 15, 1., .2), 0.);
  EXPECT_EQUAL(Energy(16, 15, .57, .57), 0.);
  EXPECT_EQUAL(Energy(16, 15, 0., 0.), 0.);
  EXPECT_EQUAL(Energy(16, 15, .57, .56), 1.);
  EXPECT_NEAR(Radius(0.01, .125), .005, 1.e-15);
  MediumMagboltz gas;
  gas.SetComposition("ar", 90., "ch4", 10.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  EXPECT_TRUE(gas.EnablePenningTransfer(.57, 0., "ar"));
  B batch(gas);
  auto t = batch.View();
  int j = -1;
  for (int i = 0; i < t.terms; ++i) {
    auto l = t.levels[i];
    if (l.probability > 0 && l.loss * l.mass > t.threshold) {
      j = i;
      break;
    }
  }
  if (!EXPECT_TRUE(j >= 0)) return 1;
  auto level = t.levels[j];
  EXPECT_NEAR(level.probability, .57, 1.e-10);
  double one = 1., half = .5;
  t.cdf = &one;
  t.par = &half;
  t.cut = &one;
  t.terms = 1;
  t.levels = &level;
  int count = 0;
  for (int i = 0; i < 100000; i++) {
    auto p = B::Seed({0., 0., .5}, 30., i);
    t.collide(p, 0);
    count += p.penning;
  }
  std::cout << "forced eligible excitation transfers " << count << "/100000\n";
  EXPECT_NEAR(count / 100000., .57, .007);
  std::vector<B::Electron> v;
  for (int i = 0; i < 512; i++) v.push_back(B::Seed({0., 0., .5}, 30., i));
  auto copy = v;
  batch.DriftElectronsBatch(v, Field{}, .2);
  int pen = 0;
  for (size_t i = 0; i < v.size(); ++i) {
    EXPECT_TRUE(v[i].status == StatusOutsideTimeWindow ||
                v[i].status == StatusAttached);
    EXPECT_TRUE(v[i].collisions > 0);
    pen += v[i].penning;
    while (!copy[i].status) batch.View().advance(copy[i], Field{}, .2, 17);
    EXPECT_EQUAL(v[i].rng, copy[i].rng);
    EXPECT_EQUAL(v[i].pos.z, copy[i].pos.z);
  }
  std::cout << "real P10 transfers " << pen << "\n";
  EXPECT_GT(pen, 0);
  return TEST_SUMMARY("MicroscopicBatch.test");
}
