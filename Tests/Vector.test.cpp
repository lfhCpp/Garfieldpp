#include "Garfield/Vector.hh"

#include <array>
#include <cstddef>

#include "Assert.hh"

using namespace Garfield;

namespace {

void TestConstruction() {
  // Default-constructed vectors are zero.
  Vec3D zero;
  EXPECT_EQUAL(zero.size(), std::size_t(3));
  EXPECT_NEAR(zero.x(), 0., 0.);
  EXPECT_NEAR(zero.y(), 0., 0.);
  EXPECT_NEAR(zero.z(), 0., 0.);

  Vec3D vec(.1, .2, .3);
  EXPECT_NEAR(vec.x(), .1, 0.);
  EXPECT_NEAR(vec.y(), .2, 0.);
  EXPECT_NEAR(vec.z(), .3, 0.);
  // The accessors return references, so they can be assigned to.
  vec.y() = 2.;
  EXPECT_NEAR(vec.y(), 2., 0.);
  vec[2] = 3.;
  EXPECT_NEAR(vec.z(), 3., 0.);

  // Single-precision vectors.
  Vec3F flt(1.f, 2.f, 3.f);
  EXPECT_NEAR(flt.z(), 3., 0.);

  // Vectors with fewer than three components.
  Vec1Impl<double> vec1(1.);
  EXPECT_EQUAL(vec1.size(), std::size_t(1));
  EXPECT_NEAR(vec1.x(), 1., 0.);
  Vec2Impl<double> vec2(1., 2.);
  EXPECT_EQUAL(vec2.size(), std::size_t(2));
  EXPECT_NEAR(vec2.x(), 1., 0.);
  EXPECT_NEAR(vec2.y(), 2., 0.);
}

void TestArithmetic() {
  Vec3D vec1(.1, .2, .3);
  Vec3D vec2(2., 4., 6.);

  Vec3D sum = vec1 + vec2;
  EXPECT_NEAR(sum.x(), 2.1, 1.e-12);
  EXPECT_NEAR(sum.y(), 4.2, 1.e-12);
  EXPECT_NEAR(sum.z(), 6.3, 1.e-12);

  Vec3D diff = vec2 - vec1;
  EXPECT_NEAR(diff.x(), 1.9, 1.e-12);
  EXPECT_NEAR(diff.y(), 3.8, 1.e-12);
  EXPECT_NEAR(diff.z(), 5.7, 1.e-12);

  Vec3D scaled = vec2 * 0.5;
  EXPECT_NEAR(scaled.x(), 1., 1.e-12);
  EXPECT_NEAR(scaled.y(), 2., 1.e-12);
  EXPECT_NEAR(scaled.z(), 3., 1.e-12);

  Vec3D divided = vec2 / 2.;
  EXPECT_NEAR(divided.x(), 1., 1.e-12);
  EXPECT_NEAR(divided.y(), 2., 1.e-12);
  EXPECT_NEAR(divided.z(), 3., 1.e-12);

  // The operands must not be modified.
  EXPECT_NEAR(vec1.x(), .1, 0.);
  EXPECT_NEAR(vec2.x(), 2., 0.);
}

void TestArrayConversion() {
  Vec3D vec(.1, .2, .3);
  // Conversion to a plain array (the vector derives from std::array).
  std::array<double, 3> arr = vec;
  EXPECT_NEAR(arr[0], .1, 0.);
  EXPECT_NEAR(arr[1], .2, 0.);
  EXPECT_NEAR(arr[2], .3, 0.);
  // ... and back.
  Vec3D copy;
  copy = arr;
  EXPECT_NEAR(copy.x(), .1, 0.);
  EXPECT_NEAR(copy.y(), .2, 0.);
  EXPECT_NEAR(copy.z(), .3, 0.);
}

}  // namespace

int main() {
  TestConstruction();
  TestArithmetic();
  TestArrayConversion();
  return TEST_SUMMARY("Vector.test");
}
