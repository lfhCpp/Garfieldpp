#include "Garfield/Symmetry.hh"

#include <cstddef>

#include "Assert.hh"
#include "Garfield/Exceptions.hh"

using namespace Garfield;
using Type = Symmetry::Type;

namespace {

void TestCounting() {
  Symmetry sym;
  // Nothing is active initially.
  EXPECT_EQUAL(sym.NumberOf(Type::Triangle), std::size_t(0));
  EXPECT_FALSE(sym.Has(Type::MirrorX));

  sym.Activate(Type::Triangle);
  sym.Activate(Type::MirrorX);
  sym.Activate(Type::MirrorY);
  EXPECT_EQUAL(sym.NumberOf(Type::Triangle), std::size_t(3));
  EXPECT_EQUAL(sym.NumberOf(Type::TriangleXY), std::size_t(1));
  EXPECT_EQUAL(sym.NumberOf(Type::Mirror), std::size_t(2));
  EXPECT_EQUAL(sym.NumberOf(Type::MirrorZ), std::size_t(0));
  EXPECT_EQUAL(sym.NumberOf(Type::Periodic), std::size_t(0));
  EXPECT_TRUE(sym.Has(Type::MirrorX));
  EXPECT_TRUE(sym.Has(Type::Mirror));
  EXPECT_FALSE(sym.Has(Type::MirrorZ));

  // Deactivating one axis must not affect the others.
  sym.Deactivate(Type::MirrorX);
  EXPECT_FALSE(sym.Has(Type::MirrorX));
  EXPECT_TRUE(sym.Has(Type::MirrorY));
  EXPECT_EQUAL(sym.NumberOf(Type::Mirror), std::size_t(1));
  // Set is Activate/Deactivate depending on the flag.
  sym.Set(Type::MirrorX, true);
  EXPECT_TRUE(sym.Has(Type::MirrorX));
  sym.Set(Type::MirrorX, false);
  EXPECT_FALSE(sym.Has(Type::MirrorX));

  sym.Reset();
  EXPECT_EQUAL(sym.NumberOf(Type::Triangle), std::size_t(0));
  EXPECT_EQUAL(sym.NumberOf(Type::Mirror), std::size_t(0));
}

void TestPerAxis() {
  Symmetry sym;
  sym.Activate(Type::Triangle);
  sym.Activate(Type::MirrorX);
  sym.Activate(Type::PeriodicZ);

  // The symmetries involving x are MirrorX, TriangleXY and TriangleXZ.
  const Symmetry symX = sym.GetSymmetriesX();
  EXPECT_EQUAL(symX.NumberOf(Type::Mirror), std::size_t(1));
  EXPECT_EQUAL(symX.NumberOf(Type::Triangle), std::size_t(2));
  EXPECT_EQUAL(symX.NumberOf(Type::Periodic), std::size_t(0));
  // ... those involving y are TriangleXY and TriangleYZ, ...
  const Symmetry symY = sym.GetSymmetriesY();
  EXPECT_EQUAL(symY.NumberOf(Type::Mirror), std::size_t(0));
  EXPECT_EQUAL(symY.NumberOf(Type::Triangle), std::size_t(2));
  // ... and those involving z are PeriodicZ, TriangleXZ and TriangleYZ.
  const Symmetry symZ = sym.GetSymmetriesZ();
  EXPECT_EQUAL(symZ.NumberOf(Type::Periodic), std::size_t(1));
  EXPECT_EQUAL(symZ.NumberOf(Type::Triangle), std::size_t(2));

  // Indexed access must agree with the named functions.
  EXPECT_EQUAL(sym.GetSymmetries(0).NumberOf(Type::Triangle),
               symX.NumberOf(Type::Triangle));
  EXPECT_EQUAL(sym.GetSymmetries(1).NumberOf(Type::Triangle),
               symY.NumberOf(Type::Triangle));
  EXPECT_EQUAL(sym.GetSymmetries(2).NumberOf(Type::Periodic),
               symZ.NumberOf(Type::Periodic));
  // An invalid index is an error.
  EXPECT_THROW(sym.GetSymmetries(3), Exception);
}

void TestNumberOfOperations() {
  Symmetry sym;
  EXPECT_EQUAL(sym.GetNOps(0), 0);
  sym.SetNOps(1, 5);
  EXPECT_EQUAL(sym.GetNOps(1), 5);
  EXPECT_EQUAL(sym.GetNOps(0), 0);
  // Out-of-range indices are ignored.
  sym.SetNOps(3, 7);
  EXPECT_EQUAL(sym.GetNOps(3), 0);
}

}  // namespace

int main() {
  TestCounting();
  TestPerAxis();
  TestNumberOfOperations();
  return TEST_SUMMARY("Symmetry.test");
}
