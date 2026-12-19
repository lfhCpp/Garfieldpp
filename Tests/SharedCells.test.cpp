#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/Numerics.hh"

using Garfield::Numerics::LinAlg::SparseSPDSolver;

int main(int argc, char** argv) {
  const bool gpu = argc == 2 && std::string(argv[1]) == "--cuda";
  SparseSPDSolver solver;
  solver.SetUseCuda(gpu);
  solver.SetTolerance(1.e-12);
  // Three copies of [[2,-1],[-1,3]] with a common vertex, one
  // reversed cell and an excluded conductor node in each cell.
  const std::vector<size_t> r{0, 2, 2, 4};
  const std::vector<int> c{0, 2, 0, 2};
  const std::vector<double> v{2., -1., -1., 3.};
  const std::vector<std::vector<int>> maps{
      {0, -1, 1}, {2, -1, 1}, {1, -1, 3}};
  auto check = [&](const std::vector<double>& rhs,
                   const std::vector<double>& expected) {
    std::vector<double> x;
    if (!EXPECT_TRUE(solver.Solve(rhs, x))) return;
    if (!EXPECT_EQUAL(x.size(), expected.size())) return;
    for (size_t i = 0; i < x.size(); ++i)
      EXPECT_NEAR(x[i], expected[i], 1.e-10);
  };
  EXPECT_TRUE(solver.ComputeSharedCells(4, r, c, v, maps));
  // Global diagonal (2,8,2,3), off-diagonals -1 on the three edges.
  check({0., 8., 4., 10.}, {1., 2., 3., 4.});
  check({-5., 27., -3., -9.}, {-1., 3., 0., -2.});
  check({0., 0., 0., 0.}, {0., 0., 0., 0.});
  check({0., 8., 4., 10.}, {1., 2., 3., 4.});

  EXPECT_TRUE(solver.Compute(2, {0, 2, 4}, {0, 1, 0, 1}, v));
  check({0., 5.}, {1., 2.});
  EXPECT_TRUE(solver.ComputeSharedCells(4, r, c, v, maps));
  check({0., 8., 4., 10.}, {1., 2., 3., 4.});

  std::vector<double> x;
  EXPECT_FALSE(solver.Solve({1.}, x));
  EXPECT_FALSE(solver.ComputeSharedCells(5, r, c, v, maps));
  EXPECT_FALSE(solver.Solve({1., 2., 3., 4.}, x));
  EXPECT_FALSE(solver.ComputeSharedCells(4, r, c, v, {}));
  EXPECT_FALSE(solver.ComputeSharedCells(2, r, c, v, {{0, -1, 0}}));
  EXPECT_FALSE(solver.ComputeSharedCells(2, r, c, v, {{0, -1, 2}}));
  EXPECT_FALSE(solver.ComputeSharedCells(2, r, c, v, {{0, 1}}));
  EXPECT_FALSE(solver.ComputeSharedCells(2, r, c, v, {{0, 1, -1}}));
  EXPECT_FALSE(solver.ComputeSharedCells(4, {0, 5, 2, 4}, c, v, maps));
  EXPECT_FALSE(solver.ComputeSharedCells(4, r, {0, 1, 0, 2}, v, maps));
  EXPECT_FALSE(solver.ComputeSharedCells(4, r, c, {-1., 0., 0., 1.}, maps));
  return TEST_SUMMARY("SharedCells.test");
}
