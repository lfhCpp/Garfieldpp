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
  auto noStats = [&]() {
    unsigned int iterations = 123;
    double residual = -1.;
    EXPECT_FALSE(solver.GetLastCudaSolveStats(iterations, residual));
    EXPECT_EQUAL(iterations, 123u);
    EXPECT_EQUAL(residual, -1.);
  };
  noStats();
  auto check = [&](const std::vector<double>& rhs,
                   const std::vector<double>& expected) {
    std::vector<double> x;
    if (!EXPECT_TRUE(solver.Solve(rhs, x))) return;
    if (gpu) {
      unsigned int iterations = 0;
      double residual = -1.;
      EXPECT_TRUE(solver.GetLastCudaSolveStats(iterations, residual));
      EXPECT_GE(residual, 0.);
      EXPECT_LE(residual, 1.e-12);
      if (rhs == std::vector<double>(rhs.size(), 0.)) {
        EXPECT_EQUAL(iterations, 0u);
        EXPECT_EQUAL(residual, 0.);
      } else {
        EXPECT_GT(iterations, 0u);
      }
    } else {
      noStats();
    }
    if (!EXPECT_EQUAL(x.size(), expected.size())) return;
    for (size_t i = 0; i < x.size(); ++i)
      EXPECT_NEAR(x[i], expected[i], 1.e-10);
  };
  EXPECT_TRUE(solver.ComputeSharedCells(4, r, c, v, maps));
  noStats();
  // Global diagonal (2,8,2,3), off-diagonals -1 on the three edges.
  check({0., 8., 4., 10.}, {1., 2., 3., 4.});
  check({-5., 27., -3., -9.}, {-1., 3., 0., -2.});
  check({0., 0., 0., 0.}, {0., 0., 0., 0.});
  check({0., 8., 4., 10.}, {1., 2., 3., 4.});

  EXPECT_TRUE(solver.Compute(2, {0, 2, 4}, {0, 1, 0, 1}, v));
  noStats();
  check({0., 5.}, {1., 2.});
  EXPECT_TRUE(solver.ComputeSharedCells(4, r, c, v, maps));
  noStats();
  check({0., 8., 4., 10.}, {1., 2., 3., 4.});

  std::vector<double> x;
  EXPECT_FALSE(solver.Solve({1.}, x));
  noStats();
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
  // Exercise both mirror seams and the two unpaired outer faces.
  // With GARFIELD_TILE_PCG=1 and --cuda this selects the packed GPU path.
  const std::vector<size_t> offsets{0, 3, 6, 9, 9};
  const std::vector<int> columns{0, 1, 2, 0, 1, 2, 0, 1, 2};
  const std::vector<double> weights{4., -1., -.5, -1., 3., -.5,
                                     -.5, -.5, 2.};
  std::vector<std::vector<int>> tiles;
  for (int t = 0; t < 42; ++t) {
    tiles.push_back({t, 42 + t / 2, 63 + (t + 1) / 2, -1});
  }
  std::vector<double> exact(85), rhs(85, 0.);
  for (int i = 0; i < 85; ++i) exact[i] = (i % 13) - 5.;
  for (const auto& tile : tiles) {
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        rhs[tile[i]] += weights[3 * i + j] * exact[tile[j]];
      }
    }
  }
  EXPECT_TRUE(solver.ComputeSharedCells(85, offsets, columns, weights, tiles));
  check(rhs, exact);
  if (gpu) {
    EXPECT_TRUE(solver.Solve(rhs, x));
    unsigned int it = 1;
    double rel = -1.;
    EXPECT_TRUE(solver.GetLastCudaSolveStats(it, rel));
    EXPECT_EQUAL(it, 0u);
    EXPECT_LE(rel, 1.e-12);
  }
  for (auto& xval : exact) xval *= -2.;
  for (auto& bval : rhs) bval *= -2.;
  check(rhs, exact);
  check(std::vector<double>(85), std::vector<double>(85));
  // Same number of cells and unknowns, but irregular seam sharing. The
  // generic solver must still work when only one tile changes orientation.
  std::swap(tiles[3][1], tiles[3][2]);
  rhs.assign(85, 0.);
  for (const auto& tile : tiles) {
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        rhs[tile[i]] += weights[3 * i + j] * exact[tile[j]];
      }
    }
  }
  EXPECT_TRUE(solver.ComputeSharedCells(85, offsets, columns, weights, tiles));
  check(rhs, exact);
  return TEST_SUMMARY("SharedCells.test");
}
