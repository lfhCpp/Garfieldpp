#include "Garfield/Numerics.hh"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "Assert.hh"

using namespace Garfield::Numerics;

namespace {

/// Largest absolute deviation between two vectors.
double MaxDeviation(const std::vector<double>& x,
                    const std::vector<double>& y) {
  double dmax = 0.;
  const size_t n = std::min(x.size(), y.size());
  for (size_t i = 0; i < n; ++i) {
    dmax = std::max(dmax, std::fabs(x[i] - y[i]));
  }
  return dmax;
}

/// Solve the 1D Poisson problem -u'' = 1, u(0) = u(N + 1) = 0,
/// discretised with unit grid spacing: A = tridiag(-1, 2, -1).
/// Exact solution: u_j = j (N + 1 - j) / 2 (1-based j).
void TestSparse(const LinAlg::SparseSPDSolver::Mode mode,
                const std::string& name) {
  std::cout << "Sparse solver mode: " << name << ".\n";
  constexpr size_t n = 100;
  std::vector<size_t> rowStart(n + 1, 0);
  std::vector<int> cols;
  std::vector<double> vals;
  for (size_t i = 0; i < n; ++i) {
    if (i > 0) {
      cols.push_back(i - 1);
      vals.push_back(-1.);
    }
    cols.push_back(i);
    vals.push_back(2.);
    if (i + 1 < n) {
      cols.push_back(i + 1);
      vals.push_back(-1.);
    }
    rowStart[i + 1] = cols.size();
  }
  LinAlg::SparseSPDSolver solver;
  solver.SetMode(mode);
  solver.SetTolerance(1.e-12);
  solver.SetMaxIterations(10000);
  if (!EXPECT_TRUE(solver.Compute(n, rowStart, cols, vals))) return;
  const std::vector<double> b(n, 1.);
  std::vector<double> x;
  if (!EXPECT_TRUE(solver.Solve(b, x))) return;
  std::vector<double> exact(n, 0.);
  for (size_t i = 0; i < n; ++i) {
    const double j = i + 1;
    exact[i] = 0.5 * j * (n + 1 - j);
  }
  EXPECT_NEAR(MaxDeviation(x, exact), 0., 1.e-6);
  // Second right-hand side, using the same factorisation:
  // A x = e_k has the solution x_i = G(i, k),
  // with the Green's function G(i, j) = min(i, j) (N + 1 - max(i, j)) / (N + 1)
  // (1-based indices).
  constexpr size_t k = 24;
  std::vector<double> b2(n, 0.);
  b2[k] = 1.;
  if (!EXPECT_TRUE(solver.Solve(b2, x))) return;
  for (size_t i = 0; i < n; ++i) {
    const double lo = std::min(i, k) + 1;
    const double hi = std::max(i, k) + 1;
    exact[i] = lo * (n + 1 - hi) / (n + 1);
  }
  EXPECT_NEAR(MaxDeviation(x, exact), 0., 1.e-6);
}

void TestDense() {
  const std::vector<std::vector<double> > a = {{4., 1., 0., 0.5},
                                               {1., 5., 2., 0.},
                                               {0., 2., 6., 1.},
                                               {0.5, 0., 1., 3.}};
  const size_t n = a.size();
  const std::vector<double> xTrue = {1., -2., 3., -4.};
  std::vector<double> b(n, 0.);
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < n; ++j) b[i] += a[i][j] * xTrue[j];
  }
  // One-shot solve (destroys the matrix).
  auto aCopy = a;
  auto bCopy = b;
  if (!EXPECT_TRUE(LinAlg::SolveDense(aCopy, bCopy))) return;
  EXPECT_NEAR(MaxDeviation(bCopy, xTrue), 0., 1.e-8);
  // Reusable factorisation.
  LinAlg::DenseLU lu;
  if (!EXPECT_TRUE(lu.Compute(a))) return;
  std::vector<double> x;
  if (!EXPECT_TRUE(lu.Solve(b, x))) return;
  EXPECT_NEAR(MaxDeviation(x, xTrue), 0., 1.e-8);
  // Second right-hand side (unit vector): the solution is a column
  // of the inverse.
  std::vector<double> e(n, 0.);
  e[2] = 1.;
  if (!EXPECT_TRUE(lu.Solve(e, x))) return;
  std::vector<std::vector<double> > inv;
  if (!EXPECT_TRUE(lu.Invert(inv))) return;
  for (size_t i = 0; i < n; ++i) EXPECT_NEAR(x[i], inv[i][2], 1.e-8);
  // Check A * A^{-1} = I.
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < n; ++j) {
      double sum = 0.;
      for (size_t k = 0; k < n; ++k) sum += a[i][k] * inv[k][j];
      EXPECT_NEAR(sum, i == j ? 1. : 0., 1.e-8);
    }
  }
  // A singular matrix should be reported.
  std::vector<std::vector<double> > singular = {{1., 2.}, {2., 4.}};
  std::vector<double> rhs = {1., 1.};
  EXPECT_FALSE(LinAlg::SolveDense(singular, rhs));
}

}  // namespace

int main() {
  std::cout << "Linear-algebra backend: " << LinAlg::Backend() << ".\n";
  // If the expected backend is specified (as done in the CI jobs), make sure
  // it is indeed the one that was compiled in. Otherwise a build in which
  // Eigen was not found would silently test the built-in routines only.
  if (const char* expected = std::getenv("GARFIELD_TEST_BACKEND")) {
    EXPECT_EQUAL(LinAlg::Backend(), std::string(expected));
  }
  using Mode = LinAlg::SparseSPDSolver::Mode;
  TestSparse(Mode::Automatic, "automatic");
  TestSparse(Mode::Direct, "direct");
  TestSparse(Mode::Iterative, "iterative");
  TestDense();
  return TEST_SUMMARY("LinAlg.test");
}
