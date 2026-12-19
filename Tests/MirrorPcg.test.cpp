#include <iostream>
#include <numeric>
#include <random>

#include "../GPU/Aggregation.hh"
#include "../GPU/CudaSparsePcg.h"

namespace {
using namespace tilepcg;
using std::vector;
bool check(int n, bool irregular = false) {
  const int a = (n + 1) / 2, b = n / 2 + 1, N = 9 * n + 8 * (a + b);
  std::mt19937 rng(n);
  vector<int> ids(N);
  std::iota(ids.begin(), ids.end(), 0);
  std::shuffle(ids.begin(), ids.end(), rng);
  vector<vector<int>> cells(n);
  for (int t = 0; t < n; ++t) {
    auto& c = cells[t];
    for (int i = 0; i < 9; i++) c.push_back(ids[i * n + t]);
    for (int i = 0; i < 8; i++) c.push_back(ids[9 * n + i * a + t / 2]);
    for (int i = 0; i < 8; i++)
      c.push_back(ids[9 * n + 8 * a + i * b + (t + 1) / 2]);
    c.push_back(-1);
  }
  if (irregular) std::swap(cells[0][9], cells[0][17]);
  // One local tridiagonal SPD operator and one excluded node.
  vector<size_t> r{0};
  vector<int> col;
  vector<double> val;
  for (int i = 0; i < 25; ++i) {
    for (int j = std::max(0, i - 1); j <= std::min(24, i + 1); j++) {
      col.push_back(j);
      val.push_back(j == i ? 3. : -1.);
    }
    r.push_back(col.size());
  }
  r.push_back(col.size());
  SharedCellMatrix m;
  if (!m.Build(N, r, col, val, cells)) return false;
  Layout<> l;
  if (l.build(m) == irregular) return false;
  if (!irregular && !Hierarchy{}.build(l)) return false;
  Garfield::Numerics::LinAlg::CudaSparsePcg solver;
  if (!solver.ComputeSharedCells(m)) return false;
  vector<double> exact(N), rhs(N), x, ax(N);
  unsigned it = 0;
  double residual = 0.;
  for (int pass = 0; pass < 4; pass++) {
    if (pass != 1)
      for (auto& u : exact) u = pass == 3 ? 0. : int(rng() % 201) - 100.;
    m.Multiply(exact, rhs);
    if (!solver.Solve(rhs, x, 1.e-10, 200, it, residual) ||
        x.size() != exact.size())
      return false;
    if (pass == 1 && !irregular && it != 0) return false;
    m.Multiply(x, ax);
    double err = 0., norm = 0.;
    for (int i = 0; i < N; i++) {
      err += (rhs[i] - ax[i]) * (rhs[i] - ax[i]);
      norm += rhs[i] * rhs[i];
    }
    if (!(err <= 1.01e-20 * norm)) return false;
  }
  return true;
}
}  // namespace
int main() {
  for (int n : {1, 2, 3, 5, 6, 41, 42, 43, 60, 65, 129}) {
    if (!check(n)) {
      std::cerr << "Mirror solve failed with " << n << " cells\n";
      return 1;
    }
  }
  return check(5, true) ? 0 : 2;
}
