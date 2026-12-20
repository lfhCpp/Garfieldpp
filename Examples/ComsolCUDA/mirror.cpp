// Independent check of the same sheet using three mirrored 1 mm square cells.
// Each rectangle is split into linear triangles, uniform in y. Ground both
// plates for the perturbation. Each vertical edge has three free nodes.
#include <cmath>
#include <iostream>
#include <vector>

#include "Garfield/FundamentalConstants.hh"
#include "Garfield/Numerics.hh"

using namespace Garfield;

int main() {
  // Local ordering: left edge bottom to top, then right edge bottom to top.
  // dx/dz = 4, so vertical edge weights are 2 and horizontal ones 1/4.
  const std::vector<size_t> row{0, 3, 7, 10, 13, 17, 20};
  const std::vector<int> col{0, 1, 3, 0, 1, 2, 4, 1, 2, 5,
                             0, 3, 4, 1, 3, 4, 5, 2, 4, 5};
  const std::vector<double> k{4.25, -2,   -.25, -2,   4.25, -2,  -.25,
                              -2,   4.25, -.25, -.25, 4.25, -2,  -.25,
                              -2,   4.25, -2,   -.25, -2,   4.25};
  constexpr int copies = 3;
  std::vector<std::vector<int>> cells;
  std::vector<double> rhs(3 * (copies + 1), 0.), v;
  const double load = 3.e5 * ElementaryCharge / (.1 * VacuumPermittivity);
  for (int i = 0; i < copies; ++i) {
    const int a = 3 * (i + i % 2), b = 3 * (i + 1 - i % 2);
    cells.push_back({a, a + 1, a + 2, b, b + 1, b + 2});
    rhs[a + 1] += load / 2;
    rhs[b + 1] += load / 2;
  }

  Numerics::LinAlg::SparseSPDSolver pcg;
  pcg.SetUseCuda(true);
  pcg.SetTolerance(1.e-10);
  if (!pcg.ComputeSharedCells(rhs.size(), row, col, k, cells) ||
      !pcg.Solve(rhs, v))
    return 1;
  for (size_t j = 0; j < v.size(); ++j) {
    const double expected = load * (j % 3 == 1 ? .25 : .125);
    if (!(std::abs(v[j] - expected) < 1.e-8)) return 1;
  }
  std::cout << "Field correction: +/-" << v[1] / .05 << " V/cm\n";
}
