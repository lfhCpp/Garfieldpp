#include <iostream>
#include <numeric>
#include <random>

#include "../GPU/Layout.hh"
using namespace tilepcg;
using namespace std;
int main() {
  mt19937 rng(314);
  for (int n : {1,  2,  3,  4,  5,  7,  15,  16,  31,  32,  41,
                42, 43, 60, 63, 64, 65, 127, 128, 255, 256, 1025}) {
    int na = (n + 1) / 2, total = n + na + n / 2 + 1;
    vector<int> ids(total);
    iota(ids.begin(), ids.end(), 0);
    shuffle(ids.begin(), ids.end(), rng);
    vector<vector<int>> tiles;
    for (int t = 0; t < n; t++)
      tiles.push_back({ids[t], ids[n + t / 2], ids[n + na + (t + 1) / 2], -1});
    SharedCellMatrix m;
    if (!m.Build(total, {0, 3, 6, 9, 9}, {0, 1, 2, 0, 1, 2, 0, 1, 2},
                 {4., -1., -.5, -1., 3., -.5, -.5, -.5, 2.}, tiles))
      return 1;
    Layout<> l;
    if (!l.build(m) || l.count != n) return 2;
    View<> v{l.interior,
             l.paired,
             l.offsets.data(),
             l.cols.data(),
             l.values.data(),
             l.diagonal.data(),
             n};
    vector<double> x(total), y(total);
    for (auto& a : x) a = int(rng() % 100) - 50;
    m.Multiply(x, y);
    auto p = l.pack(x);
    for (int i = 0; i < total; i++) {
      if ((i < n * l.interior ? v.product<false>(i, p.data())
                              : v.product<true>(i, p.data())) != y[l.perm[i]] ||
          v.diagonal(i) != m.diagonal[l.perm[i]])
        return 3;
    }
    if (n > 2) {
      swap(m.ids[1], m.ids[2]);
      if (Layout<>{}.build(m)) return 4;
    }
  }
  cout << "Mirror layout tests passed\n";
}
