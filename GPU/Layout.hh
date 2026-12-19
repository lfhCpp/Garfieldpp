#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "SharedCellMatrix.hh"

namespace tilepcg {
using Garfield::Numerics::LinAlg::SharedCellMatrix;

// Pack consecutive global unknowns for all mirror copies of one local node.
// Interior rows: T distinct unknowns. At the two types of interfaces share
// (0,1),(2,3)... or (1,2),(3,4)... respectively. The outer faces stay single.
template <int Fixed = 0>
struct Layout {
  int count = Fixed;
  int interior = 0, paired = 0, outer = 0;
  std::vector<int> perm, offsets, cols;
  std::vector<double> values, diagonal;
  bool build(const SharedCellMatrix& m) {
    const int w = m.width;
    if (w <= 0 || m.ids.empty() || m.ids.size() > INT_MAX || m.ids.size() % w ||
        !perm.empty())
      return false;
    count = int(m.ids.size() / w);
    const int T = count;
    if ((Fixed && T != Fixed) || m.head.size() > size_t(INT_MAX / 4))
      return false;
    std::vector<int> rows[3], code(w, -1);
    for (int j = 0; j < w; ++j) {
      if (m.ids[j] < 0) continue;
      int kind = T > 1 && m.ids[j] == m.ids[w + j]           ? 1
                 : T > 2 && m.ids[w + j] == m.ids[2 * w + j] ? 2
                                                             : 0;
      rows[kind].push_back(j);
    }
    interior = rows[0].size();
    paired = rows[1].size();
    outer = rows[2].size();
    if (size_t(interior) * T + size_t(paired) * ((T + 1) / 2) +
            size_t(outer) * (T / 2 + 1) !=
        m.head.size())
      return false;
    std::vector<char> used(m.head.size());
    for (int type = 0; type < 3; ++type) {
      // Keep close nodes together while reducing warp divergence.
      auto& list = rows[type];
      for (size_t k = 0; k < list.size(); k += 512)
        std::stable_sort(list.begin() + k,
                         list.begin() + std::min(list.size(), k + 512),
                         [&](int a, int b) {
                           return m.offset[a + 1] - m.offset[a] <
                                  m.offset[b + 1] - m.offset[b];
                         });
      for (int j : list) {
        const int base = perm.size();
        code[j] = 4 * base + (type ? type + 1 : 0);
        for (int t = 0; t < T; t++) {
          const int u = m.ids[t * w + j],
                    idx = base + (type ? (t + type - 1) / 2 : t);
          if (u < 0 || u >= int(used.size())) return false;
          if (idx == int(perm.size())) {
            if (used[u]) return false;
            used[u] = 1;
            perm.push_back(u);
          } else if (perm.at(idx) != u)
            return false;
        }
        diagonal.push_back(m.diagonal[perm[base]] / (type == 1 ? 2. : 1.));
        for (int i = base; i < int(perm.size()); i++) {
          const bool single =
              (type == 2 && i == base) ||
              (i == int(perm.size()) - 1 && (T % 2 == (type == 1)));
          int factor = !type || single ? 1 : 2;
          if (m.diagonal[perm[i]] != factor * diagonal.back()) return false;
        }
      }
    }
    if (perm.size() != m.head.size()) return false;
    offsets.push_back(0);
    values.reserve(m.value.size());
    cols.reserve(m.value.size());
    for (auto& list : rows)
      for (int j : list) {
        for (int l = m.offset[j]; l < m.offset[j + 1]; ++l) {
          const int key = code[m.column[l]];
          if (key < 0) return false;
          cols.push_back(key);
          values.push_back(m.value[l]);
        }
        offsets.push_back(cols.size());
      }
    return true;
  }
  std::vector<double> pack(const std::vector<double>& v) const {
    std::vector<double> y(perm.size());
    for (size_t j = 0; j < perm.size(); ++j) y[j] = v[perm[j]];
    return y;
  }
  void unpack(const std::vector<double>& v, std::vector<double>& dst) const {
    dst.resize(perm.size());
    for (size_t j = 0; j < perm.size(); ++j) dst[perm[j]] = v[j];
  }
};
#ifdef __CUDACC__
#define TILE_HD __host__ __device__
#else
#define TILE_HD
#endif
template <int Fixed = 0>
struct View {
  int interior, paired;
  const int *offsets, *cols;
  const double *values, *diag;
  int count = Fixed;
  TILE_HD int tiles() const { return Fixed ? Fixed : count; }
  TILE_HD static int address(int key, int tile) {
    // Low bits 00,10,11 encode direct, paired, and shifted pairs.
    return (key >> 2) + ((tile + (key & 1)) >> ((key >> 1) & 1));
  }
  template <bool seam>
  TILE_HD void decode(int i, int& row, int& t, int& copies) const {
    const int T = tiles();
    if (!seam) {
      row = i / T;
      t = i % T;
      copies = 1;
      return;
    }
    int k = i - interior * T;
    if (k < paired * ((T + 1) / 2)) {
      row = interior + k / ((T + 1) / 2);
      t = 2 * (k % ((T + 1) / 2));
      copies = t + 1 < T ? 2 : 1;
    } else {
      k -= paired * ((T + 1) / 2);
      row = interior + paired + k / (T / 2 + 1);
      int v = k % (T / 2 + 1);
      t = v ? 2 * v - 1 : 0;
      copies = (v == 0 || t + 1 == T) ? 1 : 2;
    }
  }
  template <bool seam>
  TILE_HD double product(int i, const double* x) const {
    int row, t, copies;
    decode<seam>(i, row, t, copies);
    double sum = 0;
    const int start = offsets[row], end = offsets[row + 1];
    // Match the original linked-list order (last tile first).
    for (int b = t + copies - 1; b >= t; --b) {
#ifdef __CUDA_ARCH__
#pragma unroll 4
#endif
      for (int j = start; j < end; ++j)
        sum += values[j] * x[address(cols[j], b)];
    }
    return sum;
  }
  TILE_HD double diagonal(int i) const {
    if (i < interior * tiles()) return diag[i / tiles()];
    int row, t, copies;
    decode<true>(i, row, t, copies);
    return diag[row] * copies;
  }
};
#undef TILE_HD
}  // namespace tilepcg
