#pragma once
#include <numeric>
#include <utility>

#include "Layout.hh"

namespace tilepcg {
// Local CSR operators are shared by every mirror copy. Interpolation never
// crosses seam classes, so the restriction on global unknowns is exactly P^T.
struct Sparse {
  std::vector<int> offset{0}, col;
  std::vector<double> val;
  int size() const { return int(offset.size()) - 1; }
  void add(int j, double x) {
    if (col.size() >= size_t(INT_MAX))
      throw std::length_error("transfer too large");
    col.push_back(j);
    val.push_back(x);
  }
  void end() { offset.push_back(int(col.size())); }
  Sparse transpose(int n) const {
    Sparse r;
    r.offset.resize(n + 1);
    for (int j : col) ++r.offset[j + 1];
    std::partial_sum(r.offset.begin(), r.offset.end(), r.offset.begin());
    auto next = r.offset;
    r.col.resize(col.size());
    r.val.resize(col.size());
    for (int i = 0; i < size(); ++i)
      for (int j = offset[i]; j < offset[i + 1]; ++j) {
        int k = next[col[j]]++;
        r.col[k] = i;
        r.val[k] = val[j];
      }
    return r;
  }
};
struct Shape {
  int tiles, interior, paired, outer;
  int width() const { return interior + paired + outer; }
  int stride(int kind) const {
    return kind == 0 ? tiles : kind == 1 ? (tiles + 1) / 2 : tiles / 2 + 1;
  }
  int size() const {
    return interior * tiles + paired * stride(1) + outer * stride(2);
  }
  int kind(int i) const {
    return i < interior ? 0 : i < interior + paired ? 1 : 2;
  }
  int local(int global) const {
    if (global < interior * tiles) return global / tiles;
    global -= interior * tiles;
    if (global < paired * stride(1)) return interior + global / stride(1);
    return interior + paired + (global - paired * stride(1)) / stride(2);
  }
};
struct Transfer {
  Shape fine, coarse;
  Sparse p, r;
  std::vector<double> diagonal;
};
struct Hierarchy {
  std::vector<Transfer> levels;
  static Sparse galerkin(const Sparse& a, const Sparse& p, const Sparse& r) {
    // Accumulate one row of P^T A P at a time.
    Sparse c;
    std::vector<int> stamp(r.size(), -1), touched;
    std::vector<double> sum(r.size());
    for (int i = 0; i < r.size(); i++) {
      touched.clear();
      for (int k = r.offset[i]; k < r.offset[i + 1]; k++) {
        int u = r.col[k];
        for (int j = a.offset[u]; j < a.offset[u + 1]; j++) {
          int v = a.col[j];
          double scale = r.val[k] * a.val[j];
          for (int z = p.offset[v]; z < p.offset[v + 1]; z++) {
            int t = p.col[z];
            if (stamp[t] != i) {
              stamp[t] = i;
              touched.push_back(t);
              sum[t] = 0.;
            }
            sum[t] += scale * p.val[z];
          }
        }
      }
      for (int t : touched)
        if (sum[t] != 0.) c.add(t, sum[t]);
      c.end();
    }
    return c;
  }
  static bool coarsen(const Sparse& a, Transfer& tr) {
    const Shape s = tr.fine;
    const int n = s.width();
    std::vector<int> seeds(n, -1);
    int sizes[3] = {}, m = 0;
    // Greedy seed selection using strong negative couplings.
    // Use only neighbours belonging to the same seam class.
    std::vector<double> threshold(n);
    for (int i = 0; i < n; i++) {
      for (int j = a.offset[i]; j < a.offset[i + 1]; j++)
        if (s.kind(i) == s.kind(a.col[j]))
          threshold[i] = std::max(threshold[i], -a.val[j]);
      threshold[i] *= .18;
      bool covered = false;
      for (int j = a.offset[i]; j < a.offset[i + 1]; j++)
        if (seeds[a.col[j]] >= 0 && s.kind(i) == s.kind(a.col[j]) &&
            -a.val[j] > threshold[i]) {
          covered = true;
          break;
        }
      if (!covered) {
        seeds[i] = m++;
        sizes[s.kind(i)]++;
      }
    }
    if (m == 0 || m > .80 * n) return false;
    tr.coarse = {s.tiles, sizes[0], sizes[1], sizes[2]};
    for (int i = 0; i < n; i++) {
      if (seeds[i] >= 0)
        tr.p.add(seeds[i], 1.);
      else {
        int id[3] = {};
        double w[3] = {};
        for (int j = a.offset[i]; j < a.offset[i + 1]; j++) {
          int k = a.col[j];
          double x = -a.val[j];
          if (s.kind(i) != s.kind(k) || seeds[k] < 0 || x <= threshold[i])
            continue;
          int v = seeds[k];
          for (int z = 0; z < 3; z++)
            if (x > w[z]) {
              std::swap(x, w[z]);
              std::swap(v, id[z]);
            }
        }
        double total = w[0] + w[1] + w[2];
        if (!(total > 0.)) return false;
        for (int z = 0; z < 3; z++)
          if (w[z] > 0) tr.p.add(id[z], w[z] / total);
      }
      tr.p.end();
    }
    tr.r = tr.p.transpose(m);
    return true;
  }
  bool build(const Layout<>& l) {
    Shape s{l.count, l.interior, l.paired, l.outer};
    Sparse a;
    a.offset = l.offsets;
    a.val = l.values;
    a.col.reserve(l.cols.size());
    for (int key : l.cols) a.col.push_back(s.local(key >> 2));
    while (s.width() > 4 && levels.size() < 12) {
      Transfer tr;
      tr.fine = s;
      if (!coarsen(a, tr)) break;
      s = tr.coarse;
      a = galerkin(a, tr.p, tr.r);
      tr.diagonal.resize(s.width());
      for (int i = 0; i < s.width(); i++) {
        for (int j = a.offset[i]; j < a.offset[i + 1]; j++)
          if (a.col[j] == i) tr.diagonal[i] = a.val[j];
        if (!(tr.diagonal[i] > 0.) || !std::isfinite(tr.diagonal[i]))
          return false;
      }
      levels.push_back(std::move(tr));
    }
    return !levels.empty();
  }
};
}  // namespace tilepcg
