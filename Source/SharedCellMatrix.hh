#ifndef G_SHARED_CELL_MATRIX_H
#define G_SHARED_CELL_MATRIX_H

#include <climits>
#include <cmath>
#include <cstddef>
#include <vector>

namespace Garfield {
namespace Numerics {
namespace LinAlg {

// A = sum_t P_t^T K P_t. Each global row has one writer, even at seams.
// head/next link all copies of a global node in the flattened cell maps.
struct SharedCellView {
  int width;
  const int *offset, *column, *ids, *head, *next;
  const double* value;

#ifdef __CUDACC__
  __host__ __device__
#endif
  double Row(const int i, const double* x) const {
    double sum = 0.;
    for (int pos = head[i]; pos >= 0; pos = next[pos]) {
      const int local = pos % width;
      const int base = pos - local;
      for (int j = offset[local]; j < offset[local + 1]; ++j) {
        sum += value[j] * x[ids[base + column[j]]];
      }
    }
    return sum;
  }
};

struct SharedCellMatrix {
  int width = 0;
  std::vector<int> offset, column, ids, head, next;
  std::vector<double> value, diagonal;

  bool Build(const size_t n, const std::vector<size_t>& r,
             const std::vector<int>& c, const std::vector<double>& a,
             const std::vector<std::vector<int>>& cells) {
    if (!n || cells.empty() || r.size() < 2 ||
        r.size() - 1 > INT_MAX / cells.size() ||
        n > (r.size() - 1) * cells.size() || r.front() != 0 ||
        r.back() != a.size() || a.size() != c.size() || c.size() > INT_MAX)
      return false;
    width = static_cast<int>(r.size() - 1);
    std::vector<double> localDiag(width, 0.);
    for (int k = 0; k < width; ++k) {
      if (r[k] > r[k + 1] || r[k + 1] > c.size()) return false;
      for (size_t j = r[k]; j < r[k + 1]; ++j) {
        const int l = c[j];
        if (l < 0 || l >= width || r[l] >= r[l + 1] || !std::isfinite(a[j]))
          return false;
        if (l == k) localDiag[k] += a[j];
      }
    }
    head.assign(n, -1);
    diagonal.assign(n, 0.);
    ids.reserve(cells.size() * width);
    next.reserve(cells.size() * width);
    for (const auto& cell : cells) {
      if (cell.size() != size_t(width)) return false;
      const int base = static_cast<int>(ids.size());
      for (int k = 0; k < width; ++k) {
        const int i = cell[k];
        if (i < -1 || i >= int(n) || ((i >= 0) != (r[k] < r[k + 1])))
          return false;
        ids.push_back(i);
        next.push_back(i < 0 ? -1 : head[i]);
        if (i < 0) continue;
        // Distinct active nodes in one cell must have distinct global IDs.
        if (head[i] >= base) return false;
        head[i] = base + k;
        diagonal[i] += localDiag[k];
      }
    }
    for (const double d : diagonal)
      if (!(d > 0.) || !std::isfinite(d)) return false;
    offset.assign(r.begin(), r.end());
    column = c;
    value = a;
    return true;
  }

  void Multiply(const std::vector<double>& x, std::vector<double>& y) const {
    const SharedCellView op{width, offset.data(), column.data(), ids.data(),
                            head.data(), next.data(), value.data()};
    for (size_t i = 0; i < head.size(); ++i)
      y[i] = op.Row(static_cast<int>(i), x.data());
  }

  void Precondition(const std::vector<double>& r, std::vector<double>& z) const {
    for (size_t i = 0; i < r.size(); ++i) z[i] = r[i] / diagonal[i];
  }
};

}  // namespace LinAlg
}  // namespace Numerics
}  // namespace Garfield
#endif
