#ifndef G_CUDASPARSEPCG_H
#define G_CUDASPARSEPCG_H

#include <cstddef>
#include <memory>
#include <vector>

namespace Garfield {
namespace Numerics {
namespace LinAlg {

struct SharedCellMatrix;

/// GPU conjugate-gradient solver for a CSR SPD matrix with Jacobi
/// preconditioning or optional additive AMG for packed mirror cells.
/// The matrix and work vectors remain on the device
/// between right-hand-side solves.
class CudaSparsePcg {
 public:
  CudaSparsePcg();
  ~CudaSparsePcg();
  CudaSparsePcg(const CudaSparsePcg&) = delete;
  CudaSparsePcg& operator=(const CudaSparsePcg&) = delete;

  bool Compute(const size_t n, const std::vector<size_t>& rowStart,
               const std::vector<int>& cols,
               const std::vector<double>& vals);
  bool ComputeSharedCells(const SharedCellMatrix& matrix);
  bool Solve(const std::vector<double>& b, std::vector<double>& x,
             const double tolerance, const unsigned int maxIterations,
             unsigned int& iterations, double& relativeResidual) const;

 private:
  struct Impl;
  std::unique_ptr<Impl> m_impl;
};

}  // namespace LinAlg
}  // namespace Numerics
}  // namespace Garfield

#endif
