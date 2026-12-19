#ifndef G_NUMERICS_H
#define G_NUMERICS_H

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "Garfield/FundamentalConstants.hh"

namespace Garfield {

/// Collection of numerical routines.
namespace Numerics {

constexpr std::array<double, 2> GaussLegendreNodes2() {
  return {-0.577350269189625765, 0.577350269189625765};
}
constexpr std::array<double, 2> GaussLegendreWeights2() { return {1., 1.}; }
constexpr std::array<double, 3> GaussLegendreNodes3() {
  return {-0.774596669241483377, 0., 0.774596669241483377};
}
constexpr std::array<double, 3> GaussLegendreWeights3() {
  return {5. / 9., 8. / 9., 5. / 9.};
}
constexpr std::array<double, 4> GaussLegendreNodes4() {
  return {-0.861136311594052575, -0.339981043584856265, 0.339981043584856265,
          0.861136311594052575};
}
constexpr std::array<double, 4> GaussLegendreWeights4() {
  return {0.347854845137453857, 0.652145154862546143, 0.652145154862546143,
          0.347854845137453857};
}
constexpr std::array<double, 5> GaussLegendreNodes5() {
  return {-0.906179845938663993, -0.538469310105683091, 0.,
          0.538469310105683091, 0.906179845938663993};
}
constexpr std::array<double, 5> GaussLegendreWeights5() {
  return {0.236926885056189088, 0.478628670499366468, 128. / 225.,
          0.478628670499366468, 0.236926885056189088};
}
constexpr std::array<double, 6> GaussLegendreNodes6() {
  return {-0.932469514203152028, -0.661209386466264514, -0.238619186083196909,
          0.238619186083196909,  0.661209386466264514,  0.932469514203152028};
}
constexpr std::array<double, 6> GaussLegendreWeights6() {
  return {0.171324492379170345, 0.360761573048138608, 0.467913934572691047,
          0.467913934572691047, 0.360761573048138608, 0.171324492379170345};
}

/// Functions for performing numerical integration (quadrature).
/// Reimplemented from %QUADPACK.
///
/// R. Piessens, E. de Doncker-Kapenger, C. Ueberhuber, D. Kahaner,
/// %QUADPACK, a Subroutine Package for Automatic Integration,
/// Springer, 1983
namespace QUADPACK {

/// Estimates an integral over a semi-infinite or infinite interval.
/// Calculates an approximation to an integral
/// \f[ I = \int_{a}^{\infty} f\left(x\right) dx, \f]
/// or
/// \f[ I = \int_{-\infty}^{a} f\left(x\right) dx, \f]
/// or
/// \f[ I = \int_{-\infty}^{\infty} f\left(x\right) dx \f]
/// hopefully satisfying
/// \f[
///     \left| I - \mathrm{RESULT} \right| \leq
///     \max(\varepsilon_{\mathrm{abs}}, \varepsilon_{\mathrm{rel}}
///     \left|I\right|).
/// \f]
/// \param f function to be integrated.
/// \param bound value of the finite endpoint of the integration range (if any).
/// \param inf indicates the type of integration range.
///   -  1: (    bound, +Infinity)
///   - -1: (-Infinity,     bound)
///   -  2: (-Infinity, +Infinity)
/// \param epsabs requested absolute accuracy
/// \param epsrel requested relative accuracy
/// \param result the estimated value of the integral
/// \param abserr estimated error
/// \param status error flag
///   -   0: normal and reliable termination, requested accuracy
///           has been achieved.
///   - > 0: abnormal termination, estimates for result and error
///           are less reliable.
///     - 1: maximum number of subdivisions reached.
///     - 2: occurance of roundoff error prevents the requested
///          tolerance from being achieved. Error may be underestimated.
///     - 3: extremely bad integrand behaviour at some points of the
///          integration interval.
///     - 4: algorithm does not converge, roundoff error is detected in
///          the extrapolation table. It is assumed that the requested
///          tolerance cannot be achieved and that the returned result
///          is the best that can be obtained.
///     - 5: integral is probably divergent, or slowly convergent.
///     - 6: invalid input.
void qagi(std::function<double(double)> f, double bound, const int inf,
          const double epsabs, const double epsrel, double& result,
          double& abserr, std::size_t& status);

/// 15-point Gauss-Kronrod integration with (semi-)infinite integration range.
/// \param f function to be integrated.
/// \param bound finite bound of original integration range (0 if inf = 2).
/// \param inf indicates the type of integration range.
/// \param a lower limit for integration over subrange of (0, 1).
/// \param b upper limit for integration over subrange of (0, 1).
/// \param result approximation to the integral.
/// \param abserr estimate of the modulus of the absolute error.
/// \param resabs approximation to the integral over \f$\left|f\right|\f$.
/// \param resasc approximation to the integral of
///               \f$\left|f - I / (b-a)\right|\f$ over \f$(a,b)\f$.
void qk15i(std::function<double(double)> f, double bound, const int inf,
           const double a, const double b, double& result, double& abserr,
           double& resabs, double& resasc);

/// 15-point Gauss-Kronrod integration with finite integration range.
void qk15(std::function<double(double)> f, const double a, const double b,
          double& result, double& abserr, double& resabs, double& resasc);

}  // namespace QUADPACK

/// Linear algebra routines from CERNLIB.
namespace CERNLIB {

/// Replaces b by the solution x of Ax = b, after which A is undefined.
/// \param n order of the square matrix A.
/// \param a n by n matrix.
/// \param b right-hand side vector.
/// \returns 0: normal exit, -1: singular matrix.
int deqn(const int n, std::vector<std::vector<double> >& a,
         std::vector<double>& b);
/// Replaces b by the solution x of Ax = b, and replace A by its inverse.
int deqinv(const int n, std::vector<std::vector<double> >& a,
           std::vector<double>& b);

void dfact(const int n, std::vector<std::vector<double> >& a,
           std::vector<int>& ir, int& ifail, double& det, int& jfail);
void dfeqn(const int n, std::vector<std::vector<double> >& a,
           std::vector<int>& ir, std::vector<double>& b);
void dfinv(const int n, std::vector<std::vector<double> >& a,
           std::vector<int>& ir);
/// Replace square matrix A by its inverse.
int dinv(const int n, std::vector<std::vector<double> >& a);

void cfact(const int n, std::vector<std::vector<std::complex<double> > >& a,
           std::vector<int>& ir, int& ifail, std::complex<double>& det,
           int& jfail);
void cfinv(const int n, std::vector<std::vector<std::complex<double> > >& a,
           std::vector<int>& ir);

/// Replace square matrix A by its inverse.
int cinv(const int n, std::vector<std::vector<std::complex<double> > >& a);

void cfft(std::vector<std::complex<double> >& a, const int msign);
}  // namespace CERNLIB

/// Linear-algebra solvers with two interchangeable backends:
/// Eigen (if enabled at build time) and the built-in routines.
/// The semantics are backend-independent; results agree to solver
/// tolerance, only the speed differs.
namespace LinAlg {

/// Name of the active backend ("Eigen" or "built-in").
std::string Backend();

/// Solver for sparse symmetric positive-definite systems, as arising
/// from FEM discretisations. Compute prepares the matrix once;
/// Solve is called per right-hand side.
class SparseSPDSolver {
 public:
  SparseSPDSolver();
  ~SparseSPDSolver();
  SparseSPDSolver(const SparseSPDSolver&) = delete;
  SparseSPDSolver& operator=(const SparseSPDSolver&) = delete;

  /// Solution strategy of the Eigen backend: direct (sparse Cholesky,
  /// exact and fastest per right-hand side, but with a memory footprint
  /// that grows quickly for large 3D problems) or iterative (conjugate
  /// gradient with an incomplete-Cholesky preconditioner, memory-lean).
  /// In automatic mode (default), the direct solver is used up to a
  /// size limit. The built-in backend is always iterative (SSOR-CG).
  enum class Mode { Automatic = 0, Direct, Iterative };
  /// Select the solution strategy (Eigen backend).
  void SetMode(const Mode mode) { m_mode = mode; }

  /// Prepare the matrix, given in compressed-sparse-row format
  /// (with both triangles stored): factorisation (direct mode) or
  /// preconditioner setup (iterative mode).
  bool Compute(const size_t n, const std::vector<size_t>& rowStart,
               const std::vector<int>& cols, const std::vector<double>& vals);
  /// Prepare A = sum_t P_t^T K P_t without assembling the global CSR.
  /// K is one local CSR (both triangles). cells[t][k] is the zero-based
  /// global index of local node k, or -1 for an empty row and column.
  /// Each cell map must be injective on active nodes and their union
  /// must cover [0, n). Shared indices across cells couple the cells.
  /// A must be SPD. Always uses Jacobi-PCG, regardless of SetMode.
  /// Call SetUseCuda before setup to select the CUDA implementation.
  /// Inputs can be released after setup. Failure invalidates the solver.
  bool ComputeSharedCells(const size_t n, const std::vector<size_t>& rowStart,
                          const std::vector<int>& cols,
                          const std::vector<double>& vals,
                          const std::vector<std::vector<int>>& cells);
  /// Solve Ax = b: a pair of triangular solves (direct mode) or a
  /// preconditioned conjugate-gradient run (iterative mode).
  bool Solve(const std::vector<double>& b, std::vector<double>& x) const;

  /// Read diagnostics from the last successful CUDA solve.
  bool GetLastCudaSolveStats(unsigned int& iterations, double& residual) const;

  /// Size limit (number of unknowns) up to which the direct solver
  /// is used in automatic mode. The default (100k) suits 2D and
  /// stencil-like matrices; for 3D FEM matrices, where the fill-in
  /// of the factorisation grows much faster, a considerably lower
  /// limit is appropriate (see the calibration notes in Compute).
  void SetDirectSizeLimit(const size_t n) { m_nDirectMax = n; }

  /// Relative tolerance of the iterative solvers
  /// (the direct solver is exact to machine precision).
  void SetTolerance(const double eps) { m_tolerance = eps; }
  /// Max. number of iterations of the iterative solvers.
  void SetMaxIterations(const unsigned int n) { m_nMaxIterations = n; }
  /// Use the optional CUDA iterative solver (requires a CUDA build and GPU).
  void SetUseCuda(const bool on = true) { m_useCuda = on; }

 private:
  struct Impl;
  std::unique_ptr<Impl> m_impl;
  /// Solution strategy.
  Mode m_mode{Mode::Automatic};
  bool m_useCuda{false};
  size_t m_nDirectMax{100000};
  /// Relative tolerance of the conjugate-gradient solver.
  double m_tolerance{1.e-9};
  /// Max. number of conjugate-gradient iterations.
  unsigned int m_nMaxIterations{10000};
};

/// Replace b by the solution x of the dense system Ax = b
/// (the contents of A are destroyed).
/// Returns false if the matrix is singular.
bool SolveDense(std::vector<std::vector<double> >& a, std::vector<double>& b);

/// Replace the complex matrix by its inverse.
/// Returns false if the matrix is singular.
bool InvertComplex(std::vector<std::vector<std::complex<double> > >& a);

/// Dense LU decomposition with reusable factorisation
/// (factorise once, solve for many right-hand sides).
class DenseLU {
 public:
  DenseLU();
  ~DenseLU();
  DenseLU(const DenseLU&) = delete;
  DenseLU& operator=(const DenseLU&) = delete;

  /// Factorise the matrix. Returns false if it is singular.
  bool Compute(const std::vector<std::vector<double> >& a);
  /// Solve Ax = b using the factorisation.
  bool Solve(const std::vector<double>& b, std::vector<double>& x) const;
  /// Compute the inverse. Returns false if Compute has not been called.
  bool Invert(std::vector<std::vector<double> >& inv) const;

 private:
  struct Impl;
  std::unique_ptr<Impl> m_impl;
};

}  // namespace LinAlg

/// Mesh grading: interior points of the interval (a, b), with the step
/// size growing geometrically from ha at a and hb at b towards hmax.
std::vector<double> Subdivide(const double a, const double b, const double ha,
                              const double hb, const double hmax);

/// Legendre polynomials.
inline double Legendre(const std::size_t n, const double x) {
  if (std::abs(x) > 1.) return 0.;
  double p0 = 1.;
  double p1 = x;
  if (n == 0) return p0;
  if (n == 1) return p1;
  for (std::size_t k = 1; k < n; ++k) {
    p0 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1);
    std::swap(p0, p1);
  }
  return p1;
}

/// Modified Bessel functions.
/// Series expansions from Abramowitz and Stegun.
inline double BesselI0S(const double xx) {
  const double y = xx / 3.75;
  const double y2 = y * y;
  return 1. + 3.5156229 * y2 + 3.0899424 * y2 * y2 + 1.2067492 * pow(y2, 3) +
         0.2659732 * pow(y2, 4) + 0.0360768 * pow(y2, 5) +
         0.0045813 * pow(y2, 6);
}

inline double BesselI1S(const double xx) {
  const double y = xx / 3.75;
  const double y2 = y * y;
  return xx * (0.5 + 0.87890594 * y2 + 0.51498869 * y2 * y2 +
               0.15084934 * pow(y2, 3) + 0.02658733 * pow(y2, 4) +
               0.00301532 * pow(y2, 5) + 0.00032411 * pow(y2, 6));
}

inline double BesselK0S(const double xx) {
  const double y = xx / 2.;
  const double y2 = y * y;
  return -log(y) * BesselI0S(xx) - Gamma + 0.42278420 * y2 +
         0.23069756 * y2 * y2 + 0.03488590 * pow(y2, 3) +
         0.00262698 * pow(y2, 4) + 0.00010750 * pow(y2, 5) +
         0.00000740 * pow(y2, 6);
}

inline double BesselK0L(const double xx) {
  const double y = 2. / xx;
  return (exp(-xx) / sqrt(xx)) *
         (1.25331414 - 0.07832358 * y + 0.02189568 * y * y -
          0.01062446 * pow(y, 3) + 0.00587872 * pow(y, 4) -
          0.00251540 * pow(y, 5) + 0.00053208 * pow(y, 6));
}

inline double BesselK1S(const double xx) {
  const double y = xx / 2.;
  const double y2 = y * y;
  return log(y) * BesselI1S(xx) +
         (1. / xx) * (1. + 0.15443144 * y2 - 0.67278579 * y2 * y2 -
                      0.18156897 * pow(y2, 3) - 0.01919402 * pow(y2, 4) -
                      0.00110404 * pow(y2, 5) - 0.00004686 * pow(y2, 6));
}

inline double BesselK1L(const double xx) {
  const double y = 2. / xx;
  return (exp(-xx) / sqrt(xx)) *
         (1.25331414 + 0.23498619 * y - 0.03655620 * y * y +
          0.01504268 * pow(y, 3) - 0.00780353 * pow(y, 4) +
          0.00325614 * pow(y, 5) - 0.00068245 * pow(y, 6));
}

/// C++ version of DIVDIF (CERN program library E105) which performs
/// tabular interpolation using symmetrically placed argument points.
double Divdif(const std::vector<double>& f, const std::vector<double>& a,
              int nn, double x, int mm);

double LinearInterpolation(const std::vector<double>& ytab,
                           const std::vector<double>& xtab, const double x);

/// Interpolation of order 1 and 2 in an irregular rectangular
/// two-dimensional grid.
bool Boxin2(const std::vector<std::vector<double> >& value,
            const std::vector<double>& xAxis, const std::vector<double>& yAxis,
            const int nx, const int ny, const double xx, const double yy,
            double& f, const int iOrder);
/// Interpolation of order 1 and 2 in an irregular rectangular
/// three-dimensional grid.
bool Boxin3(const std::vector<std::vector<std::vector<double> > >& value,
            const std::vector<double>& xAxis, const std::vector<double>& yAxis,
            const std::vector<double>& zAxis, const int nx, const int ny,
            const int nz, const double xx, const double yy, const double zz,
            double& f, const int iOrder);

/// Least-squares minimisation.
bool LeastSquaresFit(
    std::function<double(double, const std::vector<double>&)> f,
    std::vector<double>& par, std::vector<double>& epar,
    const std::vector<double>& x, const std::vector<double>& y,
    const std::vector<double>& ey, const std::size_t nMaxIter,
    const double diff, double& chi2, const double eps, const bool debug,
    const bool verbose);

}  // namespace Numerics
}  // namespace Garfield

#endif
