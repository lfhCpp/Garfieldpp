// Numerical routines: quadrature, interpolation, special functions and the
// linear-algebra kernels taken over from CERNLIB.
//
// Almost everything here has an exact reference: a Gauss rule integrates a
// polynomial of the right degree exactly, an interpolation of order n
// reproduces a polynomial of degree n, the Bessel functions satisfy the
// Wronskian identity, and an inverse multiplied by its matrix is the
// identity. Where the routine is an approximation (the polynomial
// expansions of the Bessel functions), it is compared with tabulated
// values, to the accuracy quoted for the expansion.

#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <vector>

#include "Assert.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/Numerics.hh"

using namespace Garfield;

namespace {

/// Check a graded subdivision of the interval (a, b).
void TestSubdivision(const double a, const double b, const double ha,
                     const double hb, const double hmax) {
  const auto points = Numerics::Subdivide(a, b, ha, hb, hmax);
  // Assemble the full sequence of grid lines.
  std::vector<double> lines = {a};
  lines.insert(lines.end(), points.begin(), points.end());
  lines.push_back(b);
  const size_t n = lines.size();
  double stepMax = 0.;
  for (size_t i = 0; i + 1 < n; ++i) {
    const double step = lines[i + 1] - lines[i];
    // The grid lines must be strictly increasing.
    if (!EXPECT_GT(step, 0.)) return;
    stepMax = std::max(stepMax, step);
  }
  // The steps are rescaled to fill the interval exactly; allow for
  // the scale factor (bounded by the growth rate) plus roundoff.
  constexpr double growth = 1.5;
  constexpr double slack = 1. + 1.e-9;
  EXPECT_LE(stepMax, growth * hmax * slack);
  // First and last step must not exceed the requested edge grading
  // (again up to the rescaling allowance).
  EXPECT_LE(lines[1] - lines[0], growth * ha * slack);
  EXPECT_LE(lines[n - 1] - lines[n - 2], growth * hb * slack);
}

/// A Gauss-Legendre rule with n nodes integrates polynomials up to degree
/// 2n - 1 exactly.
template <std::size_t N>
void CheckGaussRule(const std::array<double, N>& nodes,
                    const std::array<double, N>& weights) {
  // The weights add up to the length of the interval.
  double sum = 0.;
  for (const double w : weights) sum += w;
  EXPECT_NEAR(sum, 2., 1.e-12);
  for (std::size_t k = 0; k <= 2 * N - 1; ++k) {
    double integral = 0.;
    for (std::size_t i = 0; i < N; ++i) {
      integral += weights[i] * std::pow(nodes[i], k);
    }
    // Integral of x^k over (-1, 1).
    const double exact = (k % 2 == 0) ? 2. / (k + 1.) : 0.;
    EXPECT_NEAR(integral, exact, 1.e-12);
  }
}

void TestGaussLegendre() {
  CheckGaussRule(Numerics::GaussLegendreNodes2(),
                 Numerics::GaussLegendreWeights2());
  CheckGaussRule(Numerics::GaussLegendreNodes3(),
                 Numerics::GaussLegendreWeights3());
  CheckGaussRule(Numerics::GaussLegendreNodes4(),
                 Numerics::GaussLegendreWeights4());
  CheckGaussRule(Numerics::GaussLegendreNodes5(),
                 Numerics::GaussLegendreWeights5());
  CheckGaussRule(Numerics::GaussLegendreNodes6(),
                 Numerics::GaussLegendreWeights6());
}

/// Legendre polynomials: closed forms, values at the end points of the
/// interval, and orthogonality.
void TestLegendre() {
  for (const double x : {-0.9, -0.3, 0., 0.25, 0.8}) {
    EXPECT_NEAR(Numerics::Legendre(0, x), 1., 1.e-12);
    EXPECT_NEAR(Numerics::Legendre(1, x), x, 1.e-12);
    EXPECT_NEAR(Numerics::Legendre(2, x), 0.5 * (3. * x * x - 1.), 1.e-12);
    EXPECT_NEAR(Numerics::Legendre(3, x), 0.5 * (5. * x * x * x - 3. * x),
                1.e-12);
    EXPECT_NEAR(Numerics::Legendre(4, x),
                0.125 * (35. * pow(x, 4) - 30. * x * x + 3.), 1.e-12);
  }
  for (std::size_t n = 0; n < 6; ++n) {
    EXPECT_NEAR(Numerics::Legendre(n, 1.), 1., 1.e-12);
    EXPECT_NEAR(Numerics::Legendre(n, -1.), n % 2 == 0 ? 1. : -1., 1.e-12);
    // Outside the interval the polynomials are not evaluated.
    EXPECT_NEAR(Numerics::Legendre(n, 1.5), 0., 1.e-12);
    EXPECT_NEAR(Numerics::Legendre(n, -1.5), 0., 1.e-12);
  }
  // Orthogonality, integrated with a Gauss rule that is exact for the
  // degree in question.
  const auto nodes = Numerics::GaussLegendreNodes6();
  const auto weights = Numerics::GaussLegendreWeights6();
  for (std::size_t m = 0; m < 6; ++m) {
    for (std::size_t n = m; n < 6; ++n) {
      if (m + n > 11) continue;
      double integral = 0.;
      for (std::size_t i = 0; i < nodes.size(); ++i) {
        integral += weights[i] * Numerics::Legendre(m, nodes[i]) *
                    Numerics::Legendre(n, nodes[i]);
      }
      const double exact = m == n ? 2. / (2. * n + 1.) : 0.;
      EXPECT_NEAR(integral, exact, 1.e-12);
    }
  }
}

/// Modified Bessel functions. The polynomial expansions are compared with
/// tabulated values, to the accuracy Abramowitz and Stegun quote for them,
/// and with the Wronskian identity I0(x) K1(x) + I1(x) K0(x) = 1 / x.
void TestBessel() {
  // Abramowitz and Stegun, table 9.8.
  EXPECT_NEAR(Numerics::BesselI0S(1.), 1.2660658777520084, 2.e-7);
  EXPECT_NEAR(Numerics::BesselI0S(2.), 2.2795853023360673, 2.e-7);
  EXPECT_NEAR(Numerics::BesselI0S(3.), 4.8807925858650700, 2.e-6);
  EXPECT_NEAR(Numerics::BesselI1S(1.), 0.5651591039924850, 1.e-7);
  EXPECT_NEAR(Numerics::BesselI1S(2.), 1.5906368546373291, 1.e-7);
  EXPECT_NEAR(Numerics::BesselI1S(3.), 3.9533702174026093, 1.e-6);
  // The small-argument expansions of K0 and K1 are valid up to x = 2.
  EXPECT_NEAR(Numerics::BesselK0S(1.), 0.4210244382407083, 1.e-7);
  EXPECT_NEAR(Numerics::BesselK0S(2.), 0.1138938727495334, 1.e-7);
  EXPECT_NEAR(Numerics::BesselK1S(1.), 0.6019072301972346, 1.e-7);
  EXPECT_NEAR(Numerics::BesselK1S(2.), 0.1398658818165224, 1.e-7);
  // The large-argument expansions from x = 2 on.
  EXPECT_NEAR(Numerics::BesselK0L(2.), 0.1138938727495334, 1.e-7);
  EXPECT_NEAR(Numerics::BesselK0L(5.), 0.0036910983340425, 1.e-9);
  EXPECT_NEAR(Numerics::BesselK1L(2.), 0.1398658818165224, 1.e-7);
  EXPECT_NEAR(Numerics::BesselK1L(5.), 0.0040446134454522, 1.e-9);
  // Wronskian identity.
  for (const double x : {0.5, 1., 1.5, 2.}) {
    const double w = Numerics::BesselI0S(x) * Numerics::BesselK1S(x) +
                     Numerics::BesselI1S(x) * Numerics::BesselK0S(x);
    EXPECT_NEAR(w, 1. / x, 1.e-6);
  }
}

/// Tabular interpolation: an interpolation of order m reproduces a
/// polynomial of degree m exactly.
void TestDivdif() {
  auto poly = [](const double x) {
    return 2. - 0.5 * x + 0.25 * x * x - 0.125 * x * x * x;
  };
  constexpr int n = 8;
  std::vector<double> xtab(n, 0.), ytab(n, 0.);
  for (int i = 0; i < n; ++i) {
    // An irregular grid, to make sure the spacing is not assumed uniform.
    xtab[i] = i + 0.1 * i * i;
    ytab[i] = poly(xtab[i]);
  }
  for (const double x : {0.3, 1.7, 4.2, 9.5}) {
    EXPECT_NEAR(Numerics::Divdif(ytab, xtab, n, x, 3), poly(x), 1.e-9);
  }
  // At the end points of the table, the tabulated values are returned.
  EXPECT_NEAR(Numerics::Divdif(ytab, xtab, n, xtab[0], 3), ytab[0], 1.e-12);
  EXPECT_NEAR(Numerics::Divdif(ytab, xtab, n, xtab[n - 1], 3), ytab[n - 1],
              1.e-12);
  // First order is linear interpolation between the neighbouring points.
  const double x = 0.5 * (xtab[2] + xtab[3]);
  EXPECT_NEAR(Numerics::Divdif(ytab, xtab, n, x, 1),
              0.5 * (ytab[2] + ytab[3]), 1.e-12);
  // A table in decreasing order gives the same answer.
  std::vector<double> xrev(xtab.rbegin(), xtab.rend());
  std::vector<double> yrev(ytab.rbegin(), ytab.rend());
  EXPECT_NEAR(Numerics::Divdif(yrev, xrev, n, 4.2, 3), poly(4.2), 1.e-9);
  // Invalid arguments are refused.
  EXPECT_NEAR(Numerics::Divdif(ytab, xtab, 1, 1., 3), 0., 1.e-12);
  EXPECT_NEAR(Numerics::Divdif(ytab, xtab, n, 1., 0), 0., 1.e-12);
}

/// Linear interpolation between tabulated values, with the table clamped
/// outside its range.
void TestLinearInterpolation() {
  const std::vector<double> xtab = {0., 1., 3., 4.5, 7.};
  std::vector<double> ytab(xtab.size(), 0.);
  auto line = [](const double x) { return 3. - 2. * x; };
  for (std::size_t i = 0; i < xtab.size(); ++i) ytab[i] = line(xtab[i]);
  for (const double x : {0.5, 1., 2.4, 4.5, 6.9}) {
    EXPECT_NEAR(Numerics::LinearInterpolation(ytab, xtab, x), line(x), 1.e-12);
  }
  // Beyond the last point, the last value is returned.
  EXPECT_NEAR(Numerics::LinearInterpolation(ytab, xtab, 10.), ytab.back(),
              1.e-12);
}

/// Interpolation on a rectangular grid: first order is exact for a
/// multilinear function, second order for a quadratic one.
void TestBoxin() {
  const std::vector<double> xAxis = {0., 0.5, 1.5, 3.};
  const std::vector<double> yAxis = {-1., 0., 0.75, 2.};
  const std::vector<double> zAxis = {0., 1., 2.5};
  const int nx = xAxis.size();
  const int ny = yAxis.size();
  const int nz = zAxis.size();

  auto bilinear = [](const double x, const double y) {
    return 1. + 2. * x - 3. * y + 4. * x * y;
  };
  auto quadratic = [](const double x, const double y) {
    return 1. + 2. * x * x - 3. * y * y + 4. * x * y;
  };
  std::vector<std::vector<double> > v1(nx, std::vector<double>(ny, 0.));
  std::vector<std::vector<double> > v2 = v1;
  for (int i = 0; i < nx; ++i) {
    for (int j = 0; j < ny; ++j) {
      v1[i][j] = bilinear(xAxis[i], yAxis[j]);
      v2[i][j] = quadratic(xAxis[i], yAxis[j]);
    }
  }
  double f = 0.;
  for (const double x : {0.2, 1.1, 2.7}) {
    for (const double y : {-0.6, 0.3, 1.8}) {
      if (EXPECT_TRUE(Numerics::Boxin2(v1, xAxis, yAxis, nx, ny, x, y, f, 1))) {
        EXPECT_NEAR(f, bilinear(x, y), 1.e-10);
      }
      if (EXPECT_TRUE(Numerics::Boxin2(v2, xAxis, yAxis, nx, ny, x, y, f, 2))) {
        EXPECT_NEAR(f, quadratic(x, y), 1.e-10);
      }
    }
  }
  // Outside the grid, and with an order that is not supported.
  EXPECT_FALSE(Numerics::Boxin2(v1, xAxis, yAxis, nx, ny, 5., 0., f, 1));
  EXPECT_FALSE(Numerics::Boxin2(v1, xAxis, yAxis, nx, ny, 0.2, -5., f, 1));
  EXPECT_FALSE(Numerics::Boxin2(v1, xAxis, yAxis, nx, ny, 0.2, 0., f, 3));

  // The same in three dimensions.
  auto trilinear = [](const double x, const double y, const double z) {
    return 1. + 2. * x - 3. * y + 0.5 * z + 4. * x * y - 2. * y * z;
  };
  std::vector<std::vector<std::vector<double> > > v3(
      nx, std::vector<std::vector<double> >(ny, std::vector<double>(nz, 0.)));
  for (int i = 0; i < nx; ++i) {
    for (int j = 0; j < ny; ++j) {
      for (int k = 0; k < nz; ++k) {
        v3[i][j][k] = trilinear(xAxis[i], yAxis[j], zAxis[k]);
      }
    }
  }
  for (const double x : {0.2, 2.7}) {
    for (const double y : {-0.6, 1.8}) {
      for (const double z : {0.4, 2.1}) {
        if (EXPECT_TRUE(Numerics::Boxin3(v3, xAxis, yAxis, zAxis, nx, ny, nz,
                                         x, y, z, f, 1))) {
          EXPECT_NEAR(f, trilinear(x, y, z), 1.e-10);
        }
      }
    }
  }
  // Out of the grid, Boxin3 does NOT refuse: it clamps the point to the
  // edge and interpolates there, unlike Boxin2, which returns false. This
  // is what makes an off-table query on a magnetic-field table return the
  // value at the edge without any warning (Medium::Interpolate uses Boxin3
  // for the two-dimensional tables, and the extrapolation settings that the
  // one-dimensional path honours do not apply). Pinned here as it stands;
  // changing it would change what those tables return.
  double fInside = 0.;
  EXPECT_TRUE(Numerics::Boxin3(v3, xAxis, yAxis, zAxis, nx, ny, nz, 0.2, 0.,
                               zAxis.back(), fInside, 1));
  double fOutside = 0.;
  EXPECT_TRUE(Numerics::Boxin3(v3, xAxis, yAxis, zAxis, nx, ny, nz, 0.2, 0.,
                               10., fOutside, 1));
  EXPECT_NEAR(fOutside, fInside, 1.e-10);
}

/// Integration over an infinite or semi-infinite interval.
void TestQuadpack() {
  double result = 0., err = 0.;
  std::size_t status = 0;
  // Gaussian over the whole real axis.
  Numerics::QUADPACK::qagi([](const double x) { return exp(-x * x); }, 0., 2,
                           1.e-12, 1.e-10, result, err, status);
  EXPECT_EQUAL(status, std::size_t(0));
  EXPECT_NEAR(result, sqrt(Pi), 1.e-9);
  // Lorentzian over the whole real axis.
  Numerics::QUADPACK::qagi(
      [](const double x) { return 1. / (1. + x * x); }, 0., 2, 1.e-12, 1.e-10,
      result, err, status);
  EXPECT_EQUAL(status, std::size_t(0));
  EXPECT_NEAR(result, Pi, 1.e-8);
  // Exponential over the positive half axis, starting away from zero.
  Numerics::QUADPACK::qagi([](const double x) { return exp(-x); }, 1., 1,
                           1.e-12, 1.e-10, result, err, status);
  EXPECT_EQUAL(status, std::size_t(0));
  EXPECT_NEAR(result, exp(-1.), 1.e-10);
  // ... and the mirrored version.
  Numerics::QUADPACK::qagi([](const double x) { return exp(x); }, -1., -1,
                           1.e-12, 1.e-10, result, err, status);
  EXPECT_EQUAL(status, std::size_t(0));
  EXPECT_NEAR(result, exp(-1.), 1.e-10);

  // The 15-point Gauss-Kronrod rule is exact for polynomials of low degree.
  double resabs = 0., resasc = 0.;
  Numerics::QUADPACK::qk15([](const double x) { return x * x * x - 2. * x; },
                           -1., 2., result, err, resabs, resasc);
  EXPECT_NEAR(result, 0.25 * (16. - 1.) - (4. - 1.), 1.e-12);
}

/// The linear-algebra kernels taken over from CERNLIB.
void TestCernlib() {
  // Solve a small system with a known solution.
  const std::vector<std::vector<double> > a0 = {
      {4., 1., 0.5}, {1., 3., 1.}, {0.5, 1., 2.}};
  const std::vector<double> xTrue = {1., -2., 3.};
  std::vector<double> b(3, 0.);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) b[i] += a0[i][j] * xTrue[j];
  }
  auto a = a0;
  auto rhs = b;
  EXPECT_EQUAL(Numerics::CERNLIB::deqn(3, a, rhs), 0);
  for (int i = 0; i < 3; ++i) EXPECT_NEAR(rhs[i], xTrue[i], 1.e-10);

  // Invert the matrix and check that A * A^-1 is the identity.
  auto inv = a0;
  EXPECT_EQUAL(Numerics::CERNLIB::dinv(3, inv), 0);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      double sum = 0.;
      for (int k = 0; k < 3; ++k) sum += a0[i][k] * inv[k][j];
      EXPECT_NEAR(sum, i == j ? 1. : 0., 1.e-10);
    }
  }
  // A singular matrix is reported.
  std::vector<std::vector<double> > singular = {{1., 2.}, {2., 4.}};
  EXPECT_TRUE(Numerics::CERNLIB::dinv(2, singular) != 0);

  // The same for a complex matrix.
  using Complex = std::complex<double>;
  const std::vector<std::vector<Complex> > c0 = {
      {Complex(2., 1.), Complex(0., -1.)}, {Complex(1., 0.), Complex(3., 2.)}};
  auto c = c0;
  EXPECT_EQUAL(Numerics::CERNLIB::cinv(2, c), 0);
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 2; ++j) {
      Complex sum(0., 0.);
      for (int k = 0; k < 2; ++k) sum += c0[i][k] * c[k][j];
      EXPECT_NEAR(sum.real(), i == j ? 1. : 0., 1.e-10);
      EXPECT_NEAR(sum.imag(), 0., 1.e-10);
    }
  }
}

/// Fast Fourier transform (CERNLIB convention: the transform is not
/// normalised, and the size is given as a power of two).
void TestFft() {
  using Complex = std::complex<double>;
  constexpr int m = 4;
  constexpr int n = 1 << m;

  // The transform of a delta at the origin is flat.
  std::vector<Complex> a(n, Complex(0., 0.));
  a[0] = Complex(1., 0.);
  Numerics::CERNLIB::cfft(a, m);
  for (int i = 0; i < n; ++i) {
    EXPECT_NEAR(a[i].real(), 1., 1.e-12);
    EXPECT_NEAR(a[i].imag(), 0., 1.e-12);
  }

  // A real cosine has two lines, of half the amplitude each. Which of the
  // two bins is which depends on the sign convention, so this check does
  // not depend on it.
  constexpr int k0 = 3;
  std::vector<Complex> c(n);
  for (int i = 0; i < n; ++i) {
    c[i] = Complex(cos(TwoPi * k0 * i / n), 0.);
  }
  Numerics::CERNLIB::cfft(c, m);
  for (int i = 0; i < n; ++i) {
    const double expected = (i == k0 || i == n - k0) ? 0.5 * n : 0.;
    EXPECT_NEAR(std::abs(c[i]), expected, 1.e-9);
  }

  // A single Fourier mode has a single line. A positive msign is the
  // transform with the positive exponent, exp(+2 pi i k j / n), so a mode
  // with the positive exponent shows up in bin n - k0.
  std::vector<Complex> b(n);
  for (int i = 0; i < n; ++i) {
    const double phi = TwoPi * k0 * i / n;
    b[i] = Complex(cos(phi), sin(phi));
  }
  auto b0 = b;
  Numerics::CERNLIB::cfft(b, m);
  for (int i = 0; i < n; ++i) {
    EXPECT_NEAR(std::abs(b[i]), i == n - k0 ? n : 0., 1.e-9);
  }

  // Transforming forwards and then backwards multiplies by the number of
  // points.
  Numerics::CERNLIB::cfft(b, -m);
  for (int i = 0; i < n; ++i) {
    EXPECT_NEAR(b[i].real(), n * b0[i].real(), 1.e-9);
    EXPECT_NEAR(b[i].imag(), n * b0[i].imag(), 1.e-9);
  }
}

}  // namespace

int main() {
  // Typical graded intervals.
  TestSubdivision(0., 1., 0.01, 0.01, 0.1);
  TestSubdivision(-2., 3., 0.001, 0.05, 0.5);
  TestSubdivision(0., 150.e-4, 0.5e-4, 10.e-4, 30.e-4);
  // Uniform (ha = hb = hmax).
  TestSubdivision(0., 1., 0.1, 0.1, 0.1);
  // An interval too short to subdivide must yield no interior points.
  EXPECT_TRUE(Numerics::Subdivide(0., 0.05, 0.1, 0.1, 0.1).empty());

  TestGaussLegendre();
  TestLegendre();
  TestBessel();
  TestDivdif();
  TestLinearInterpolation();
  TestBoxin();
  TestQuadpack();
  TestCernlib();
  TestFft();
  return TEST_SUMMARY("Numerics.test");
}
