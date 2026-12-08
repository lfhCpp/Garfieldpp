#include <cmath>
#include <iostream>
#include <string>

#include "Garfield/ComponentPoisson2d.hh"
#include "Assert.hh"
#include "Garfield/ComponentPoisson3d.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/MediumPlastic.hh"
#include "Garfield/MediumSilicon.hh"

using namespace Garfield;

namespace {

constexpr double d = 0.1;    // Gap [cm].
constexpr double vb = 100.;  // Bias [V].

/// Parallel-plate capacitor: the linear solution is reproduced exactly
/// by both element orders.
void TestParallelPlate(Medium* gas, const unsigned int order) {
  ComponentPoisson3d cmp;
  cmp.AddRegion(0., 0., 0., d, d, d, gas);
  cmp.AddElectrode(0., 0., 0., d, d, 0., 0., "bottom");
  cmp.AddElectrode(0., 0., d, d, d, d, vb, "top");
  cmp.SetElementOrder(order);
  cmp.SetMeshGranularity(0.02, 0.025);
  cmp.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(cmp.Initialise())) return;
  double maxdv = 0., maxdf = 0., maxdw = 0.;
  for (const double z : {0.011, 0.4 * d, 0.5 * d, 0.83 * d}) {
    for (const double x : {0.21 * d, 0.5 * d, 0.77 * d}) {
      double ex = 0., ey = 0., ez = 0., v = 0.;
      Medium* medium = nullptr;
      int status = -1;
      cmp.ElectricField(x, 0.5 * d, z, ex, ey, ez, v, medium, status);
      if (!EXPECT_EQUAL(status, 0)) continue;
      maxdv = std::max(maxdv, std::fabs(v - vb * z / d) / vb);
      maxdf = std::max(maxdf, std::fabs(ez + vb / d) / (vb / d));
      maxdf = std::max(maxdf, std::fabs(ex) / (vb / d));
      // Weighting potential of the top electrode.
      const double w = cmp.WeightingPotential(x, 0.5 * d, z, "top");
      maxdw = std::max(maxdw, std::fabs(w - z / d));
    }
  }
  std::cout << "ParallelPlate (order " << order
            << "): max. rel. deviations: potential " << maxdv << ", field "
            << maxdf << ", weighting " << maxdw << ".\n";
  EXPECT_LE(maxdv, 1.e-9);
  EXPECT_LE(maxdf, 1.e-8);
  EXPECT_LE(maxdw, 1.e-9);
  std::cout << "ParallelPlate (order " << order << "): ok.\n";
}

/// Grounded gap with a uniform space charge: quadratic solution,
/// exact for quadratic elements. Returns the max. potential error
/// (or a negative value on failure).
double GapWithSpaceCharge(Medium* gas, const unsigned int order,
                          const double h) {
  constexpr double n0 = 1.e8;  // Ion density [cm-3].
  ComponentPoisson3d cmp;
  cmp.AddRegion(0., 0., 0., d, d, d, gas);
  cmp.AddElectrode(0., 0., 0., d, d, 0., 0., "bottom");
  cmp.AddElectrode(0., 0., d, d, d, d, 0., "top");
  cmp.SetSpaceCharge([](double, double, double) { return n0; });
  cmp.SetElementOrder(order);
  cmp.SetMeshGranularity(h, h);
  cmp.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(cmp.Initialise())) return -1.;
  // Analytic solution: V(z) = rho z (d - z) / (2 eps0).
  const double rho = n0 * ElementaryCharge;
  double maxdv = 0.;
  for (const double z : {0.15 * d, 0.3 * d, 0.5 * d, 0.75 * d}) {
    double ex = 0., ey = 0., ez = 0., v = 0.;
    Medium* medium = nullptr;
    int status = -1;
    cmp.ElectricField(0.45 * d, 0.55 * d, z, ex, ey, ez, v, medium, status);
    if (!EXPECT_EQUAL(status, 0)) return -1.;
    const double vAna = 0.5 * rho * z * (d - z) / VacuumPermittivity;
    maxdv = std::max(maxdv, std::fabs(v - vAna));
  }
  return maxdv;
}

/// A translationally invariant geometry must reproduce the
/// (independently verified) 2D solution.
void TestExtruded(Medium* gas) {
  // Strip electrode geometry (x: lateral, y: depth, z: extruded).
  const double w = 0.08;      // Lateral extent [cm].
  const double t = 0.015;     // Gap [cm].
  const double strip = 0.02;  // Strip width [cm].
  // 2D reference.
  ComponentPoisson2d cmp2d;
  cmp2d.AddRegion({-0.5 * w, 0.5 * w, 0.5 * w, -0.5 * w},
                  {0., 0., t, t}, gas);
  cmp2d.AddElectrode(-0.5 * w, 0., 0.5 * w, 0., vb, "back");
  cmp2d.AddElectrode(-0.5 * strip, t, 0.5 * strip, t, 0., "strip");
  cmp2d.SetMeshGranularity(0.001, 0.002);
  cmp2d.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(cmp2d.Initialise())) return;
  // Extruded 3D version.
  const double lz = 0.03;  // Extent along z.
  ComponentPoisson3d cmp3d;
  cmp3d.AddRegion(-0.5 * w, 0., 0., 0.5 * w, t, lz, gas);
  cmp3d.AddElectrode(-0.5 * w, 0., 0., 0.5 * w, 0., lz, vb, "back");
  cmp3d.AddElectrode(-0.5 * strip, t, 0., 0.5 * strip, t, lz, 0., "strip");
  cmp3d.SetMeshGranularity(0.001, 0.002);
  cmp3d.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(cmp3d.Initialise())) return;
  double maxdv = 0., maxdw = 0.;
  const double zmid = 0.5 * lz;
  for (const double x : {-0.03, -0.012, 0., 0.008, 0.025}) {
    for (const double y : {0.2 * t, 0.5 * t, 0.8 * t}) {
      double ex = 0., ey = 0., ez = 0., v2 = 0., v3 = 0.;
      Medium* medium = nullptr;
      int status = -1;
      cmp2d.ElectricField(x, y, 0., ex, ey, ez, v2, medium, status);
      if (!EXPECT_EQUAL(status, 0)) continue;
      cmp3d.ElectricField(x, y, zmid, ex, ey, ez, v3, medium, status);
      if (!EXPECT_EQUAL(status, 0)) continue;
      maxdv = std::max(maxdv, std::fabs(v3 - v2) / vb);
      const double w2 = cmp2d.WeightingPotential(x, y, 0., "strip");
      const double w3 = cmp3d.WeightingPotential(x, y, zmid, "strip");
      maxdw = std::max(maxdw, std::fabs(w3 - w2));
    }
  }
  std::cout << "Extruded: max. deviations from the 2D solution: potential "
            << maxdv << " (rel.), weighting " << maxdw << ".\n";
  EXPECT_LE(maxdv, 5.e-3);
  EXPECT_LE(maxdw, 5.e-3);
}

/// Over-depleted pad diode: quadratic 1D solution, including a bias
/// change after the initialisation.
void TestDiode() {
  MediumSilicon si;
  const double eps = si.GetDielectricConstant() * VacuumPermittivity;
  constexpr double t = 0.015;   // Thickness [cm].
  constexpr double na = 1.e12;  // Acceptor concentration [cm-3].
  double vbias = 120.;
  ComponentPoisson3d cmp;
  cmp.AddRegion(0., 0., 0., t, t, t, &si, "bulk");
  cmp.SetDoping("bulk", 0., na);
  cmp.AddElectrode(0., 0., 0., t, t, 0., vbias, "back");
  cmp.AddElectrode(0., 0., t, t, t, t, 0., "front");
  cmp.SetMeshGranularity(0.003, 0.004);
  cmp.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(cmp.Initialise())) return;
  auto ana = [&](const double z) {
    // Phi'' = e Na / eps.
    const double c = 0.5 * ElementaryCharge * na / eps;
    const double b = -(vbias + c * t * t) / t;
    return vbias + b * z + c * z * z;
  };
  auto check = [&](const std::string& title) {
    double maxdv = 0.;
    for (const double z : {0.2 * t, 0.45 * t, 0.7 * t, 0.9 * t}) {
      double ex, ey, ez, v;
      Medium* medium = nullptr;
      int status = -1;
      cmp.ElectricField(0.4 * t, 0.6 * t, z, ex, ey, ez, v, medium, status);
      if (!EXPECT_EQUAL(status, 0)) continue;
      maxdv = std::max(maxdv, std::fabs(v - ana(z)));
    }
    std::cout << title << ": max. potential error " << maxdv << " V.\n";
    EXPECT_LE(maxdv, 1.e-6 * vbias);
  };
  check("Diode");
  // Change the bias voltage and update the solution.
  vbias = 200.;
  cmp.SetVoltage("back", vbias);
  if (!EXPECT_TRUE(cmp.Solve())) return;
  check("Diode (after bias change)");
}

/// An implant added via AddImplant and the equivalent doping profile
/// must give the same solution.
void TestImplant() {
  MediumSilicon si;
  constexpr double t = 0.015;
  constexpr double w = 0.03;
  constexpr double vbias = 100.;
  constexpr double peak = -5.e16;
  constexpr double depth = 1.e-4;
  constexpr double sigma = 0.3e-4;
  constexpr double lateral = 0.8;
  constexpr double xs0 = 0.01, xs1 = 0.02;  // Implant rectangle in x.
  constexpr double ys0 = 0.008, ys1 = 0.022;
  auto build = [&](ComponentPoisson3d& cmp, const bool useImplant) {
    cmp.AddRegion(0., 0., 0., w, w, t, &si, "bulk");
    cmp.SetDoping("bulk", 0., 1.e12);
    cmp.AddElectrode(0., 0., 0., w, w, 0., vbias, "back");
    cmp.AddElectrode(0., 0., t, w, w, t, 0., "front");
    if (useImplant) {
      cmp.AddImplant(xs0, ys0, t, xs1, ys1, t, peak, depth, sigma, lateral);
    } else {
      cmp.SetDopingProfile([=](double x, double y, double z) {
        const double d = std::fabs(z - t);
        const double arg = (d - depth) / sigma;
        const double sl = lateral * sigma * Sqrt2;
        const double mask = 0.25 * (erf((x - xs0) / sl) - erf((x - xs1) / sl)) *
                            (erf((y - ys0) / sl) - erf((y - ys1) / sl));
        return peak * exp(-0.5 * arg * arg) * mask;
      });
    }
    cmp.SetMeshGranularity(0.001, 0.004);
    cmp.SetTolerance(1.e-12);
    return cmp.Initialise();
  };
  ComponentPoisson3d cmp1, cmp2;
  if (!EXPECT_TRUE(build(cmp1, true))) return;
  if (!EXPECT_TRUE(build(cmp2, false))) return;
  double maxdv = 0.;
  for (const double z : {0.3 * t, 0.9 * t, 0.99 * t}) {
    for (const double x : {0.012, 0.015, 0.021}) {
      double ex, ey, ez, v1, v2;
      Medium* medium = nullptr;
      int status = -1;
      cmp1.ElectricField(x, 0.015, z, ex, ey, ez, v1, medium, status);
      if (!EXPECT_EQUAL(status, 0)) continue;
      cmp2.ElectricField(x, 0.015, z, ex, ey, ez, v2, medium, status);
      if (!EXPECT_EQUAL(status, 0)) continue;
      maxdv = std::max(maxdv, std::fabs(v1 - v2));
    }
  }
  std::cout << "Implant: max. difference implant vs profile " << maxdv
            << " V.\n";
  // AddImplant and the equivalent doping profile must agree.
  EXPECT_LE(maxdv, 1.e-9 * vbias);
}

/// Two dielectric layers with a sheet charge at the interface:
/// piecewise-linear 1D solution with a displacement-field jump.
void TestInterfaceCharge(Medium* gas) {
  MediumPlastic plastic(3.9);
  constexpr double t1 = 0.01;  // Gas layer [cm].
  constexpr double t2 = 0.005; // Dielectric layer [cm].
  constexpr double v0 = 50.;
  constexpr double qs = 1.e11; // Sheet charge [e / cm2].
  ComponentPoisson3d cmp;
  const double w = 0.02;
  cmp.AddRegion(0., 0., 0., w, w, t1, gas);
  cmp.AddRegion(0., 0., t1, w, w, t1 + t2, &plastic);
  cmp.AddElectrode(0., 0., 0., w, w, 0., v0, "bottom");
  cmp.AddElectrode(0., 0., t1 + t2, w, w, t1 + t2, 0., "top");
  cmp.AddInterfaceCharge(0., 0., t1, w, w, t1, qs);
  cmp.SetMeshGranularity(0.002, 0.003);
  cmp.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(cmp.Initialise())) return;
  // Analytic solution: uniform fields e1, e2 (Ez = -dV/dz) with
  //   e1 t1 + e2 t2 = v0   and   eps2 e2 - eps1 e1 = sigma.
  const double eps1 = VacuumPermittivity;
  const double eps2 = plastic.GetDielectricConstant() * VacuumPermittivity;
  const double sigma = ElementaryCharge * qs;
  const double e2 = (sigma * t1 + eps1 * v0) / (eps1 * t2 + eps2 * t1);
  const double e1 = (v0 - e2 * t2) / t1;
  double maxdf = 0., maxdv = 0.;
  for (const double z : {0.3 * t1, 0.8 * t1, t1 + 0.5 * t2}) {
    double ex, ey, ez, v;
    Medium* medium = nullptr;
    int status = -1;
    cmp.ElectricField(0.4 * w, 0.6 * w, z, ex, ey, ez, v, medium, status);
    // Inside the dielectric layer, the status flag indicates a
    // non-drift medium; the field is valid nonetheless.
    // Inside the dielectric the status flags a non-drift medium.
    if (!EXPECT_TRUE(status == 0 || status == -5)) continue;
    const double eAna = z < t1 ? e1 : e2;
    const double vAna =
        z < t1 ? v0 - e1 * z : e2 * (t1 + t2 - z);
    maxdf = std::max(maxdf, std::fabs(ez - eAna) / std::fabs(eAna));
    maxdv = std::max(maxdv, std::fabs(v - vAna));
  }
  std::cout << "InterfaceCharge: max. rel. field error " << maxdf
            << ", potential error " << maxdv << " V.\n";
  EXPECT_LE(maxdf, 1.e-6);
  EXPECT_LE(maxdv, 1.e-6 * v0);
}

/// Pixel array: lazy weighting potentials, boundary conditions and
/// the sum rule (all weighting potentials add up to one).
void TestPixels(Medium* gas) {
  constexpr double pitch = 0.02;
  constexpr double gap = 0.01;
  ComponentPoisson3d cmp;
  cmp.AddRegion(0., 0., 0., 3 * pitch, 3 * pitch, gap, gas);
  cmp.AddElectrode(0., 0., 0., 3 * pitch, 3 * pitch, 0., 100., "back");
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      const std::string label =
          "pix" + std::to_string(i) + std::to_string(j);
      // Pads with a small inter-pad gap.
      constexpr double g = 0.002;
      cmp.AddElectrode(i * pitch + g, j * pitch + g, gap,
                       (i + 1) * pitch - g, (j + 1) * pitch - g, gap, 0.,
                       label);
    }
  }
  cmp.SetMeshGranularity(0.003, 0.004);
  cmp.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(cmp.Initialise())) return;
  EXPECT_EQUAL(cmp.GetElectrodeLabels().size(), size_t(10));
  if (!EXPECT_TRUE(cmp.RequestWeightingPotential("pix11"))) return;
  // Boundary conditions of the central pixel.
  const double wOwn =
      cmp.WeightingPotential(1.5 * pitch, 1.5 * pitch, gap, "pix11");
  const double wNbr =
      cmp.WeightingPotential(0.5 * pitch, 0.5 * pitch, gap, "pix11");
  // Boundary conditions: one on the pixel itself, zero on its neighbour.
  EXPECT_NEAR(wOwn, 1., 1.e-9);
  EXPECT_NEAR(wNbr, 0., 1.e-9);
  // Sum rule: with electrodes covering all Dirichlet boundaries, the
  // weighting potentials add up to one everywhere.
  double maxdev = 0.;
  for (const double z : {0.25 * gap, 0.6 * gap}) {
    const double x = 1.2 * pitch, y = 1.7 * pitch;
    double sum = cmp.WeightingPotential(x, y, z, "back");
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        const std::string label =
            "pix" + std::to_string(i) + std::to_string(j);
        sum += cmp.WeightingPotential(x, y, z, label);
      }
    }
    maxdev = std::max(maxdev, std::fabs(sum - 1.));
  }
  std::cout << "Pixels: max. deviation of the weighting-potential sum "
            << maxdev << ".\n";
  EXPECT_LE(maxdev, 1.e-9);
}

/// Deposit point charges sampling a uniform density and compare with
/// the analytic solution (and the SetSpaceCharge result).
void TestDeposition(Medium* gas) {
  constexpr double n0 = 1.e8;  // Ion density [cm-3].
  ComponentPoisson3d cmp;
  cmp.AddRegion(0., 0., 0., d, d, d, gas);
  cmp.AddElectrode(0., 0., 0., d, d, 0., 0., "bottom");
  cmp.AddElectrode(0., 0., d, d, d, d, 0., "top");
  cmp.SetMeshGranularity(0.02, 0.02);
  cmp.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(cmp.Initialise())) return;
  // Sample the uniform density on a regular grid of point charges.
  constexpr size_t nSamples = 40;
  constexpr double step = d / nSamples;
  constexpr double dq = n0 * step * step * step;
  size_t nDropped = 0;
  for (size_t i = 0; i < nSamples; ++i) {
    for (size_t j = 0; j < nSamples; ++j) {
      for (size_t k = 0; k < nSamples; ++k) {
        const double x = (i + 0.5) * step;
        const double y = (j + 0.5) * step;
        const double z = (k + 0.5) * step;
        if (!cmp.AddCharge(x, y, z, dq)) ++nDropped;
      }
    }
  }
  EXPECT_EQUAL(nDropped, size_t(0));
  // Charge conservation.
  EXPECT_CLOSE(cmp.GetTotalDepositedCharge(), n0 * d * d * d, 1.e-9);
  if (!EXPECT_TRUE(cmp.Solve())) return;
  // Compare with the analytic (quadratic) solution.
  const double rho = n0 * ElementaryCharge;
  double maxdv = 0.;
  for (const double z : {0.25 * d, 0.5 * d, 0.7 * d}) {
    double ex, ey, ez, v;
    Medium* medium = nullptr;
    int status = -1;
    cmp.ElectricField(0.5 * d, 0.5 * d, z, ex, ey, ez, v, medium, status);
    if (!EXPECT_EQUAL(status, 0)) continue;
    const double vAna = 0.5 * rho * z * (d - z) / VacuumPermittivity;
    maxdv = std::max(maxdv, std::fabs(v - vAna) / vAna);
  }
  std::cout << "Deposition: max. rel. potential error " << maxdv << ".\n";
  EXPECT_LE(maxdv, 5.e-3);
  // Clearing the charge must restore the charge-free solution.
  cmp.ClearCharge();
  if (!EXPECT_TRUE(cmp.Solve())) return;
  double ex, ey, ez, v;
  Medium* medium = nullptr;
  int status = -1;
  cmp.ElectricField(0.5 * d, 0.5 * d, 0.5 * d, ex, ey, ez, v, medium, status);
  EXPECT_NEAR(v, 0., 1.e-9);
}

/// Self-consistent iteration: unipolar space-charge-limited current in
/// a plane-parallel gap, compared with the analytic steady state.
void TestSteadyState(Medium* gas) {
  // E(z) = sqrt(E0^2 + k z); the charge density in the steady state is
  // rho(z) = eps k / (2 E(z)), independent of the mobility.
  constexpr double gap = 0.1;                // [cm]
  constexpr double e0 = 5000.;               // Field at the cathode [V/cm].
  constexpr double k = 2.e9;                 // [V2/cm3]
  const double e1 = sqrt(e0 * e0 + k * gap); // Field at the anode.
  const double vb =
      2. / (3. * k) * (e1 * e1 * e1 - e0 * e0 * e0);  // Bias [V].
  constexpr double w = 0.02;  // Lateral extent [cm].
  ComponentPoisson3d cmp;
  cmp.AddRegion(0., 0., 0., w, w, gap, gas);
  cmp.AddElectrode(0., 0., 0., w, w, 0., vb, "cathode");
  cmp.AddElectrode(0., 0., gap, w, w, gap, 0., "anode");
  cmp.SetMeshGranularity(0.005, 0.005);
  cmp.SetTolerance(1.e-12);
  if (!EXPECT_TRUE(cmp.Initialise())) return;
  // Deposit points.
  constexpr size_t nzDep = 60;
  constexpr size_t nxyDep = 8;
  constexpr double dz = gap / nzDep;
  constexpr double dxy = w / nxyDep;
  const double dv = dz * dxy * dxy;
  // Picard iteration with under-relaxation.
  std::vector<double> rho(nzDep, 0.);
  constexpr double relax = 0.6;
  for (size_t iter = 0; iter < 30; ++iter) {
    for (size_t iz = 0; iz < nzDep; ++iz) {
      const double z = (iz + 0.5) * dz;
      double ex, ey, ez, v;
      Medium* medium = nullptr;
      int status = -1;
      cmp.ElectricField(0.5 * w, 0.5 * w, z, ex, ey, ez, v, medium, status);
      if (!EXPECT_EQUAL(status, 0)) return;
      const double emag = std::max(std::fabs(ez), 100.);
      const double target = 0.5 * VacuumPermittivity * k / emag /
                            ElementaryCharge;  // [e / cm3]
      rho[iz] = (1. - relax) * rho[iz] + relax * target;
    }
    cmp.ClearCharge();
    for (size_t iz = 0; iz < nzDep; ++iz) {
      const double z = (iz + 0.5) * dz;
      for (size_t i = 0; i < nxyDep; ++i) {
        for (size_t j = 0; j < nxyDep; ++j) {
          cmp.AddCharge((i + 0.5) * dxy, (j + 0.5) * dxy, z, rho[iz] * dv);
        }
      }
    }
    if (!EXPECT_TRUE(cmp.Solve())) return;
  }
  // Compare the field profile with the analytic steady state.
  double maxdf = 0.;
  for (const double z : {0.15 * gap, 0.4 * gap, 0.6 * gap, 0.85 * gap}) {
    double ex, ey, ez, v;
    Medium* medium = nullptr;
    int status = -1;
    cmp.ElectricField(0.5 * w, 0.5 * w, z, ex, ey, ez, v, medium, status);
    if (!EXPECT_EQUAL(status, 0)) continue;
    const double eAna = sqrt(e0 * e0 + k * z);
    maxdf = std::max(maxdf, std::fabs(std::fabs(ez) - eAna) / eAna);
  }
  std::cout << "SteadyState: max. rel. field error " << maxdf << ".\n";
  EXPECT_LE(maxdf, 0.02);
}

/// Space charge in a parallel-plate gap: quadratic elements reproduce the
/// quadratic solution exactly, linear elements converge as O(h^2).
void TestSpaceCharge(Medium* gas) {
  const double err2 = GapWithSpaceCharge(gas, 2, 0.02);
  std::cout << "SpaceCharge (order 2): max. error " << err2 << " V.\n";
  if (EXPECT_GE(err2, 0.)) EXPECT_LE(err2, 1.e-6);

  const double errCoarse = GapWithSpaceCharge(gas, 1, 0.025);
  const double errFine = GapWithSpaceCharge(gas, 1, 0.0125);
  if (!EXPECT_GT(errFine, 0.) || !EXPECT_GT(errCoarse, 0.)) return;
  const double ratio = errCoarse / errFine;
  std::cout << "SpaceCharge (order 1): errors " << errCoarse << " / "
            << errFine << " V, ratio " << ratio << ".\n";
  EXPECT_GE(ratio, 2.5);
}

}  // namespace

int main() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  TestParallelPlate(&gas, 2);
  TestParallelPlate(&gas, 1);
  TestSpaceCharge(&gas);
  TestExtruded(&gas);
  TestDiode();
  TestImplant();
  TestInterfaceCharge(&gas);
  TestPixels(&gas);
  TestDeposition(&gas);
  TestSteadyState(&gas);
  return TEST_SUMMARY("Poisson3d.test");
}
