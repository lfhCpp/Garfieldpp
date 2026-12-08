#include <array>
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/ComponentNeBem2d.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

namespace {

/// Wire in the centre of a tube, compared with the analytic solution
/// for a coaxial line.
void TestTube() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  ComponentAnalyticField cmp;
  cmp.SetMedium(&gas);
  constexpr double rTube = 2.;
  constexpr double rWire = 0.01;
  constexpr double v0 = 5000.;
  cmp.AddTube(rTube, 0., 0);
  cmp.AddWire(0., 0., 2 * rWire, v0);

  const double lnr = log(rTube / rWire);
  double maxdv = 0.;
  double maxdf = 0.;
  for (const double r : {0.05, 0.5, 1.}) {
    for (const double phi : {0., 0.4, 2.}) {
      const double x = r * cos(phi);
      const double y = r * sin(phi);
      double ex = 0., ey = 0., ez = 0., v = 0.;
      Medium* medium = nullptr;
      int status = 0;
      cmp.ElectricField(x, y, 0., ex, ey, ez, v, medium, status);
      if (!EXPECT_EQUAL(status, 0)) continue;
      const double vAna = v0 * log(rTube / r) / lnr;
      const double eAna = v0 / (r * lnr);
      const double er = (ex * x + ey * y) / r;
      maxdv = std::max(maxdv, std::fabs(v - vAna) / v0);
      maxdf = std::max(maxdf, std::fabs(er - eAna) / eAna);
    }
  }
  std::cout << "Tube: max. rel. deviations: potential " << maxdv
            << ", field " << maxdf << ".\n";
  EXPECT_LE(maxdv, 1.e-6);
  EXPECT_LE(maxdf, 1.e-6);
}

/// Cell with two wires and no equipotential planes
/// (exercises the charge-neutrality constraint).
/// The potentials at the wire surfaces should reproduce the settings.
void TestNoPlanes() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  ComponentAnalyticField cmp;
  cmp.SetMedium(&gas);
  constexpr double rWire = 0.01;
  constexpr double v0 = 1000.;
  cmp.AddWire(-1., 0., 2 * rWire, +v0);
  cmp.AddWire(+1., 0., 2 * rWire, -v0);

  // The potential varies along the wire surface (to first order because
  // of the gradient of the other wire's potential); the average over
  // symmetric surface points cancels this variation.
  double maxdv = 0.;
  for (const double xw : {-1., 1.}) {
    const double vSet = xw < 0. ? +v0 : -v0;
    double vMean = 0.;
    constexpr unsigned int nPoints = 4;
    for (unsigned int i = 0; i < nPoints; ++i) {
      const double phi = i * TwoPi / nPoints;
      const double x = xw + rWire * cos(phi);
      const double y = rWire * sin(phi);
      double ex = 0., ey = 0., ez = 0., v = 0.;
      Medium* medium = nullptr;
      int status = 0;
      cmp.ElectricField(x, y, 0., ex, ey, ez, v, medium, status);
      vMean += v / nPoints;
    }
    maxdv = std::max(maxdv, std::fabs(vMean - vSet) / v0);
  }
  std::cout << "NoPlanes: max. rel. deviation of the surface potential "
            << maxdv << ".\n";
  EXPECT_LE(maxdv, 1.e-6);
}

/// Two wires between two planes, readout on one wire
/// (exercises the signal-matrix inversion). The weighting potential
/// at the wire surfaces should be one (readout wire) or zero (other).
void TestWireSignals() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  ComponentAnalyticField cmp;
  cmp.SetMedium(&gas);
  constexpr double rWire = 0.01;
  constexpr double gap = 1.;
  constexpr double pitch = 0.5;
  cmp.AddPlaneY(0., 0.);
  cmp.AddPlaneY(2 * gap, 0.);
  cmp.AddWire(0., gap, 2 * rWire, 2000., "s");
  cmp.AddWire(pitch, gap, 2 * rWire, 0., "o");

  double maxdw = 0.;
  for (const double phi : {0., 1., 2.5}) {
    // Signal wire: weighting potential should be one at the surface.
    double xs = rWire * cos(phi);
    double ys = gap + rWire * sin(phi);
    const double ws = cmp.WeightingPotential(xs, ys, 0., "s");
    maxdw = std::max(maxdw, std::fabs(ws - 1.));
    // Other wire: weighting potential should be zero at the surface.
    xs = pitch + rWire * cos(phi);
    const double wo = cmp.WeightingPotential(xs, ys, 0., "s");
    maxdw = std::max(maxdw, std::fabs(wo));
  }
  // The weighting potential should vanish at the planes.
  const double wp = cmp.WeightingPotential(0.3, 0., 0., "s");
  maxdw = std::max(maxdw, std::fabs(wp));
  std::cout << "WireSignals: max. deviation of the weighting potential "
            << maxdw << ".\n";
  // The accuracy is limited by the thin-wire approximation
  // (potential variation along the wire surface).
  EXPECT_LE(maxdw, 1.e-2);
}

/// Periodic cell (two planes at constant y, periodicity in x), readout on
/// one of the two wires in the basic period. The weighting potential from
/// the Fourier-transform machinery is compared with an explicit supercell
/// (a long row of aperiodic copies with only the central wire read out),
/// which is the limit the Fourier method approximates.
void TestPeriodicWireSignals() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  constexpr double rWire = 0.01;
  constexpr double gap = 1.;
  constexpr double pitch = 0.5;
  constexpr double sx = 2 * pitch;

  // Periodic cell.
  auto makeCell = [&](ComponentAnalyticField& cmp, const unsigned int nf) {
    cmp.SetMedium(&gas);
    cmp.AddPlaneY(0., 0.);
    cmp.AddPlaneY(2 * gap, 0.);
    cmp.AddWire(0., gap, 2 * rWire, 2000., "s");
    cmp.AddWire(pitch, gap, 2 * rWire, 0., "o");
    cmp.SetPeriodicityX(sx);
    cmp.SetNumberOfCellCopies(nf);
  };
  // Aperiodic supercell reference.
  ComponentAnalyticField ref;
  ref.SetMedium(&gas);
  ref.AddPlaneY(0., 0.);
  ref.AddPlaneY(2 * gap, 0.);
  constexpr int nPeriods = 25;
  for (int l = -nPeriods; l <= nPeriods; ++l) {
    ref.AddWire(l * sx, gap, 2 * rWire, 2000., l == 0 ? "s" : "x");
    ref.AddWire(pitch + l * sx, gap, 2 * rWire, 0., "x");
  }

  const std::vector<std::array<double, 2> > probes = {
      {rWire, gap},          // readout wire surface, w = 1
      {pitch + rWire, gap},  // other wire surface, w = 0
      {sx + rWire, gap},     // replica of the readout wire, w = 0
      {0., 0.5},   {0.25, gap}, {0.8, 1.6}};

  ComponentAnalyticField cmp;
  makeCell(cmp, 16);
  // Boundary conditions (accuracy limited by the thin-wire approximation).
  const double ws = cmp.WeightingPotential(rWire, gap, 0., "s");
  const double wo = cmp.WeightingPotential(pitch + rWire, gap, 0., "s");
  const double wp = cmp.WeightingPotential(0.3, 0., 0., "s");
  EXPECT_NEAR(ws, 1., 1.e-2);
  EXPECT_NEAR(wo, 0., 1.e-2);
  EXPECT_NEAR(wp, 0., 1.e-6);
  // Agreement with the supercell reference.
  double maxdw = 0.;
  for (const auto& p : probes) {
    const double w1 = cmp.WeightingPotential(p[0], p[1], 0., "s");
    const double w2 = ref.WeightingPotential(p[0], p[1], 0., "s");
    maxdw = std::max(maxdw, std::fabs(w1 - w2));
  }
  std::cout << "PeriodicWireSignals: max. deviation from the supercell "
            << "reference " << maxdw << ".\n";
  EXPECT_LE(maxdw, 1.e-6);
  // Convergence with the number of Fourier terms.
  ComponentAnalyticField cmp8;
  makeCell(cmp8, 8);
  double maxdc = 0.;
  for (const auto& p : probes) {
    const double w1 = cmp8.WeightingPotential(p[0], p[1], 0., "s");
    const double w2 = cmp.WeightingPotential(p[0], p[1], 0., "s");
    maxdc = std::max(maxdc, std::fabs(w1 - w2));
  }
  EXPECT_LE(maxdc, 1.e-5);
  // Consistency of the weighting field with the potential gradient.
  constexpr double h = 1.e-5;
  double maxdf = 0.;
  for (const auto& p : std::vector<std::array<double, 2> >{
           {0.1, 0.6}, {0.3, 1.2}, {0.7, 1.7}}) {
    double wx = 0., wy = 0., wz = 0.;
    cmp.WeightingField(p[0], p[1], 0., wx, wy, wz, "s");
    const double gx = -(cmp.WeightingPotential(p[0] + h, p[1], 0., "s") -
                        cmp.WeightingPotential(p[0] - h, p[1], 0., "s")) /
                      (2 * h);
    const double gy = -(cmp.WeightingPotential(p[0], p[1] + h, 0., "s") -
                        cmp.WeightingPotential(p[0], p[1] - h, 0., "s")) /
                      (2 * h);
    maxdf = std::max(maxdf, std::max(std::fabs(wx - gx), std::fabs(wy - gy)));
  }
  EXPECT_LE(maxdf, 1.e-5);
}

/// Plane readout in a periodic cell with wires at different heights
/// (non-uniform weighting voltages). The weighting potentials of all
/// electrodes must add up to one, and the plane weighting potential
/// must satisfy its boundary conditions.
void TestPeriodicPlaneSignals() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  constexpr double rWire = 0.01;
  ComponentAnalyticField cmp;
  cmp.SetMedium(&gas);
  cmp.AddPlaneY(0., 0., "pbot");
  cmp.AddPlaneY(2., 0., "ptop");
  cmp.AddWire(0., 1., 2 * rWire, 2000., "s");
  cmp.AddWire(0.5, 0.7, 2 * rWire, 0., "o");
  cmp.SetPeriodicityX(1.);
  cmp.SetNumberOfCellCopies(16);

  double maxds = 0.;
  for (const auto& p : std::vector<std::array<double, 2> >{
           {0.1, 0.5}, {0.25, 1.}, {0.6, 1.4}, {0.9, 0.3}}) {
    const double sum = cmp.WeightingPotential(p[0], p[1], 0., "s") +
                       cmp.WeightingPotential(p[0], p[1], 0., "o") +
                       cmp.WeightingPotential(p[0], p[1], 0., "pbot") +
                       cmp.WeightingPotential(p[0], p[1], 0., "ptop");
    maxds = std::max(maxds, std::fabs(sum - 1.));
  }
  std::cout << "PeriodicPlaneSignals: max. deviation of the sum rule "
            << maxds << ".\n";
  EXPECT_LE(maxds, 1.e-6);
  const double wp1 = cmp.WeightingPotential(0.3, 0., 0., "pbot");
  const double wp2 = cmp.WeightingPotential(0.3, 2., 0., "pbot");
  const double wpw = cmp.WeightingPotential(rWire, 1., 0., "pbot");
  EXPECT_NEAR(wp1, 1., 1.e-6);
  EXPECT_NEAR(wp2, 0., 1.e-6);
  EXPECT_NEAR(wpw, 0., 1.e-2);
}

/// Cell with a single plane and periodicity in the same direction
/// (type B2X with x-periodicity). Periodicity plus one grounded plane
/// implies equipotentials at every multiple of the period, so the cell
/// is equivalent to a two-plane cell of width sx; the weighting
/// potentials always include all periodic copies of the readout wire
/// (the number of cell copies is not adjustable for this type).
void TestNaturalPeriodicSignals() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  constexpr double dWire = 20.e-4;
  constexpr double rWire = 0.5 * dWire;
  // Periodic cell: plane x = 0, x-periodicity 2.
  ComponentAnalyticField cmp;
  cmp.SetMedium(&gas);
  cmp.AddPlaneX(0., 0.);
  cmp.AddWire(0.7, 0., dWire, 1000., "s");
  cmp.AddWire(1.6, 0., dWire, 0., "o");
  cmp.SetPeriodicityX(2.);
  // Equivalent cell with two planes and no periodicity.
  ComponentAnalyticField ref;
  ref.SetMedium(&gas);
  ref.AddPlaneX(0., 0.);
  ref.AddPlaneX(2., 0.);
  ref.AddWire(0.7, 0., dWire, 1000., "s");
  ref.AddWire(1.6, 0., dWire, 0., "o");
  // Mirrored cell (plane y = 0, y-periodicity).
  ComponentAnalyticField mir;
  mir.SetMedium(&gas);
  mir.AddPlaneY(0., 0.);
  mir.AddWire(0., 0.7, dWire, 1000., "s");
  mir.AddWire(0., 1.6, dWire, 0., "o");
  mir.SetPeriodicityY(2.);

  // Boundary conditions, including periodic replicas of the wires.
  double maxdw = 0.;
  for (int n = -1; n <= 1; ++n) {
    const double x0 = 2. * n;
    const double ws = cmp.WeightingPotential(x0 + 0.7 + rWire, 0., 0., "s");
    const double wo = cmp.WeightingPotential(x0 + 1.6 + rWire, 0., 0., "s");
    maxdw = std::max(maxdw, std::fabs(ws - 1.));
    maxdw = std::max(maxdw, std::fabs(wo));
  }
  maxdw = std::max(maxdw, std::fabs(cmp.WeightingPotential(0., 0.3, 0., "s")));
  maxdw = std::max(maxdw, std::fabs(cmp.WeightingPotential(2., 0.3, 0., "s")));
  std::cout << "NaturalPeriodicSignals: max. boundary-condition deviation "
            << maxdw << ".\n";
  EXPECT_LE(maxdw, 1.e-2);
  // Agreement with the equivalent two-plane cell and the mirrored cell.
  double maxdiff = 0.;
  const std::vector<std::array<double, 2> > probes = {
      {0.35, 0.}, {1.1, 0.4}, {0.05, 0.1}, {1.95, 0.2}, {2.35, 0.}};
  for (const auto& p : probes) {
    const double w1 = cmp.WeightingPotential(p[0], p[1], 0., "s");
    const double w2 = ref.WeightingPotential(
        p[0] - 2. * std::floor(0.5 * p[0]), p[1], 0., "s");
    const double w3 = mir.WeightingPotential(p[1], p[0], 0., "s");
    maxdiff = std::max(maxdiff, std::fabs(w1 - w2));
    maxdiff = std::max(maxdiff, std::fabs(w1 - w3));
  }
  EXPECT_LE(maxdiff, 1.e-9);
}

/// Direct field of doubly periodic cells (theta-function machinery),
/// compared with independent singly-periodic/aperiodic machinery with
/// explicit replicas. The elongated C10 cell exercises the evaluation
/// at large Im(zeta), where the truncated theta series needs to be
/// reduced using its quasi-periodicity.
void TestDoublyPeriodicFields() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);
  constexpr double dw = 20.e-4;

  auto maxDiff = [](ComponentAnalyticField& cmp, ComponentAnalyticField& ref,
                    const std::vector<std::array<double, 2> >& probes) {
    double maxd = 0.;
    for (const auto& p : probes) {
      double ex1 = 0., ey1 = 0., ez = 0., v1 = 0.;
      double ex2 = 0., ey2 = 0., v2 = 0.;
      Medium* m = nullptr;
      int st = 0;
      cmp.ElectricField(p[0], p[1], 0., ex1, ey1, ez, v1, m, st);
      ref.ElectricField(p[0], p[1], 0., ex2, ey2, ez, v2, m, st);
      maxd = std::max(maxd, std::fabs(v1 - v2));
      maxd = std::max(maxd, std::fabs(ex1 - ex2));
      maxd = std::max(maxd, std::fabs(ey1 - ey2));
    }
    return maxd;
  };

  // C2Y cell vs aperiodic two-plane cell with explicit replicas.
  ComponentAnalyticField c2y;
  c2y.SetMedium(&gas);
  c2y.AddPlaneY(0., 0.);
  c2y.AddPlaneY(2., 0.);
  c2y.AddWire(0., 0.8, dw, 1500., "a");
  c2y.AddWire(0.5, 1.3, dw, -400., "b");
  c2y.SetPeriodicityX(1.);
  ComponentAnalyticField refb2y;
  refb2y.SetMedium(&gas);
  refb2y.AddPlaneY(0., 0.);
  refb2y.AddPlaneY(2., 0.);
  for (int n = -15; n <= 15; ++n) {
    refb2y.AddWire(0. + n, 0.8, dw, 1500., "a");
    refb2y.AddWire(0.5 + n, 1.3, dw, -400., "b");
  }
  const double d1 = maxDiff(c2y, refb2y,
                            {{0.25, 0.5}, {0.1, 1.7}, {0.45, 1.05},
                             {1.25, 0.5}, {-0.75, 0.5}, {0.3, 0.05}});
  std::cout << "DoublyPeriodicFields: C2Y vs supercell, max. deviation "
            << d1 << ".\n";
  EXPECT_LE(d1, 1.e-8 * 1500.);

  // Elongated C10 cell (neutral) vs y-periodic cell with explicit
  // x-replicas; includes probes near the edges of the basic cell.
  ComponentAnalyticField c10;
  c10.SetMedium(&gas);
  c10.AddWire(1.5, 0.5, dw, 1000., "a");
  c10.AddWire(3.5, 0.5, dw, -1000., "b");
  c10.SetPeriodicityX(5.);
  c10.SetPeriodicityY(1.);
  ComponentAnalyticField refb1y;
  refb1y.SetMedium(&gas);
  for (int n = -8; n <= 8; ++n) {
    refb1y.AddWire(1.5 + 5. * n, 0.5, dw, 1000., "a");
    refb1y.AddWire(3.5 + 5. * n, 0.5, dw, -1000., "b");
  }
  refb1y.SetPeriodicityY(1.);
  const double d2 = maxDiff(c10, refb1y,
                            {{2.5, 0.5}, {0.1, 0.2}, {4.9, 0.5},
                             {2.45, 0.8}, {7.5, 0.5}, {-2.4, 0.7}});
  std::cout << "DoublyPeriodicFields: elongated C10 vs supercell, "
            << "max. deviation " << d2 << ".\n";
  EXPECT_LE(d2, 1.e-8 * 1000.);
}

/// Strip and pixel weighting potentials.
/// The 2D strip is compared against a BEM calculation (strip segment at
/// unit potential); in addition, machine-precision internal checks:
/// contiguous strips must add up to the plane background, strips and
/// pixels on the four planes must give identical (rotated) results,
/// the weighting field must match the potential gradient, and a long
/// pixel must reproduce the strip.
void TestStripPixelSignals() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);
  constexpr double gap = 1.;
  constexpr double a = 0.4;  // strip half-width

  ComponentAnalyticField cmp;
  cmp.SetMedium(&gas);
  cmp.AddPlaneY(0., 0., "bot");
  cmp.AddPlaneY(gap, 100., "top");
  cmp.AddStripOnPlaneY('z', 0., -a, a, "strip");

  // BEM reference: strip segment at 1 V, everything else grounded.
  ComponentNeBem2d bem;
  bem.SetMedium(&gas);
  constexpr double L = 3.;
  bem.AddSegment(-L, 0., -a, 0., 0., 150);
  bem.AddSegment(-a, 0., a, 0., 1., 150);
  bem.AddSegment(a, 0., L, 0., 0., 150);
  bem.AddSegment(-L, gap, L, gap, 0., 300);
  if (!EXPECT_TRUE(bem.Initialise())) return;
  double maxdb = 0.;
  for (const auto& p : std::vector<std::array<double, 2> >{
           {0., 0.2}, {0., 0.5}, {0.2, 0.3}, {0.6, 0.4}, {1.2, 0.5},
           {-0.8, 0.7}}) {
    const double wa = cmp.WeightingPotential(p[0], p[1], 0., "strip");
    double ex = 0., ey = 0., ez = 0., wb = 0.;
    Medium* m = nullptr;
    int st = 0;
    bem.ElectricField(p[0], p[1], 0., ex, ey, ez, wb, m, st);
    maxdb = std::max(maxdb, std::fabs(wa - wb));
  }
  std::cout << "StripPixelSignals: max. deviation from the BEM reference "
            << maxdb << ".\n";
  // The accuracy is limited by the BEM discretisation.
  EXPECT_LE(maxdb, 3.e-3);

  // Contiguous strips must add up to the plane background.
  ComponentAnalyticField tile;
  tile.SetMedium(&gas);
  tile.AddPlaneY(0., 0., "bot");
  tile.AddPlaneY(gap, 100., "top");
  for (int k = -16; k < 16; ++k) {
    tile.AddStripOnPlaneY('z', 0., k * 0.75, (k + 1) * 0.75, "tile");
  }
  double maxdt = 0.;
  for (const auto& p : std::vector<std::array<double, 2> >{
           {0., 0.3}, {0.4, 0.6}, {1.1, 0.2}, {-2.3, 0.8}}) {
    const double wsum = tile.WeightingPotential(p[0], p[1], 0., "tile");
    maxdt = std::max(maxdt, std::fabs(wsum - (1. - p[1] / gap)));
  }
  EXPECT_LE(maxdt, 1.e-6);

  // Weighting field vs gradient of the potential.
  constexpr double h = 1.e-6;
  double maxdg = 0.;
  for (const auto& p : std::vector<std::array<double, 2> >{
           {0.1, 0.3}, {0.5, 0.5}, {-0.7, 0.2}}) {
    double wx = 0., wy = 0., wz = 0.;
    cmp.WeightingField(p[0], p[1], 0., wx, wy, wz, "strip");
    const double gx = -(cmp.WeightingPotential(p[0] + h, p[1], 0., "strip") -
                        cmp.WeightingPotential(p[0] - h, p[1], 0., "strip")) /
                      (2 * h);
    const double gy = -(cmp.WeightingPotential(p[0], p[1] + h, 0., "strip") -
                        cmp.WeightingPotential(p[0], p[1] - h, 0., "strip")) /
                      (2 * h);
    maxdg = std::max(maxdg, std::max(std::fabs(wx - gx), std::fabs(wy - gy)));
  }
  EXPECT_LE(maxdg, 1.e-6);

  // Long pixel vs strip, and orientation consistency on the four planes.
  ComponentAnalyticField pix;
  pix.SetMedium(&gas);
  pix.AddPlaneY(0., 0., "bot");
  pix.AddPlaneY(gap, 100., "top");
  pix.AddPixelOnPlaneY(0., -a, a, -8., 8., "pixel");
  ComponentAnalyticField cx;
  cx.SetMedium(&gas);
  cx.AddPlaneX(0., 0., "bot");
  cx.AddPlaneX(gap, 100., "top");
  cx.AddStripOnPlaneX('z', 0., -a, a, "strip");
  ComponentAnalyticField cy2;
  cy2.SetMedium(&gas);
  cy2.AddPlaneY(0., 100., "bot");
  cy2.AddPlaneY(gap, 0., "top");
  cy2.AddStripOnPlaneY('z', gap, -a, a, "strip");
  double maxdo = 0., maxdl = 0.;
  for (const auto& p : std::vector<std::array<double, 2> >{
           {0., 0.3}, {0.2, 0.5}, {0.39, 0.2}, {0.8, 0.6}}) {
    const double w0 = cmp.WeightingPotential(p[0], p[1], 0., "strip");
    maxdl = std::max(maxdl,
                     std::fabs(pix.WeightingPotential(p[0], p[1], 0., "pixel") -
                               w0));
    maxdo = std::max(maxdo,
                     std::fabs(cx.WeightingPotential(p[1], p[0], 0., "strip") -
                               w0));
    maxdo = std::max(
        maxdo, std::fabs(cy2.WeightingPotential(p[0], gap - p[1], 0., "strip") -
                         w0));
  }
  // The pixel series is evaluated to a fixed absolute accuracy (1.e-5).
  EXPECT_LE(maxdl, 1.e-4);
  EXPECT_LE(maxdo, 1.e-12);
}

/// Dipole terms: enabling them must reduce the variation of the
/// potential along the wire surfaces (which is of first order in the
/// wire radius without them), and the field must remain consistent
/// with the potential gradient.
void TestDipoleTerms() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);
  constexpr double rw = 0.05;

  // Cell types A00 (with plane), B1X, B2X and B2Y.
  const std::vector<std::function<void(ComponentAnalyticField&)> > builders = {
      [](ComponentAnalyticField& c) {
        c.AddPlaneX(-1., 0.);
        c.AddWire(0., 1., 2 * rw, 2000., "a");
        c.AddWire(0.4, 1., 2 * rw, -500., "b");
      },
      [](ComponentAnalyticField& c) {
        c.AddWire(0., 1., 2 * rw, 2000., "a");
        c.AddWire(0.4, 1., 2 * rw, -500., "b");
        c.SetPeriodicityX(2.);
      },
      [](ComponentAnalyticField& c) {
        c.AddPlaneX(-1., 0.);
        c.AddPlaneX(2., 0.);
        c.AddWire(0., 1., 2 * rw, 2000., "a");
        c.AddWire(0.4, 1., 2 * rw, -500., "b");
      },
      [](ComponentAnalyticField& c) {
        c.AddPlaneY(0., 0.);
        c.AddPlaneY(2., 0.);
        c.AddWire(0., 1., 2 * rw, 2000., "a");
        c.AddWire(0.4, 1., 2 * rw, -500., "b");
      }};
  const std::vector<std::string> names = {"A00", "B1X", "B2X", "B2Y"};
  for (size_t k = 0; k < builders.size(); ++k) {
    double dev[2] = {0., 0.};
    double maxg = 0.;
    for (int dip = 0; dip < 2; ++dip) {
      ComponentAnalyticField cmp;
      cmp.SetMedium(&gas);
      builders[k](cmp);
      if (dip > 0) cmp.EnableDipoleTerms();
      // Variation of the potential along the surface of wire a.
      for (int i = 0; i < 36; ++i) {
        const double phi = i * TwoPi / 36.;
        double ex = 0., ey = 0., ez = 0., v = 0.;
        Medium* m = nullptr;
        int st = 0;
        cmp.ElectricField(rw * cos(phi), 1. + rw * sin(phi), 0., ex, ey, ez,
                          v, m, st);
        dev[dip] = std::max(dev[dip], std::fabs(v - 2000.));
      }
      if (dip == 0) continue;
      // Consistency of field and potential.
      constexpr double h = 1.e-6;
      for (const auto& p : std::vector<std::array<double, 2> >{
               {0.2, 1.2}, {-0.3, 0.7}}) {
        double ex = 0., ey = 0., ez = 0., v = 0., v1 = 0., v2 = 0., d = 0.;
        Medium* m = nullptr;
        int st = 0;
        cmp.ElectricField(p[0], p[1], 0., ex, ey, ez, v, m, st);
        cmp.ElectricField(p[0] + h, p[1], 0., d, d, d, v1, m, st);
        cmp.ElectricField(p[0] - h, p[1], 0., d, d, d, v2, m, st);
        maxg = std::max(maxg, std::fabs(ex + (v1 - v2) / (2 * h)));
        cmp.ElectricField(p[0], p[1] + h, 0., d, d, d, v1, m, st);
        cmp.ElectricField(p[0], p[1] - h, 0., d, d, d, v2, m, st);
        maxg = std::max(maxg, std::fabs(ey + (v1 - v2) / (2 * h)));
      }
    }
    std::cout << "DipoleTerms: " << names[k] << ": surface variation "
              << dev[0] << " -> " << dev[1] << " V, field consistency "
              << maxg << ".\n";
    // The dipole terms must improve the boundary conditions.
    EXPECT_LE(dev[1], 0.5 * dev[0]);
    EXPECT_LE(maxg, 1.e-4);
  }
}

/// Polar cells: coaxial capacitor against the analytic solution, and
/// weighting potentials of a periodic ring of wires between two
/// circular planes (exact single-wire readout when the number of cell
/// copies equals the number of phi periods).
void TestPolarCell() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  // Coaxial capacitor.
  ComponentAnalyticField coax;
  coax.SetPolarCoordinates();
  coax.SetMedium(&gas);
  coax.AddPlaneR(1., 1000., "inner");
  coax.AddPlaneR(4., 0., "outer");
  double maxdv = 0.;
  for (const double r : {1.2, 2., 3.2}) {
    for (const double phi : {0., 1., 4.}) {
      double ex = 0., ey = 0., ez = 0., v = 0.;
      Medium* m = nullptr;
      int st = 0;
      coax.ElectricField(r * cos(phi), r * sin(phi), 0., ex, ey, ez, v, m, st);
      maxdv = std::max(maxdv, std::fabs(v - 1000. * log(4. / r) / log(4.)));
      const double er = ex * cos(phi) + ey * sin(phi);
      maxdv = std::max(maxdv, std::fabs(er - 1000. / (r * log(4.))));
    }
  }
  std::cout << "PolarCell: coaxial capacitor, max. deviation " << maxdv
            << ".\n";
  EXPECT_LE(maxdv, 1.e-9);

  // Ring of wires (4 phi periods), readout on one wire.
  ComponentAnalyticField cmp;
  cmp.SetPolarCoordinates();
  cmp.SetMedium(&gas);
  cmp.AddPlaneR(1., 0., "inner");
  cmp.AddPlaneR(4., 0., "outer");
  constexpr double rw = 0.01;
  cmp.AddWire(2., 0., 2 * rw, 1500., "s");
  cmp.SetPeriodicityPhi(90.);
  cmp.SetNumberOfCellCopies(4);
  auto w = [&](double r, double phid, const std::string& lbl) {
    return cmp.WeightingPotential(r * cos(phid * DegreeToRad),
                                  r * sin(phid * DegreeToRad), 0., lbl);
  };
  double maxdw = std::fabs(w(2. + rw, 0., "s") - 1.);
  maxdw = std::max(maxdw, std::fabs(w(2. + rw, 90., "s")));
  maxdw = std::max(maxdw, std::fabs(w(2. + rw, 180., "s")));
  maxdw = std::max(maxdw, std::fabs(w(1., 45., "s")));
  double maxds = 0.;
  for (const auto& p : std::vector<std::array<double, 2> >{
           {1.5, 20.}, {3.0, -40.}, {2.5, 130.}}) {
    const double sum = w(p[0], p[1], "s") + w(p[0], p[1], "inner") +
                       w(p[0], p[1], "outer");
    maxds = std::max(maxds, std::fabs(sum - 1.));
  }
  std::cout << "PolarCell: ring, max. BC deviation " << maxdw
            << ", sum rule " << maxds << ".\n";
  EXPECT_LE(maxdw, 1.e-2);
  EXPECT_LE(maxds, 1.e-6);
}

/// Wire sag under gravity alone (uniform load): the profile must be a
/// parabola with maximum sag m g L^2 / (8 T). The Runge-Kutta-Nystrom
/// integration is exact for a constant load, so the agreement should be
/// at the level of the zero-search convergence criterion.
void TestWireSagGravity() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  constexpr double dWire = 30.e-4;
  constexpr double rho = 19.3;
  constexpr double length = 100.;
  constexpr double tension = 50.;
  ComponentAnalyticField cmp;
  cmp.SetMedium(&gas);
  cmp.AddTube(2., 0., 0);
  cmp.AddWire(0., 0., dWire, 1000., "s", length, tension, rho);
  cmp.SetGravity(0., -1., 0.);
  cmp.EnableElectrostaticForce(false);

  // Mass per unit length [kg / cm]; sag = (m g / T) L^2 / 8, and the
  // ratio (m g / T) equals 1000 m / tension.
  const double m = 1.e-3 * rho * Pi * 0.25 * dWire * dWire;
  const double sagAna = (m * 1000. / tension) * length * length / 8.;

  std::vector<double> csag, xsag, ysag;
  double stretch = 0.;
  // First-order estimate.
  if (!EXPECT_TRUE(
          cmp.WireDisplacement(0, false, csag, xsag, ysag, stretch, false))) {
    return;
  }
  EXPECT_NEAR(ysag[0], -sagAna, 1.e-4 * sagAna);
  EXPECT_NEAR(xsag[0], 0., 1.e-12);
  // Detailed calculation.
  if (!EXPECT_TRUE(
          cmp.WireDisplacement(0, true, csag, xsag, ysag, stretch, false))) {
    return;
  }
  double maxdev = 0.;
  const std::size_t nSag = csag.size();
  for (std::size_t i = 0; i < nSag; ++i) {
    const double z = csag[i];
    const double ana = -sagAna * (1. - 4. * z * z / (length * length));
    maxdev = std::max(maxdev, std::fabs(ysag[i] - ana));
    maxdev = std::max(maxdev, std::fabs(xsag[i]));
  }
  std::cout << "WireSagGravity: max. deviation from the parabola "
            << maxdev << " cm.\n";
  EXPECT_LE(maxdev, 1.e-6 * sagAna);
}

/// Wire sag with an (approximately linear) electrostatic restoring force:
/// a charged wire centred between two grounded planes. The equation
/// T u'' = f_g + k u has the analytic solution
/// u(z) = (f_g / k) (cos(q z) / cos(q L / 2) - 1), q = sqrt(k / T),
/// exhibiting the classic electrostatic amplification of the sag.
/// The force constant k is extracted from the force table.
void TestWireSagElectrostatic() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  constexpr double dWire = 30.e-4;
  constexpr double rho = 19.3;
  constexpr double length = 100.;
  constexpr double tension = 10.;
  ComponentAnalyticField cmp;
  cmp.SetMedium(&gas);
  cmp.AddPlaneY(-1., 0.);
  cmp.AddPlaneY(+1., 0.);
  cmp.AddWire(0., 0., dWire, 5000., "s", length, tension, rho);
  cmp.SetGravity(0., -1., 0.);

  std::vector<double> xMap, yMap;
  std::vector<std::vector<double> > fxMap, fyMap;
  if (!EXPECT_TRUE(cmp.ForcesOnWire(0, xMap, yMap, fxMap, fyMap))) return;
  // Extract the force constant.
  const std::size_t ix = xMap.size() / 2;
  const std::size_t iy = yMap.size() / 2;
  const double k = (fyMap[ix][iy + 1] - fyMap[ix][iy - 1]) /
                   (yMap[iy + 1] - yMap[iy - 1]);
  const double tN = 1.e-3 * tension * GravitationalAcceleration;
  const double m = 1.e-3 * rho * Pi * 0.25 * dWire * dWire;
  const double fg = m * GravitationalAcceleration;
  if (!EXPECT_GT(k, 0.)) return;
  const double q = sqrt(k / tN);
  std::vector<double> csag, xsag, ysag;
  double stretch = 0.;
  if (!EXPECT_TRUE(
          cmp.WireDisplacement(0, true, csag, xsag, ysag, stretch, false))) {
    return;
  }
  double maxdev = 0.;
  double maxsag = 0.;
  const std::size_t nSag = csag.size();
  for (std::size_t i = 0; i < nSag; ++i) {
    const double z = csag[i];
    const double ana = (-fg / k) * (cos(q * z) / cos(0.5 * q * length) - 1.);
    maxdev = std::max(maxdev, std::fabs(ysag[i] - ana));
    maxsag = std::max(maxsag, std::fabs(ysag[i]));
  }
  std::cout << "WireSagElectrostatic: sag amplification "
            << 1. / cos(0.5 * q * length) << ", max. rel. deviation "
            << maxdev / maxsag << ".\n";
  // The tolerance is set by the nonlinearity of the force.
  EXPECT_LE(maxdev, 1.e-3 * maxsag);
  // The result should not depend on how the wire is partitioned.
  ComponentAnalyticField cmp2;
  cmp2.SetMedium(&gas);
  cmp2.AddPlaneY(-1., 0.);
  cmp2.AddPlaneY(+1., 0.);
  cmp2.AddWire(0., 0., dWire, 5000., "s", length, tension, rho);
  cmp2.SetGravity(0., -1., 0.);
  // Same total number of integration points as the default (2, 20)
  // partition, so the profiles are evaluated at the same z positions.
  cmp2.SetNumberOfShots(4);
  cmp2.SetNumberOfSteps(12);
  std::vector<double> csag2, xsag2, ysag2;
  if (!EXPECT_TRUE(
          cmp2.WireDisplacement(0, true, csag2, xsag2, ysag2, stretch, false))) {
    return;
  }
  // Same total number of points; compare the profiles.
  double maxdiff = 0.;
  for (std::size_t i = 0; i < nSag; ++i) {
    maxdiff = std::max(maxdiff, std::fabs(ysag2[i] - ysag[i]));
  }
  EXPECT_LE(maxdiff, 1.e-4 * maxsag);
}


/// A wire inside a box of four planes: cell type C3. The potential itself
/// is straightforward to check (boundary conditions, symmetry, and the
/// superposition of the electrode potentials), the weighting potentials of
/// the planes are not -- see the comment below.
void TestBoxCell() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  constexpr double vw = 1000.;
  constexpr double vp = 100.;
  constexpr double lx = 1.;
  constexpr double ly = 0.6;
  ComponentAnalyticField cmp;
  cmp.SetMedium(&gas);
  cmp.AddWire(0., 0., 0.005, vw, "s");
  // The four planes must be at the same potential: two crossing planes at
  // different potentials contradict each other at the corner, and the cell
  // check then removes one of the pairs.
  cmp.AddPlaneX(-lx, vp, "left");
  cmp.AddPlaneX(+lx, vp, "right");
  cmp.AddPlaneY(-ly, vp, "bottom");
  cmp.AddPlaneY(+ly, vp, "top");
  EXPECT_EQUAL(cmp.GetCellType(), std::string("C3 "));
  EXPECT_EQUAL(cmp.GetNumberOfPlanesX(), std::size_t(2));
  EXPECT_EQUAL(cmp.GetNumberOfPlanesY(), std::size_t(2));

  // The planes are at the potential they were given.
  for (const double y : {-0.3, 0., 0.4}) {
    EXPECT_NEAR(cmp.ElectricPotential(-lx, y, 0.), vp, 1.e-6 * vw);
    EXPECT_NEAR(cmp.ElectricPotential(+lx, y, 0.), vp, 1.e-6 * vw);
  }
  for (const double x : {-0.8, 0., 0.5}) {
    EXPECT_NEAR(cmp.ElectricPotential(x, -ly, 0.), vp, 1.e-6 * vw);
    EXPECT_NEAR(cmp.ElectricPotential(x, +ly, 0.), vp, 1.e-6 * vw);
  }

  // The cell is symmetric about both axes, so the solution has to be.
  for (const double x : {0.2, 0.75}) {
    for (const double y : {0.1, 0.45}) {
      const double v = cmp.ElectricPotential(x, y, 0.);
      EXPECT_NEAR(cmp.ElectricPotential(-x, y, 0.), v, 1.e-9 * vw);
      EXPECT_NEAR(cmp.ElectricPotential(x, -y, 0.), v, 1.e-9 * vw);
      EXPECT_NEAR(cmp.ElectricPotential(-x, -y, 0.), v, 1.e-9 * vw);
    }
  }

  // The field is minus the gradient of the potential.
  constexpr double h = 1.e-5;
  double maxdev = 0., scale = 0.;
  for (const double x : {-0.5, 0.2, 0.7}) {
    for (const double y : {-0.2, 0.35}) {
      const auto e = cmp.ElectricField(x, y, 0.);
      const double gx = -(cmp.ElectricPotential(x + h, y, 0.) -
                          cmp.ElectricPotential(x - h, y, 0.)) / (2. * h);
      const double gy = -(cmp.ElectricPotential(x, y + h, 0.) -
                          cmp.ElectricPotential(x, y - h, 0.)) / (2. * h);
      maxdev = std::max(maxdev, std::max(std::abs(e[0] - gx),
                                         std::abs(e[1] - gy)));
      scale = std::max(scale, std::max(std::abs(e[0]), std::abs(e[1])));
    }
  }
  std::cout << "Box cell: largest deviation of E from -grad V " << maxdev
            << " V/cm (field up to " << scale << " V/cm).\n";
  EXPECT_LE(maxdev, 1.e-4 * scale);

  // The weighting potential of the wire is the one the potential is built
  // from: with only the wire biased, V = vw * w.
  double maxdw = 0.;
  for (const double x : {-0.5, 0.2, 0.7}) {
    for (const double y : {-0.2, 0.35}) {
      const double w = cmp.WeightingPotential(x, y, 0., "s");
      const double v = cmp.ElectricPotential(x, y, 0.);
      // The planes contribute vp times the sum of their weighting
      // potentials, which is 1 - w if the potentials add up.
      maxdw = std::max(maxdw, std::abs(v - (vw * w + vp * (1. - w))));
    }
  }
  std::cout << "Box cell: largest deviation of the potential from "
            << "vw * w + vp * (1 - w): " << maxdw << " V.\n";
  EXPECT_LE(maxdw, 1.e-6 * vw);

  // The weighting potentials of all electrodes add up to one: with every
  // electrode at one volt the potential is one volt everywhere. In a box
  // this is a check of how the unit potential is shared between the four
  // sides, which is where the four-plane cell used to count it twice (each
  // pair of planes was given the ramp of a two-plane cell, so the four
  // together added up to twice what they should).
  for (const double x : {-0.5, 0.2, 0.7}) {
    for (const double y : {-0.2, 0.35}) {
      double sum = cmp.WeightingPotential(x, y, 0., "s");
      for (const char* l : {"left", "right", "bottom", "top"}) {
        sum += cmp.WeightingPotential(x, y, 0., l);
      }
      EXPECT_NEAR(sum, 1., 1.e-6);
    }
  }

  // The box is symmetric, so the weighting potential of one wall is that of
  // the opposite wall, reflected.
  for (const double x : {0.15, 0.6}) {
    for (const double y : {0.1, 0.45}) {
      EXPECT_NEAR(cmp.WeightingPotential(x, y, 0., "left"),
                  cmp.WeightingPotential(-x, y, 0., "right"), 1.e-9);
      EXPECT_NEAR(cmp.WeightingPotential(x, y, 0., "bottom"),
                  cmp.WeightingPotential(x, -y, 0., "top"), 1.e-9);
    }
  }

  // The weighting field of a plane is minus the gradient of its weighting
  // potential.
  double maxdwf = 0., wscale = 0.;
  for (const char* l : {"left", "bottom"}) {
    for (const double x : {-0.4, 0.3}) {
      for (const double y : {-0.25, 0.2}) {
        double wx = 0., wy = 0., wz = 0.;
        cmp.WeightingField(x, y, 0., wx, wy, wz, l);
        const double gx = -(cmp.WeightingPotential(x + h, y, 0., l) -
                            cmp.WeightingPotential(x - h, y, 0., l)) / (2. * h);
        const double gy = -(cmp.WeightingPotential(x, y + h, 0., l) -
                            cmp.WeightingPotential(x, y - h, 0., l)) / (2. * h);
        maxdwf = std::max(maxdwf, std::max(std::abs(wx - gx),
                                           std::abs(wy - gy)));
        wscale = std::max(wscale, std::max(std::abs(wx), std::abs(wy)));
      }
    }
  }
  std::cout << "Box cell: largest deviation of the weighting field from "
            << "-grad w " << maxdwf << " /cm (field up to " << wscale
            << " /cm).\n";
  EXPECT_LE(maxdwf, 1.e-4 * wscale);
}

/// A wire inside a polygonal tube: cell type D3. The boundary condition is
/// imposed on a finite set of points, so it is satisfied at the corners and
/// approximately in between; what has to hold exactly is the symmetry of
/// the arrangement and that the solution is a field at all.
void TestPolygonalTube() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);

  constexpr double vw = 1000.;
  constexpr double rt = 1.;
  double previous = 0.;
  double previousRipple = 0.;
  for (const int n : {3, 4, 6, 8}) {
    ComponentAnalyticField cmp;
    cmp.SetMedium(&gas);
    cmp.AddWire(0., 0., 0.01, vw, "s");
    cmp.AddTube(rt, 0., n, "tube");
    EXPECT_EQUAL(cmp.GetCellType(), std::string("D3 "));

    // The corners of the polygon are at the radius the tube was given, and
    // the potential vanishes there.
    const double alpha = Pi / n;
    double maxCorner = 0., maxEdge = 0.;
    for (int i = 0; i < n; ++i) {
      const double phi = 2. * alpha * i;
      maxCorner = std::max(maxCorner, std::abs(cmp.ElectricPotential(
          rt * cos(phi), rt * sin(phi), 0.)));
      // Points along the edge between two corners.
      for (const double f : {0.25, 0.5, 0.75}) {
        const double phiEdge = phi + 2. * alpha * f - alpha;
        const double r = rt * cos(alpha) / cos(phiEdge - phi);
        maxEdge = std::max(maxEdge, std::abs(cmp.ElectricPotential(
            r * cos(phiEdge), r * sin(phiEdge), 0.)));
      }
    }
    // The rotational symmetry of the polygon.
    double maxAsym = 0.;
    const double vRef = cmp.ElectricPotential(0.4, 0., 0.);
    for (int i = 1; i < n; ++i) {
      const double phi = 2. * alpha * i;
      maxAsym = std::max(maxAsym, std::abs(
          cmp.ElectricPotential(0.4 * cos(phi), 0.4 * sin(phi), 0.) - vRef));
    }
    std::cout << "Polygonal tube with " << n << " sides: V(r = 0.4) = "
              << vRef << " V, at the corners " << maxCorner
              << " V, along the edges " << maxEdge << " V, asymmetry "
              << maxAsym << " V.\n";
    EXPECT_LE(maxCorner, 1.e-6 * vw);
    // The boundary condition is imposed at a finite number of points; in
    // between, the wall is not exactly at its potential. The ripple is
    // largest for the triangle (about 5 % of the wire potential) and
    // decreases with the number of sides (3, 1.5 and 0.9 % for the square,
    // the hexagon and the octagon).
    EXPECT_LE(maxEdge, 0.05 * vw);
    if (previousRipple > 0.) EXPECT_LT(maxEdge, previousRipple);
    previousRipple = maxEdge;
    EXPECT_LE(maxAsym, 1.e-6 * vw);
    // The wider the polygon, the closer the wall, ... in the sense that
    // more sides means a larger enclosed area and a higher potential at a
    // given radius.
    EXPECT_GT(vRef, previous);
    previous = vRef;

    // The solution is harmonic: the discrete Laplacian vanishes.
    constexpr double h = 1.e-3;
    double maxLaplace = 0.;
    for (const double x : {0.2, 0.4}) {
      for (const double y : {0., 0.15}) {
        maxLaplace = std::max(maxLaplace, std::abs(
            (cmp.ElectricPotential(x + h, y, 0.) +
             cmp.ElectricPotential(x - h, y, 0.) +
             cmp.ElectricPotential(x, y + h, 0.) +
             cmp.ElectricPotential(x, y - h, 0.) -
             4. * cmp.ElectricPotential(x, y, 0.)) / (h * h)));
      }
    }
    EXPECT_LE(maxLaplace, 10.);
  }
  // With eight sides the potential is still well below that of a round tube
  // of the same radius, which is the limit of many sides.
  ComponentAnalyticField round;
  round.SetMedium(&gas);
  round.AddWire(0., 0., 0.01, vw, "s");
  round.AddTube(rt, 0., 0, "tube");
  const double vRound = round.ElectricPotential(0.4, 0., 0.);
  std::cout << "Round tube of the same radius: V(r = 0.4) = " << vRound
            << " V.\n";
  EXPECT_GT(vRound, previous);
}

/// A weighting potential that could not be computed reads as zero, as it
/// does in every other component, and the reason is given once. A point
/// outside the cell is a different statement and keeps the negative value
/// that Sensor uses to skip a drift-line segment.
void TestUnavailableWeightingPotential() {
  std::cout << "Unavailable weighting potentials:\n";
  // A cell that cannot be set up (at least two elements are needed).
  ComponentAnalyticField rejected;
  rejected.AddWire(0., 0., 0.01, 1000., "s");
  // The first attempt says why it failed; a second one must not repeat it
  // (nor do the work again).
  std::ostringstream first, second;
  auto* buf = std::cerr.rdbuf(first.rdbuf());
  const double w0 = rejected.WeightingPotential(0.2, 0.1, 0., "s");
  std::cerr.rdbuf(second.rdbuf());
  const double w1 = rejected.WeightingPotential(0.2, 0.1, 0., "s");
  std::cerr.rdbuf(buf);
  EXPECT_NEAR(w0, 0., 1.e-12);
  EXPECT_NEAR(w1, 0., 1.e-12);
  EXPECT_FALSE(first.str().empty());
  EXPECT_TRUE(second.str().empty());
  // A change of the configuration makes another attempt worthwhile.
  rejected.AddTube(2., 0., 0, "t");
  const double w2 = rejected.WeightingPotential(0.2, 0.1, 0., "s");
  std::cout << "  after completing the cell: " << w2 << "\n";
  EXPECT_GT(w2, 0.);

  // Same answer if there are no readout groups at all.
  ComponentAnalyticField unlabelled;
  unlabelled.AddTube(2., 0., 0);
  unlabelled.AddWire(0., 0., 0.01, 1000.);
  EXPECT_NEAR(unlabelled.WeightingPotential(0.2, 0.1, 0., "s"), 0., 1.e-12);

  // Behind a plane there is no weighting potential, which is not the same
  // thing as one that is zero: it comes back as NaN, and Sensor says the
  // same (it used to clamp the value to zero).
  ComponentAnalyticField planes;
  planes.AddPlaneX(0., 0., "s");
  planes.AddPlaneX(1., 100.);
  EXPECT_NEAR(planes.WeightingPotential(0.4, 0., 0., "s"), 0.6, 1.e-6);
  EXPECT_TRUE(std::isnan(planes.WeightingPotential(-0.1, 0., 0., "s")));
  Sensor sensor;
  sensor.AddComponent(&planes);
  sensor.AddElectrode(&planes, "s");
  EXPECT_NEAR(sensor.WeightingPotential(0.4, 0., 0., "s"), 0.6, 1.e-6);
  EXPECT_TRUE(std::isnan(sensor.WeightingPotential(-0.1, 0., 0., "s")));

  // An electron drifting from x = 0.9 to the cathode at x = 0 induces
  // q (w(0) - w(0.9)) = -0.9. If its last point overshoots the plane,
  // the step is skipped; reading the weighting potential there as zero
  // would instead reverse the sign and report +0.1.
  sensor.NewSignal();
  sensor.AddInducedCharge(-1., 0.9, 0., 0., 1.e-9, 0., 0.);
  const double qInside = sensor.GetInducedCharge("s");
  sensor.ClearSignal();
  sensor.NewSignal();
  sensor.AddInducedCharge(-1., 0.9, 0., 0., -1.e-9, 0., 0.);
  const double qOutside = sensor.GetInducedCharge("s");
  std::cout << "  induced charge: " << qInside << " (last point inside), "
            << qOutside << " (outside).\n";
  EXPECT_NEAR(qInside, -0.9, 1.e-6);
  EXPECT_NEAR(qOutside, 0., 1.e-12);
}

}  // namespace

/// An element added with a label is a readout group already: the weighting
/// field of that label is available without AddReadout being called. The
/// tests below rely on this, so it is pinned here rather than assumed.
void TestReadoutRegistration() {
  std::cout << "Readout registration:\n";
  auto build = [](ComponentAnalyticField& cmp, const std::string& label) {
    cmp.AddTube(1., 0., 0, "tube");
    cmp.AddWire(0., 0., 0.01, 1000., label);
  };
  // Labelled, without AddReadout.
  ComponentAnalyticField implicitly;
  build(implicitly, "s");
  const auto labels = implicitly.GetElectrodeLabels();
  EXPECT_TRUE(std::find(labels.begin(), labels.end(), "s") != labels.end());
  const double w = implicitly.WeightingPotential(0.3, 0.2, 0., "s");
  std::cout << "  without AddReadout: " << w << "\n";
  EXPECT_GT(std::abs(w), 0.);

  // Asking for it explicitly must make no difference.
  ComponentAnalyticField explicitly;
  build(explicitly, "s");
  explicitly.AddReadout("s", true);
  EXPECT_NEAR(explicitly.WeightingPotential(0.3, 0.2, 0., "s"), w, 1.e-12);

  // A label the cell does not have induces nothing, and an element added
  // without one creates no readout group.
  EXPECT_NEAR(implicitly.WeightingPotential(0.3, 0.2, 0., "nope"), 0., 1.e-12);
  ComponentAnalyticField unlabelled;
  unlabelled.AddTube(1., 0., 0);
  unlabelled.AddWire(0., 0., 0.01, 1000.);
  EXPECT_TRUE(unlabelled.GetElectrodeLabels().empty());
}

int main() {
  TestReadoutRegistration();
  TestUnavailableWeightingPotential();
  TestTube();
  TestNoPlanes();
  TestWireSignals();
  TestPeriodicWireSignals();
  TestPeriodicPlaneSignals();
  TestNaturalPeriodicSignals();
  TestDoublyPeriodicFields();
  TestStripPixelSignals();
  TestDipoleTerms();
  TestPolarCell();
  TestBoxCell();
  TestPolygonalTube();
  TestWireSagGravity();
  TestWireSagElectrostatic();
  return TEST_SUMMARY("AnalyticField.test");
}
