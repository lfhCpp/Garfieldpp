// Generation of the induced signal: does a moving charge produce the right
// current on the electrode?
//
// A charge carrier crossing the gap of a parallel-plate cell must induce
// exactly one elementary charge on the readout electrode, whichever class
// transports it and whichever route is taken to compute the signal. The
// drift is a real calculation, run through DriftLineRKF and AvalancheMC,
// because what is under test is precisely that those classes hand the
// Sensor the right thing. The second test is about the step after that --
// how the Sensor distributes a drift line over the signal bins -- and hands
// it a drift line point by point, so that the expected binning is known.
//
// What the Sensor then does with the signal -- keeping the contributions of
// the individual carriers in step, convolution, delay-and-subtract -- is the
// subject of SignalProcessing.test, which induces its signals by hand
// instead of transporting anything.

#include <array>
#include <limits>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/AvalancheMC.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/ComponentUser.hh"
#include "Garfield/DriftLineRKF.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

namespace {

/// Charge conservation: a single electron crossing a parallel-plate gap
/// induces exactly one elementary charge, whichever route is taken to compute
/// the signal -- weighting potential or weighting field, with or without
/// averaging over the time bins -- and whatever the binning. The electron is
/// released part way into a bin, so that the first and the last bin of the
/// drift line are only partly covered. That is where the averaging over a bin
/// is easiest to get wrong, and the error grows as fewer bins carry the
/// signal, so the binning is varied over a wide range.
void TestChargeConservation() {
  constexpr double gap = 0.1;       // Distance between the plates [cm].
  constexpr double vDrift = 1.e-3;  // Drift speed [cm/ns], 100 ns transit.
  constexpr double tStart = 0.37;   // Not on a bin boundary.

  // Constant drift velocity, so that the transit time is known.
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);
  constexpr std::size_t nE = 10;
  gas.SetFieldGrid(100., 100.e3, nE, true);
  for (std::size_t i = 0; i < nE; ++i) {
    gas.SetElectronVelocityE(i, 0, 0, vDrift);
  }
  ComponentConstant cmp;
  cmp.SetMedium(&gas);
  cmp.SetArea(-1., -1., -0.5 * gap, 1., 1., 0.5 * gap);
  // Electrons drift towards +z.
  cmp.SetElectricField(0., 0., -1000.);
  // Weighting field of the plate at +z and the matching potential: zero at
  // the plate the electron starts from, one at the plate it arrives at.
  cmp.SetWeightingField(0., 0., -1. / gap, "readout");
  cmp.SetWeightingPotential(0., 0., -0.5 * gap, 0.);

  const double expected = -ElementaryCharge;
  // The two routes discretise differently; a per mille is plenty.
  constexpr double tol = 1.e-3;
  const std::vector<double> tSteps = {0.5, 5., 25.};

  auto collect = [&](Sensor& sensor, const std::size_t n, const double dt) {
    double q = 0.;
    for (std::size_t i = 0; i < n; ++i) q += sensor.GetSignal("readout", i);
    return q * dt;
  };
  auto check = [&](const std::string& what, const double q) {
    std::cout << what << ": q / e = " << q / expected << "\n";
    EXPECT_CLOSE(q, expected, tol);
  };

  for (const double dt : tSteps) {
    const std::size_t n = std::size_t((tStart + gap / vDrift) / dt) + 4;
    // DriftLineRKF, weighting potential. The averaging order does not enter
    // here; the signal follows the change of the potential.
    {
      Sensor sensor;
      sensor.AddComponent(&cmp);
      sensor.AddElectrode(&cmp, "readout");
      sensor.SetTimeWindow(0., dt, n);
      DriftLineRKF drift(&sensor);
      drift.UseWeightingPotential(true);
      drift.DriftElectron(0., 0., -0.5 * gap, tStart);
      check("RKF/potential, tStep " + std::to_string(dt),
            collect(sensor, n, dt));
    }
    // DriftLineRKF, weighting field, over a range of averaging orders.
    for (const std::size_t navg : {0, 1, 2, 4}) {
      Sensor sensor;
      sensor.AddComponent(&cmp);
      sensor.AddElectrode(&cmp, "readout");
      sensor.SetTimeWindow(0., dt, n);
      DriftLineRKF drift(&sensor);
      drift.UseWeightingPotential(false);
      drift.SetSignalAveragingOrder(navg);
      drift.DriftElectron(0., 0., -0.5 * gap, tStart);
      check("RKF/field, tStep " + std::to_string(dt) + ", navg " +
                std::to_string(navg),
            collect(sensor, n, dt));
    }
    // AvalancheMC, both routes. Diffusion, attachment and multiplication are
    // switched off, so that exactly one electron crosses the gap.
    for (const bool usePotential : {true, false}) {
      Sensor sensor;
      sensor.AddComponent(&cmp);
      sensor.AddElectrode(&cmp, "readout");
      sensor.SetTimeWindow(0., dt, n);
      AvalancheMC drift(&sensor);
      drift.SetDistanceSteps(1.e-3);
      drift.EnableDiffusion(false);
      drift.EnableAttachment(false);
      drift.EnableMultiplication(false);
      drift.UseWeightingPotential(usePotential);
      drift.DriftElectron(0., 0., -0.5 * gap, tStart);
      check(std::string("MC/") + (usePotential ? "potential" : "field") +
                ", tStep " + std::to_string(dt),
            collect(sensor, n, dt));
    }
  }
}

/// The charge induced in a signal bin is fixed by the weighting potential at
/// the two ends of the piece of drift line that falls in the bin: what the
/// points in between contribute telescopes away. The Sensor makes use of
/// that - it evaluates the weighting potential only at the ends of a run of
/// steps that share a bin - so the binned signal must not depend on how
/// finely the drift line is sampled, and the number of evaluations must not
/// grow with the number of points.
void TestBinnedInducedCharge() {
  constexpr double gap = 0.2;
  const std::string label = "pad";
  constexpr double tStep = 1.;
  constexpr std::size_t nb = 20;
  // Weighting potential of a parallel-plate geometry, counting its calls.
  std::size_t nCalls = 0;
  ComponentUser cmp;
  cmp.SetWeightingPotential(
      [&nCalls](const double, const double y, const double) {
        ++nCalls;
        return 1. - y / gap;
      },
      label);
  Sensor sensor;
  sensor.AddElectrode(&cmp, label);
  sensor.SetTimeWindow(0., tStep, nb);

  // A carrier crossing the gap at constant speed, released between two bin
  // boundaries and arriving between two others.
  constexpr double t0 = 2.3;
  constexpr double tTransit = 15.;
  auto drift = [&](const std::size_t ns, std::vector<double>& ts,
                   std::vector<std::array<double, 3> >& xs) {
    ts.assign(ns, 0.);
    xs.assign(ns, {0., 0., 0.});
    for (std::size_t i = 0; i < ns; ++i) {
      const double f = double(i) / (ns - 1);
      ts[i] = t0 + f * tTransit;
      xs[i] = {0., gap * (1. - f), 0.};
    }
  };
  // Charge per bin, in units of the elementary charge.
  auto charges = [&]() {
    std::vector<double> q(nb, 0.);
    for (std::size_t j = 0; j < nb; ++j) {
      q[j] = sensor.GetSignal(label, j) * tStep / ElementaryCharge;
    }
    return q;
  };
  // The weighting potential grows linearly with time along this drift line,
  // so the charge in a bin is minus the fraction of the transit time the
  // carrier spends in it.
  std::vector<double> expected(nb, 0.);
  for (std::size_t j = 0; j < nb; ++j) {
    const double lo = std::max(j * tStep, t0);
    const double hi = std::min((j + 1) * tStep, t0 + tTransit);
    if (hi > lo) expected[j] = -(hi - lo) / tTransit;
  }

  std::vector<double> ts;
  std::vector<std::array<double, 3> > xs;
  for (const std::size_t ns : {4, 40, 4000}) {
    drift(ns, ts, xs);
    sensor.ClearSignal();
    nCalls = 0;
    sensor.AddSignalWeightingPotential(-1., ts, xs);
    const auto q = charges();
    double worst = 0.;
    for (std::size_t j = 0; j < nb; ++j) {
      worst = std::max(worst, fabs(q[j] - expected[j]));
    }
    std::cout << "    " << ns << " points: largest deviation " << worst
              << ", " << nCalls << " weighting-potential evaluations\n";
    EXPECT_NEAR(worst, 0., 1.e-12);
    // Two evaluations per bin the drift line touches, give or take the ends.
    const std::size_t nTouched =
        std::size_t((t0 + tTransit) / tStep) - std::size_t(t0 / tStep) + 1;
    EXPECT_TRUE(nCalls <= 2 * nTouched + 2);
  }

  // A drift line shorter than one bin - the case of a microscopic avalanche -
  // needs the two ends and nothing else.
  const std::size_t ns = 1000;
  ts.assign(ns, 0.);
  xs.assign(ns, {0., 0., 0.});
  for (std::size_t i = 0; i < ns; ++i) {
    const double f = double(i) / (ns - 1);
    ts[i] = 3.1 + 0.3 * f;
    xs[i] = {0., gap * (1. - 0.05 * f), 0.};
  }
  sensor.ClearSignal();
  nCalls = 0;
  sensor.AddSignalWeightingPotential(-1., ts, xs);
  std::cout << "    " << ns << " points within one bin: " << nCalls
            << " weighting-potential evaluations\n";
  EXPECT_EQUAL(nCalls, std::size_t(2));
  EXPECT_NEAR(sensor.GetSignal(label, 3) * tStep / ElementaryCharge, -0.05,
              1.e-12);

  // A charge that changes along the drift line cannot be telescoped: each
  // step then carries its own weight and has to be evaluated.
  std::vector<double> qs(ns, 0.);
  for (std::size_t i = 0; i < ns; ++i) qs[i] = 1. + double(i) / ns;
  double sum = 0.;
  for (std::size_t i = 0; i < ns - 1; ++i) {
    sum -= 0.5 * (qs[i] + qs[i + 1]) * 0.05 / (ns - 1);
  }
  sensor.ClearSignal();
  nCalls = 0;
  sensor.AddSignalWeightingPotential(-1., ts, xs, qs);
  EXPECT_NEAR(sensor.GetSignal(label, 3) * tStep / ElementaryCharge, sum,
              1.e-12);
  EXPECT_TRUE(nCalls >= ns - 1);

  // Steps with an end outside the region where the weighting potential is
  // defined are skipped, whether or not they are merged with their
  // neighbours. Here the drift line starts above the anode: the induced
  // charge is the one of the part that lies inside.
  ComponentUser cmpBounded;
  cmpBounded.SetWeightingPotential(
      [](const double, const double y, const double) {
        return y > gap ? std::numeric_limits<double>::quiet_NaN()
                       : 1. - y / gap;
      },
      label);
  Sensor bounded;
  bounded.AddElectrode(&cmpBounded, label);
  bounded.SetTimeWindow(0., tStep, nb);
  ts.assign(ns, 0.);
  xs.assign(ns, {0., 0., 0.});
  for (std::size_t i = 0; i < ns; ++i) {
    const double f = double(i) / (ns - 1);
    ts[i] = 3.1 + 0.3 * f;
    // Starts at 1.2 gap, ends at 0.2 gap; the first fifth is outside.
    xs[i] = {0., gap * (1.2 - f), 0.};
  }
  bounded.AddSignalWeightingPotential(-1., ts, xs);
  // The first point at or below the anode is where the signal starts.
  std::size_t iIn = 0;
  while (xs[iIn][1] > gap) ++iIn;
  const double q0 = 1. - xs[iIn][1] / gap;
  const double q1 = 1. - xs[ns - 1][1] / gap;
  EXPECT_NEAR(bounded.GetSignal(label, 3) * tStep / ElementaryCharge,
              -(q1 - q0), 1.e-12);
}

/// The weighting-field route has to bin a drift line the same way as the
/// weighting-potential route, and it has to cope with a drift line that
/// reaches outside the time window: the bins it would fill there do not
/// exist, and the ones that do must be filled correctly.
void TestWeightingFieldBinning() {
  constexpr double gap = 0.2;
  constexpr double tStep = 1.;
  constexpr std::size_t nb = 20;
  const std::string label = "pad";
  // Uniform weighting field, so that a carrier moving at constant speed
  // induces a constant current.
  ComponentUser cmp;
  cmp.SetWeightingField(
      [](const double, const double, const double, double& wx, double& wy,
         double& wz) {
        wx = 0.;
        wy = 1. / gap;
        wz = 0.;
      },
      label);
  Sensor sensor;
  sensor.AddElectrode(&cmp, label);
  sensor.SetTimeWindow(0., tStep, nb);

  // Sample a drift line crossing the gap between t0 and t0 + tTransit.
  auto drift = [&](const double t0, const double tTransit,
                   const std::size_t ns, std::vector<double>& ts,
                   std::vector<std::array<double, 3> >& xs) {
    ts.assign(ns, 0.);
    xs.assign(ns, {0., 0., 0.});
    for (std::size_t i = 0; i < ns; ++i) {
      const double f = double(i) / (ns - 1);
      ts[i] = t0 + f * tTransit;
      xs[i] = {0., gap * (1. - f), 0.};
    }
  };
  // Charge per bin, in units of the elementary charge.
  auto charges = [&]() {
    std::vector<double> q(nb, 0.);
    for (std::size_t j = 0; j < nb; ++j) {
      q[j] = sensor.GetSignal(label, j) * tStep / ElementaryCharge;
    }
    return q;
  };
  // The current is constant, so a bin collects the fraction of the transit
  // time that falls inside it. Bins outside the window are dropped.
  auto expect = [&](const double t0, const double tTransit) {
    std::vector<double> q(nb, 0.);
    for (std::size_t j = 0; j < nb; ++j) {
      const double lo = std::max(j * tStep, t0);
      const double hi = std::min((j + 1) * tStep, t0 + tTransit);
      if (hi > lo) q[j] = -(hi - lo) / tTransit;
    }
    return q;
  };

  std::vector<double> ts;
  std::vector<std::array<double, 3> > xs;
  // Inside the window; before it; after it; and across both edges. The two
  // drift lines outside the window are sampled finely enough for their steps
  // to stay within one bin, which is the case that used to be filled without
  // checking the bin number.
  const std::vector<std::array<double, 2> > cases = {
      {2.3, 15.}, {-100., 1.}, {100., 1.}, {-5., 30.}};
  for (const auto& c : cases) {
    for (const std::size_t ns : {50, 2000}) {
      drift(c[0], c[1], ns, ts, xs);
      sensor.ClearSignal();
      sensor.AddSignalWeightingField(-1., ts, xs, false);
      const auto q = charges();
      const auto ref = expect(c[0], c[1]);
      double worst = 0.;
      for (std::size_t j = 0; j < nb; ++j) {
        worst = std::max(worst, fabs(q[j] - ref[j]));
      }
      std::cout << "    t0 = " << c[0] << ", transit " << c[1] << " ns, " << ns
                << " points: largest deviation " << worst << "\n";
      EXPECT_NEAR(worst, 0., 1.e-12);
    }
  }
}

/// The delayed part of the signal, induced through the delayed weighting
/// potential. Whatever the binning, the delayed charge a drift line induces
/// in total is fixed by the delayed weighting potential at its two ends,
/// evaluated at the largest delay time.
void TestDelayedInducedCharge() {
  constexpr double gap = 0.2;
  constexpr double tStep = 1.;
  constexpr std::size_t nb = 60;
  constexpr double tau = 5.;
  const std::string label = "pad";
  // Half of the weight of this electrode is picked up with a delay.
  auto wd = [](const double y, const double t) {
    return 0.5 * (1. - y / gap) * (1. - exp(-t / tau));
  };
  ComponentUser cmp;
  cmp.SetWeightingPotential(
      [](const double, const double y, const double) { return 1. - y / gap; },
      label);
  cmp.SetDelayedWeightingPotential(
      [&wd](const double, const double y, const double, const double t) {
        return wd(y, t);
      },
      label);
  const std::vector<double> dtimes = {0., 1., 2., 5., 10.};
  cmp.SetDelayedSignalTimes(dtimes);
  Sensor sensor;
  sensor.AddElectrode(&cmp, label);
  sensor.SetTimeWindow(0., tStep, nb);
  sensor.EnableDelayedSignal(true);

  constexpr double t0 = 2.3;
  constexpr double tTransit = 15.;
  for (const std::size_t ns : {20, 500}) {
    std::vector<double> ts(ns);
    std::vector<std::array<double, 3> > xs(ns);
    for (std::size_t i = 0; i < ns; ++i) {
      const double f = double(i) / (ns - 1);
      ts[i] = t0 + f * tTransit;
      xs[i] = {0., gap * (1. - f), 0.};
    }
    sensor.ClearSignal();
    sensor.AddSignalWeightingPotential(-1., ts, xs);
    double qd = 0., qt = 0.;
    for (std::size_t j = 0; j < nb; ++j) {
      qd += sensor.GetDelayedSignal(label, j) * tStep / ElementaryCharge;
      qt += sensor.GetSignal(label, j) * tStep / ElementaryCharge;
    }
    // The last delay time is well inside the window, so nothing is clipped.
    const double expected = -(wd(0., dtimes.back()) - wd(gap, dtimes.back()));
    std::cout << "    " << ns << " points: delayed charge " << qd
              << ", expected " << expected << ", total " << qt << "\n";
    EXPECT_NEAR(qd, expected, 1.e-12);
    // The prompt part is one elementary charge, as always.
    EXPECT_NEAR(qt - qd, -1., 1.e-12);
  }
}


/// A drift line that starts before the time window: the part before the
/// window must not contribute. The bin a time belongs to is floored, not
/// truncated -- truncation puts the last bin width before the window into
/// bin 0, and makes the bin edges the crossing steps are split at wrong.
/// The steps are deliberately of unequal duration: with equal steps the two
/// errors cancel and nothing shows.
void TestTimeWindowClipping() {
  constexpr double gap = 0.2;
  constexpr double tStep = 1.;
  constexpr std::size_t nb = 5;
  const std::string label = "pad";
  ComponentUser cmp;
  cmp.SetWeightingPotential(
      [](const double, const double y, const double) { return 1. - y / gap; },
      label);
  // Uniform weighting field matching that potential.
  cmp.SetWeightingField(
      [](const double, const double, const double, double& wx, double& wy,
         double& wz) {
        wx = 0.;
        wy = 1. / gap;
        wz = 0.;
      },
      label);

  // Times relative to the start of the window, and the expected charge per
  // bin. The carrier crosses the gap in five steps of equal length, so each
  // step induces a fifth of an elementary charge; the steps take unequal
  // times. Only what happens after the start of the window counts: three
  // quarters of the step from -0.1 to 0.3, and all of the last one.
  const std::vector<std::vector<double> > lines = {
      {-1.4, -0.9, -0.5, -0.1, 0.3, 0.9},  // across the start of the window
      {-0.9, -0.7, -0.5, -0.3, -0.2, -0.1},  // within one bin width before it
      {-4.4, -3.9, -3.5, -3.1, -2.7, -2.1},  // further before it
      {6.1, 6.3, 6.5, 6.7, 6.8, 6.9}};       // after the end of the window
  const std::vector<double> expected0 = {-(0.2 * 0.75 + 0.2), 0., 0., 0.};

  for (const double tStart : {0., 3.}) {
    Sensor sensor;
    sensor.AddElectrode(&cmp, label);
    sensor.SetTimeWindow(tStart, tStep, nb);
    for (std::size_t iLine = 0; iLine < lines.size(); ++iLine) {
      const std::size_t ns = lines[iLine].size();
      std::vector<double> ts(ns);
      std::vector<std::array<double, 3> > xs(ns);
      for (std::size_t i = 0; i < ns; ++i) {
        ts[i] = tStart + lines[iLine][i];
        xs[i] = {0., gap * (1. - double(i) / (ns - 1)), 0.};
      }
      for (const bool usePotential : {true, false}) {
        sensor.ClearSignal();
        if (usePotential) {
          sensor.AddSignalWeightingPotential(-1., ts, xs);
        } else {
          sensor.AddSignalWeightingField(-1., ts, xs, false);
        }
        std::vector<double> q(nb, 0.);
        for (std::size_t j = 0; j < nb; ++j) {
          q[j] = sensor.GetSignal(label, j) * tStep / ElementaryCharge;
        }
        std::cout << "    tStart " << tStart << ", line " << iLine << ", "
                  << (usePotential ? "potential" : "field    ") << ": bin 0 = "
                  << q[0] << ", expected " << expected0[iLine] << "\n";
        EXPECT_NEAR(q[0], expected0[iLine], 1.e-12);
        // Nothing lands anywhere else.
        for (std::size_t j = 1; j < nb; ++j) EXPECT_NEAR(q[j], 0., 1.e-12);
      }
    }
  }
}


/// A drift line carrying more than one charge carrier: the delayed part of
/// the signal has to scale with the multiplicity exactly as the prompt part
/// does, whichever route computes it.
///
/// The model is the one the user guide's formalism prescribes: the weighting
/// potential of the electrode relaxes as
///   psi_d(x, t) = A (1 - y/gap) (1 - exp(-t/tau)),   psi_d(x, 0) = 0,
/// and the delayed weighting vector that goes with it is
///   H_d(x, t) = -grad d(psi_d)/dt = A / (gap tau) exp(-t/tau) yhat,
/// so a carrier crossing the gap induces a prompt charge of one e and a
/// delayed charge of A e.
void TestDelayedSignalScaling() {
  constexpr double gap = 0.2;
  constexpr double tau = 5.;
  constexpr double A = 0.5;
  constexpr double tStep = 0.5;
  constexpr std::size_t nb = 400;   // 200 ns, many relaxation times
  const std::string label = "pad";

  ComponentUser cmp;
  cmp.SetWeightingPotential(
      [](const double, const double y, const double) { return 1. - y / gap; },
      label);
  // The matching prompt weighting field, -grad of that potential.
  cmp.SetWeightingField(
      [](const double, const double, const double, double& wx, double& wy,
         double& wz) {
        wx = 0.;
        wy = 1. / gap;
        wz = 0.;
      },
      label);
  cmp.SetDelayedWeightingPotential(
      [](const double, const double y, const double, const double t) {
        return A * (1. - y / gap) * (1. - exp(-t / tau));
      },
      label);
  cmp.SetDelayedWeightingField(
      [](const double, const double, const double, const double t, double& wx,
         double& wy, double& wz) {
        wx = 0.;
        wy = A / (gap * tau) * exp(-t / tau);
        wz = 0.;
      },
      label);
  // Delay grid: fine compared to the drift-line step (see below), out to
  // many relaxation times.
  std::vector<double> dtimes;
  for (std::size_t i = 0; i <= 200; ++i) dtimes.push_back(i * 0.5);
  cmp.SetDelayedSignalTimes(dtimes);

  Sensor sensor;
  sensor.AddElectrode(&cmp, label);
  sensor.SetTimeWindow(0., tStep, nb);
  sensor.EnableDelayedSignal(true);

  // A carrier crossing the gap at constant speed. The drift line is sampled
  // coarsely on purpose: the delayed part of the weighting-field route is
  // integrated over each drift-line step but tabulated on the delay grid, so
  // its accuracy is set by the delay grid *relative to the step*, and a
  // finely sampled drift line is the less accurate one. The check here is on
  // the scaling with the multiplicity, so both are compared with themselves.
  constexpr double tTransit = 10.;
  constexpr std::size_t ns = 11;
  std::vector<double> ts(ns);
  std::vector<std::array<double, 3> > xs(ns);
  std::vector<std::array<double, 3> > vs(ns);
  for (std::size_t i = 0; i < ns; ++i) {
    const double f = double(i) / (ns - 1);
    ts[i] = f * tTransit;
    xs[i] = {0., gap * (1. - f), 0.};
    vs[i] = {0., -gap / tTransit, 0.};
  }

  // Prompt and delayed charge in the window, in units of e.
  auto charges = [&](double& qp, double& qd) {
    qp = 0.;
    qd = 0.;
    for (std::size_t j = 0; j < nb; ++j) {
      const double tot = sensor.GetSignal(label, j) * tStep / ElementaryCharge;
      const double del =
          sensor.GetDelayedSignal(label, j) * tStep / ElementaryCharge;
      qp += tot - del;
      qd += del;
    }
  };

  constexpr double gain = 10.;
  for (const bool usePotential : {true, false}) {
    const std::string what = usePotential ? "potential" : "field    ";
    double qp1 = 0., qd1 = 0., qpN = 0., qdN = 0.;
    for (const double n : {1., gain}) {
      std::vector<double> ne(ns, n);
      sensor.ClearSignal();
      if (usePotential) {
        sensor.AddSignalWeightingPotential(-1., ts, xs, ne);
      } else {
        sensor.AddSignalWeightingField(-1., ts, xs, vs, ne, 0);
      }
      charges(n > 1. ? qpN : qp1, n > 1. ? qdN : qd1);
    }
    std::cout << "    " << what << ": prompt " << qp1 << " -> " << qpN
              << ", delayed " << qd1 << " -> " << qdN << " (x" << gain << ")\n";
    // One carrier: one elementary charge prompt, A delayed.
    EXPECT_NEAR(qp1, -1., 1.e-9);
    // Both parts scale with the number of carriers.
    EXPECT_NEAR(qpN, gain * qp1, 1.e-9);
    EXPECT_NEAR(qdN, gain * qd1, 1.e-9 * gain * fabs(qd1));
    // The weighting-potential route is exact in the total delayed charge:
    // the per-step contributions telescope to psi_d at the two ends of
    // the drift line, evaluated at the largest delay time.
    if (usePotential) {
      EXPECT_NEAR(qd1, -A * (1. - exp(-dtimes.back() / tau)), 1.e-12);
    }
  }
}


/// The total delayed charge does not depend on how finely the delayed
/// weighting potential is tabulated in time: the contributions of the
/// individual delay intervals telescope to psi_d at the two ends of the
/// drift line, evaluated at the largest delay time. The delay grid decides
/// how well the *shape* of the response is resolved, nothing more.
///
/// The case to watch is a delay grid finer than the signal bin, where a
/// whole delay interval falls inside one bin. The code that spreads a
/// contribution over the bins it covers has to notice that.
void TestDelayGridInvariance() {
  constexpr double gap = 0.2;
  constexpr double tau = 5.;
  constexpr double A = 0.5;
  constexpr double tStep = 0.5;
  constexpr std::size_t nb = 600;   // 300 ns, comfortably past the response
  constexpr double tMax = 100.;     // largest delay time
  const std::string label = "pad";

  ComponentUser cmp;
  cmp.SetWeightingPotential(
      [](const double, const double y, const double) { return 1. - y / gap; },
      label);
  cmp.SetDelayedWeightingPotential(
      [](const double, const double y, const double, const double t) {
        return A * (1. - y / gap) * (1. - exp(-t / tau));
      },
      label);

  // The drift line crosses half the gap, so the delayed charge is A/2 of an
  // elementary charge, less what has not yet relaxed at the largest delay.
  const double expected = -A * 0.5 * (1. - exp(-tMax / tau));
  const std::vector<double> ts = {10., 10.2};
  const std::vector<std::array<double, 3> > xs = {{0., gap, 0.},
                                                  {0., 0.5 * gap, 0.}};
  // Grids coarser than, equal to, and finer than the signal bin.
  for (const double dStep : {2., 1., 0.5, 0.25, 0.1, 0.05}) {
    std::vector<double> dtimes;
    for (int i = 0; i * dStep <= tMax + 1.e-9; ++i) dtimes.push_back(i * dStep);
    cmp.SetDelayedSignalTimes(dtimes);
    Sensor sensor;
    sensor.AddElectrode(&cmp, label);
    sensor.SetTimeWindow(0., tStep, nb);
    sensor.EnableDelayedSignal(true);
    sensor.AddSignalWeightingPotential(-1., ts, xs);
    double q = 0.;
    for (std::size_t j = 0; j < nb; ++j) {
      q += sensor.GetDelayedSignal(label, j) * tStep / ElementaryCharge;
    }
    std::cout << "    delay grid " << dStep << " ns (signal bin " << tStep
              << "): total delayed charge " << q << ", expected " << expected
              << "\n";
    EXPECT_NEAR(q, expected, 1.e-9);
  }
}

}  // namespace

int main() {
  // AvalancheMC draws its diffusion and its step lengths at random, so the
  // result has to be pinned to a seed: otherwise the test measures a
  // different track every run and can fail on an unlucky one.
  RandomEngineRoot engine(4711);
  Random::SetEngine(engine);
  TestChargeConservation();
  TestBinnedInducedCharge();
  TestWeightingFieldBinning();
  TestDelayedInducedCharge();
  TestDelayedSignalScaling();
  TestDelayGridInvariance();
  TestTimeWindowClipping();
  return TEST_SUMMARY("InducedCharge.test");
}
