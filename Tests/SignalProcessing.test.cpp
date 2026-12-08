// What the Sensor does with a signal once it has been induced: storing it,
// keeping the contributions of the individual charge carriers in step,
// convolving it with a transfer function, delaying and subtracting it.
//
// Nothing here transports a charge. The signals are induced by moving an
// electron and an ion along a straight line given point by point, so that
// the outcome of each operation is known exactly and the checks are not
// limited by the accuracy of a drift calculation. Whether a transport class
// induces the right signal in the first place is the subject of
// InducedCharge.test.
//
// The signal of an electrode is stored as a total and, unless switched off
// with EnableChargeCarrierSignals, as the separate contributions of the
// electrons and of the ions (or holes), each of them split into a prompt
// and a delayed part. Every operation that modifies the signal has to treat
// all of them in the same way, otherwise the contributions no longer add up
// to the total.
//
// Note that the total signal is not simply the sum of the contributions:
// noise, and signals imported with SetSignal, are not attributable to a
// charge carrier. The tests below therefore check the invariant on signals
// that come from drifting charges only.

#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentUser.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/Shaper.hh"

using namespace Garfield;

namespace {

const std::string label = "pad";
constexpr std::size_t nBins = 200;

/// Induce a signal by moving an electron and an ion across the gap.
void Fill(Sensor& sensor) {
  constexpr double gap = 0.2;
  sensor.ClearSignal();
  sensor.NewSignal();
  std::vector<double> ts;
  std::vector<std::array<double, 3> > xe, xi;
  for (int i = 0; i <= 20; ++i) {
    const double f = i / 20.;
    ts.push_back(20. * f);
    xe.push_back({0., gap * (1. - f), 0.});
    xi.push_back({0., gap * f, 0.});
  }
  sensor.AddSignalWeightingPotential(-1., ts, xe);
  sensor.AddSignalWeightingPotential(+1., ts, xi);
}

/// Largest deviation from electron + ion = total, over the time window.
double Residual(Sensor& sensor) {
  double worst = 0.;
  double scale = 0.;
  for (std::size_t j = 0; j < nBins; ++j) {
    const double tot = sensor.GetSignal(label, j);
    const double sum = sensor.GetElectronSignal(label, j) +
                       sensor.GetIonSignal(label, j);
    worst = std::max(worst, fabs(sum - tot));
    scale = std::max(scale, fabs(tot));
  }
  return scale > 0. ? worst / scale : 0.;
}

/// Sum of |total signal| over the time window.
double Total(Sensor& sensor) {
  double sum = 0.;
  for (std::size_t j = 0; j < nBins; ++j) sum += fabs(sensor.GetSignal(label, j));
  return sum;
}

/// Every operation on the signal must treat the total and the individual
/// contributions alike, so that they keep adding up.
/// The getters that return a whole signal array must agree, bin for bin,
/// with the per-bin getters they exist to replace, and the time axis must
/// line up with the bins.
void TestWholeSignalGetters(Sensor& sensor) {
  std::cout << "Whole-signal getters:\n";
  Fill(sensor);
  sensor.ConvoluteSignals(false);

  const auto sig = sensor.GetSignal(label);
  const auto prompt = sensor.GetPromptSignal(label);
  const auto delayed = sensor.GetDelayedSignal(label);
  const auto electron = sensor.GetElectronSignal(label);
  const auto ion = sensor.GetIonSignal(label);
  const auto delayedElectron = sensor.GetDelayedElectronSignal(label);
  const auto delayedIon = sensor.GetDelayedIonSignal(label);
  const auto ts = sensor.GetTimes();
  if (!EXPECT_EQUAL(sig.size(), nBins)) return;
  EXPECT_EQUAL(prompt.size(), nBins);
  EXPECT_EQUAL(delayed.size(), nBins);
  EXPECT_EQUAL(electron.size(), nBins);
  EXPECT_EQUAL(ion.size(), nBins);
  EXPECT_EQUAL(delayedElectron.size(), nBins);
  EXPECT_EQUAL(delayedIon.size(), nBins);
  EXPECT_EQUAL(ts.size(), nBins);

  double tstart = 0., tstep = 0.;
  std::size_t nsteps = 0;
  sensor.GetTimeWindow(tstart, tstep, nsteps);
  double worst = 0.;
  bool nonzero = false;
  for (std::size_t j = 0; j < nBins; ++j) {
    worst = std::max(worst, fabs(sig[j] - sensor.GetSignal(label, j)));
    worst = std::max(worst,
                     fabs(prompt[j] - sensor.GetPromptSignal(label, j)));
    worst = std::max(worst,
                     fabs(delayed[j] - sensor.GetDelayedSignal(label, j)));
    worst = std::max(worst,
                     fabs(electron[j] - sensor.GetElectronSignal(label, j)));
    worst = std::max(worst, fabs(ion[j] - sensor.GetIonSignal(label, j)));
    worst = std::max(
        worst, fabs(delayedElectron[j] -
                    sensor.GetDelayedElectronSignal(label, j)));
    worst = std::max(
        worst, fabs(delayedIon[j] - sensor.GetDelayedIonSignal(label, j)));
    // Bin centres, so that the values can be plotted against them directly.
    EXPECT_NEAR(ts[j], tstart + (j + 0.5) * tstep, 1.e-12 * tstep);
    if (fabs(sig[j]) > 0.) nonzero = true;
  }
  // A test that compares zero with zero would not catch anything.
  EXPECT_TRUE(nonzero);
  EXPECT_NEAR(worst, 0., 0.);
}

/// Before any signal has been induced, the arrays are still the right size.
void TestWholeSignalNoEvents() {
  std::cout << "Whole-signal getters without a signal:\n";
  ComponentUser cmp;
  cmp.SetWeightingPotential(
      [](const double, const double y, const double) { return 1. - y / 0.2; },
      label);
  Sensor sensor;
  sensor.AddElectrode(&cmp, label);
  sensor.SetTimeWindow(0., 1., nBins);
  const auto sig = sensor.GetSignal(label);
  if (!EXPECT_EQUAL(sig.size(), nBins)) return;
  for (const double x : sig) EXPECT_NEAR(x, 0., 0.);
  // An electrode that does not exist gives zeros, not an out-of-range access.
  EXPECT_EQUAL(sensor.GetSignal("no such electrode").size(), nBins);
}

void TestContributionsAddUp(Sensor& sensor) {
  EXPECT_TRUE(sensor.HasChargeCarrierSignals());
  Fill(sensor);
  EXPECT_NEAR(Residual(sensor), 0., 1.e-12);

  Fill(sensor);
  sensor.ConvoluteSignals(false);
  EXPECT_NEAR(Residual(sensor), 0., 1.e-12);

  Fill(sensor);
  sensor.ConvoluteSignals(true);
  EXPECT_NEAR(Residual(sensor), 0., 1.e-12);

  Fill(sensor);
  sensor.IntegrateSignals();
  EXPECT_NEAR(Residual(sensor), 0., 1.e-12);

  Fill(sensor);
  sensor.DelayAndSubtractFraction(5., 0.5);
  EXPECT_NEAR(Residual(sensor), 0., 1.e-12);
}

/// The direct and the FFT convolution must agree.
void TestFftMatchesDirect(Sensor& sensor) {
  Fill(sensor);
  sensor.ConvoluteSignals(false);
  std::vector<double> direct(nBins, 0.);
  std::vector<double> directElectron(nBins, 0.);
  for (std::size_t j = 0; j < nBins; ++j) {
    direct[j] = sensor.GetSignal(label, j);
    directElectron[j] = sensor.GetElectronSignal(label, j);
  }
  Fill(sensor);
  sensor.ConvoluteSignals(true);
  double worst = 0.;
  double scale = 0.;
  for (std::size_t j = 0; j < nBins; ++j) {
    worst = std::max(worst, fabs(sensor.GetSignal(label, j) - direct[j]));
    worst = std::max(worst,
                     fabs(sensor.GetElectronSignal(label, j) -
                          directElectron[j]));
    scale = std::max(scale, fabs(direct[j]));
  }
  if (!EXPECT_GT(scale, 0.)) return;
  EXPECT_NEAR(worst / scale, 0., 1.e-10);
}

/// No wrap-around in the FFT convolution: both the signal and the transfer
/// function are padded with zeros to at least twice the number of time bins,
/// so the circular convolution done via the FFT is equivalent to a linear
/// one. Check this with signals that are as discontinuous as possible across
/// the edges of the time window, where a wrap-around would show up most
/// clearly.
void TestNoWrapAround(Sensor& sensor) {
  std::vector<std::vector<double> > shapes;
  // A constant current, which never returns to zero.
  shapes.emplace_back(nBins, 1.);
  // A ramp, so that the last bin is much larger than the first.
  shapes.emplace_back(nBins, 0.);
  for (std::size_t j = 0; j < nBins; ++j) shapes.back()[j] = j + 1.;
  // A step in the last quarter of the window.
  shapes.emplace_back(nBins, 0.);
  for (std::size_t j = 3 * nBins / 4; j < nBins; ++j) shapes.back()[j] = 100.;
  // Everything in the first bin. (A delta in the *last* bin would be a
  // degenerate test: the response only starts at that bin and vanishes
  // there, so the convoluted signal is identically zero in the window.)
  shapes.emplace_back(nBins, 0.);
  shapes.back()[0] = 1000.;
  for (const auto& shape : shapes) {
    std::vector<double> direct(nBins, 0.);
    double scale = 0.;
    for (const bool fft : {false, true}) {
      sensor.ClearSignal();
      sensor.NewSignal();
      for (std::size_t j = 0; j < nBins; ++j) {
        sensor.SetSignal(label, j, shape[j]);
      }
      sensor.ConvoluteSignals(fft);
      if (!fft) {
        for (std::size_t j = 0; j < nBins; ++j) {
          direct[j] = sensor.GetSignal(label, j);
          scale = std::max(scale, fabs(direct[j]));
        }
        continue;
      }
      if (!EXPECT_GT(scale, 0.)) continue;
      for (std::size_t j = 0; j < nBins; ++j) {
        EXPECT_NEAR(sensor.GetSignal(label, j), direct[j], 1.e-10 * scale);
      }
    }
  }
}

/// Switching off the individual contributions must not change the total
/// signal; the contributions themselves become zero.
void TestDisablingContributions(Sensor& sensor) {
  Fill(sensor);
  sensor.ConvoluteSignals(false);
  const double reference = Total(sensor);
  if (!EXPECT_GT(reference, 0.)) return;

  sensor.EnableChargeCarrierSignals(false);
  EXPECT_FALSE(sensor.HasChargeCarrierSignals());
  Fill(sensor);
  sensor.ConvoluteSignals(false);
  EXPECT_CLOSE(Total(sensor), reference, 1.e-12);
  double sum = 0.;
  for (std::size_t j = 0; j < nBins; ++j) {
    sum += fabs(sensor.GetElectronSignal(label, j)) +
           fabs(sensor.GetIonSignal(label, j));
  }
  EXPECT_NEAR(sum, 0., 1.e-12);
  sensor.EnableChargeCarrierSignals(true);
}

/// With a delay of zero, delaying and subtracting a fraction f leaves
/// (1 - f) times the original signal.
void TestDelayAndSubtract(Sensor& sensor) {
  Fill(sensor);
  std::vector<double> before(nBins, 0.);
  for (std::size_t j = 0; j < nBins; ++j) {
    before[j] = sensor.GetSignal(label, j);
  }
  constexpr double f = 0.25;
  sensor.DelayAndSubtractFraction(0., f);
  for (std::size_t j = 0; j < nBins; ++j) {
    EXPECT_NEAR(sensor.GetSignal(label, j), (1. - f) * before[j],
                1.e-12 * (1. + fabs(before[j])));
  }
  // A delay longer than the time window leaves -f times the signal.
  Fill(sensor);
  sensor.DelayAndSubtractFraction(10. * nBins, f);
  for (std::size_t j = 0; j < nBins; ++j) {
    EXPECT_NEAR(sensor.GetSignal(label, j), -f * before[j],
                1.e-12 * (1. + fabs(before[j])));
  }
}

// --- The convolution reproduces an explicitly computed sum ----------------
// The tests above compare the two convolution methods with each other; this
// one compares both of them with the discrete convolution written out by
// hand, on a sensor of its own with a short time window.

constexpr std::size_t nBinsSum = 64;
constexpr double tStepSum = 1.;
constexpr double tauSum = 10.;

/// Transfer function (a first-order shaper).
double Transfer(const double t) {
  if (t < 0.) return 0.;
  return (t / tauSum) * exp(1. - t / tauSum);
}

/// Test signal.
double Input(const std::size_t k) {
  return k < nBinsSum / 2 ? exp(-int(k) / 5.) : 0.;
}

/// Discrete convolution, written out.
std::vector<double> ExpectedSum() {
  std::vector<double> out(nBinsSum, 0.);
  for (std::size_t j = 0; j < nBinsSum; ++j) {
    for (std::size_t k = 0; k < nBinsSum; ++k) {
      const double t = (int(j) - int(k)) * tStepSum;
      out[j] += tStepSum * Transfer(t) * Input(k);
    }
  }
  return out;
}

void SetInputSignal(Sensor& sensor) {
  sensor.ClearSignal();
  sensor.NewSignal();
  for (std::size_t i = 0; i < nBinsSum; ++i) {
    sensor.SetSignal(label, i, Input(i));
  }
}

/// Compare the signal with the expected one, relative to its amplitude.
void CompareWithSum(Sensor& sensor, const std::vector<double>& expected,
                    const std::string& title, const double tol) {
  double maxdiff = 0.;
  double norm = 0.;
  for (std::size_t i = 0; i < nBinsSum; ++i) {
    maxdiff = std::max(maxdiff,
                       fabs(sensor.GetSignal(label, i) - expected[i]));
    norm = std::max(norm, fabs(expected[i]));
  }
  std::cout << title << ": max. deviation " << maxdiff / norm << ".\n";
  EXPECT_LE(maxdiff, tol * norm);
}

/// Both convolution methods must reproduce the explicit sum.
void TestConvolutionAgainstSum() {
  ComponentUser cmp;
  cmp.SetWeightingPotential(
      [](const double, const double y, const double) { return 1. - y / 0.2; },
      label);
  Sensor sensor;
  sensor.AddElectrode(&cmp, label);
  sensor.SetTimeWindow(0., tStepSum, nBinsSum);
  sensor.SetTransferFunction(Transfer);

  const auto expected = ExpectedSum();
  SetInputSignal(sensor);
  if (EXPECT_TRUE(sensor.ConvoluteSignal(label, false))) {
    CompareWithSum(sensor, expected, "Direct", 1.e-9);
  }
  SetInputSignal(sensor);
  if (EXPECT_TRUE(sensor.ConvoluteSignal(label, true))) {
    CompareWithSum(sensor, expected, "FFT", 1.e-6);
  }
}


/// Threshold crossings of a signal of known shape. A threshold outside the
/// range of the signal has no crossings; one inside is crossed where the
/// straight segments of the pulse reach it. The number of crossings is an
/// output argument and has to be written in every case, including the early
/// return for a threshold that is out of range.
void TestThresholdCrossings() {
  constexpr std::size_t nb = 60;
  ComponentUser cmp;
  cmp.SetWeightingPotential(
      [](const double, const double y, const double) { return 1. - y / 0.2; },
      label);
  Sensor sensor;
  sensor.AddElectrode(&cmp, label);
  sensor.SetTimeWindow(0., 1., nb);

  // A triangular pulse: up from bin 10 to bin 20, down again to bin 30, so
  // that a level is crossed once on the way up and once on the way down, at
  // times that are known exactly. The bins hold the signal at their centre.
  sensor.ClearSignal();
  sensor.NewSignal();
  auto amplitude = [](const std::size_t i) {
    if (i <= 10 || i >= 30) return 0.;
    return i <= 20 ? 0.1 * (i - 10) : 0.1 * (30 - i);
  };
  for (std::size_t i = 0; i < nb; ++i) {
    sensor.SetSignal(label, i, amplitude(i));
  }

  // A threshold above the maximum, and one below the minimum: no crossings,
  // and the count has to say so.
  for (const double thr : {1.5, -0.5}) {
    int n = -1;
    EXPECT_TRUE(sensor.ComputeThresholdCrossings(thr, label, n));
    std::cout << "    threshold " << thr << " (out of range): " << n
              << " crossing(s)\n";
    EXPECT_EQUAL(n, 0);
    EXPECT_EQUAL(sensor.GetNumberOfThresholdCrossings(), std::size_t(0));
  }

  // A threshold halfway up the pulse: crossed on the rising and on the
  // falling edge, at the bins where the ramps pass 0.5 (bins 15 and 25,
  // symmetric about the peak at bin 20; a bin holds its signal at its
  // centre, so at 15.5 ns and 25.5 ns).
  int n = -1;
  EXPECT_TRUE(sensor.ComputeThresholdCrossings(0.5, label, n));
  std::cout << "    threshold 0.5: " << n << " crossing(s)\n";
  if (EXPECT_EQUAL(n, 2)) {
    const std::array<double, 2> expected = {15.5, 25.5};
    const std::array<bool, 2> rising = {true, false};
    for (std::size_t i = 0; i < 2; ++i) {
      double t = 0., level = 0.;
      bool rise = false;
      // The crossings are stored rising first, then falling.
      EXPECT_TRUE(sensor.GetThresholdCrossing(i, t, level, rise));
      std::cout << "      " << (rise ? "rising " : "falling") << " at " << t
                << " ns, expected " << expected[i] << "\n";
      EXPECT_NEAR(t, expected[i], 1.e-9);
      EXPECT_EQUAL(rise, rising[i]);
      EXPECT_NEAR(level, 0.5, 1.e-12);
    }
  }

  // An unknown electrode is refused, and the count is still written.
  n = -1;
  EXPECT_FALSE(sensor.ComputeThresholdCrossings(0.5, "nosuch", n));
  EXPECT_EQUAL(n, 0);
}

}  // namespace

int main() {
  ComponentUser cmp;
  // Weighting potential of a parallel-plate geometry with a 2 mm gap.
  cmp.SetWeightingPotential(
      [](const double, const double y, const double) { return 1. - y / 0.2; },
      label);
  Sensor sensor;
  sensor.AddElectrode(&cmp, label);
  sensor.SetTimeWindow(0., 1., nBins);
  Shaper shaper(1, 25., 1., "unipolar");
  sensor.SetTransferFunction(shaper);

  TestContributionsAddUp(sensor);
  TestFftMatchesDirect(sensor);
  TestConvolutionAgainstSum();
  TestNoWrapAround(sensor);
  TestDisablingContributions(sensor);
  TestDelayAndSubtract(sensor);
  TestThresholdCrossings();
  TestWholeSignalGetters(sensor);
  TestWholeSignalNoEvents();
  return TEST_SUMMARY("SignalProcessing.test");
}
