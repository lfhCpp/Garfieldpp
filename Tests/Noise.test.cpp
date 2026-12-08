// Tests of the electronics noise added to a signal by the Sensor class.
//
// The noise is modelled as a random sequence which, after convolution with
// the transfer function f, has a variance corresponding to a given ENC.
// The amplitude of the sequence is set by the integral of f squared (white,
// i. e. parallel noise) or by the integral of the derivative of f squared
// (series noise). Both integrals are checked here against closed-form
// expressions for the shapers provided by the Shaper class, and the ENC
// delivered at the output is checked by sampling.
//
// For a unipolar shaper of order n with peaking time tp, normalised to unit
// peak amplitude,
//
//   int f^2  dt = [e^(2n) / (2n)^(2n)] tp    Gamma(2n),
//   int f'^2 dt = [e^(2n) / (2n)^(2n)] n^2 / tp Gamma(2n - 1),
//
// so that the ratio of the two is n^2 / (tp^2 (2n - 1)).

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentUser.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/Shaper.hh"

using namespace Garfield;

namespace {

const std::string label = "pad";

/// Integral of the squared transfer function of a unipolar shaper.
double TransferFuncSq(const std::size_t n, const double tp) {
  return (exp(2. * n) / pow(2. * n, 2. * n)) * tp * tgamma(2. * n);
}

/// Integral of the squared derivative of the transfer function of a
/// unipolar shaper.
double TransferFuncDerivativeSq(const std::size_t n, const double tp) {
  return (exp(2. * n) / pow(2. * n, 2. * n)) * (n * n / tp) *
         tgamma(2. * n - 1.);
}

enum class Kind {
  WhiteGauss,
  WhitePoisson,
  Series,
  FftParallel,
  FftSeries,
  FftFlicker
};

/// Add noise of a given kind to an event, respecting the order in which
/// the noise and the convolution have to be applied: AddWhiteNoise and
/// AddSeriesNoise add a noise current, which is then processed by the
/// transfer function, while AddNoise adds the noise at the output.
/// \param fft convolute via FFT instead of directly. The direct
///            convolution is quadratic in the number of time bins, which a
///            test needing a long window cannot afford.
void ApplyNoise(Sensor& sensor, const Kind kind, const double enc,
                const bool fft = false) {
  switch (kind) {
    case Kind::WhiteGauss:
      sensor.AddWhiteNoise(enc, false);
      sensor.ConvoluteSignals(fft);
      break;
    case Kind::WhitePoisson:
      sensor.AddWhiteNoise(enc, true);
      sensor.ConvoluteSignals(fft);
      break;
    case Kind::Series:
      sensor.AddSeriesNoise(enc);
      sensor.ConvoluteSignals(fft);
      break;
    case Kind::FftParallel:
      sensor.ConvoluteSignals(fft);
      sensor.AddNoise(enc, Sensor::NoiseType::Parallel);
      break;
    case Kind::FftSeries:
      sensor.ConvoluteSignals(fft);
      sensor.AddNoise(enc, Sensor::NoiseType::Series);
      break;
    case Kind::FftFlicker:
      sensor.ConvoluteSignals(fft);
      sensor.AddNoise(enc, Sensor::NoiseType::Flicker);
      break;
  }
}

/// Sample noise-only events and return the variance of the convoluted
/// signal (in electrons squared) over the bins from j0 on, together with
/// the standard error of the mean over events.
void Sample(Sensor& sensor, const std::size_t nBins, const std::size_t nEvents,
            const double enc, const Kind kind, const int nAccum, double& var,
            double& err, const std::size_t j0) {
  constexpr double qe = 1. / ElementaryCharge;
  // Accumulate the mean square per event; events are independent, so the
  // spread between them gives the uncertainty.
  double sum = 0.;
  double sum2 = 0.;
  for (std::size_t i = 0; i < nEvents; ++i) {
    sensor.ClearSignal();
    for (int k = 0; k < nAccum; ++k) sensor.NewSignal();
    ApplyNoise(sensor, kind, enc);
    double s = 0.;
    for (std::size_t j = j0; j < nBins; ++j) {
      const double v = qe * sensor.GetSignal(label, j);
      s += v * v;
    }
    s /= (nBins - j0);
    sum += s;
    sum2 += s * s;
  }
  var = sum / nEvents;
  err = sqrt(std::max(0., sum2 / nEvents - var * var) / nEvents);
}

/// Normalised autocorrelation of the convoluted signal, for lags 0..nLags.
std::vector<double> Autocorrelation(Sensor& sensor, const std::size_t nBins,
                                    const std::size_t nEvents,
                                    const double enc, const Kind kind,
                                    const std::size_t nLags) {
  const std::size_t j0 = nBins / 2;
  std::vector<double> c(nLags + 1, 0.);
  std::vector<double> v(nBins, 0.);
  for (std::size_t i = 0; i < nEvents; ++i) {
    sensor.ClearSignal();
    sensor.NewSignal();
    ApplyNoise(sensor, kind, enc);
    for (std::size_t j = 0; j < nBins; ++j) v[j] = sensor.GetSignal(label, j);
    for (std::size_t m = 0; m <= nLags; ++m) {
      for (std::size_t j = j0; j + m < nBins; ++j) c[m] += v[j] * v[j + m];
    }
  }
  // Normalise each lag by its own number of terms, otherwise the estimate
  // is biased towards zero by a factor (N - m) / N.
  for (std::size_t m = 0; m <= nLags; ++m) c[m] /= (nBins - j0 - m);
  if (c[0] <= 0.) return c;
  const double c0 = c[0];
  for (auto& x : c) x /= c0;
  return c;
}

/// Integrals over the transfer function and its derivative
/// Evaluate them on a fine grid, where the finite difference used for the
/// derivative is an excellent approximation, and over a window long enough
/// for the tail of the transfer function to be negligible.
void TestTransferFunctionIntegrals(Sensor& sensor) {
  for (const double tp : {5., 25.}) {
    for (const std::size_t n : {1, 2, 3, 4}) {
      const double tstep = tp / 500.;
      sensor.SetTimeWindow(0., tstep, 6000);
      Shaper shaper(n, tp / n, 1., "unipolar");
      sensor.SetTransferFunction(shaper);
      EXPECT_CLOSE(sensor.TransferFunctionSq(), TransferFuncSq(n, tp), 1.e-4);
      EXPECT_CLOSE(sensor.TransferFunctionDerivativeSq(),
                   TransferFuncDerivativeSq(n, tp), 1.e-3);
      // The ratio of the two integrals does not depend on the gain.
      EXPECT_CLOSE(sensor.TransferFunctionDerivativeSq() /
                       sensor.TransferFunctionSq(),
                   (n * n) / (tp * tp * (2. * n - 1.)), 1.e-3);
    }
  }

  // The integrals are normalised to unit peak amplitude, so they must not
  // change when the gain of the shaper does.
  {
    sensor.SetTimeWindow(0., 0.05, 6000);
    Shaper shaper1(2, 12.5, 1., "unipolar");
    sensor.SetTransferFunction(shaper1);
    const double f2 = sensor.TransferFunctionSq();
    const double f2d = sensor.TransferFunctionDerivativeSq();
    Shaper shaper2(2, 12.5, 17., "unipolar");
    sensor.SetTransferFunction(shaper2);
    EXPECT_CLOSE(sensor.TransferFunctionSq(), f2, 1.e-6);
    EXPECT_CLOSE(sensor.TransferFunctionDerivativeSq(), f2d, 1.e-6);
  }
}

/// Unipolar derivative versus bipolar shape
/// The derivative of a unipolar shaper of order n has the same functional
/// form as a bipolar shaper of the same order and time constant, so the
/// ratio of the two does not depend on time.
void TestUnipolarVersusBipolar() {
  for (const std::size_t n : {2, 3, 4}) {
    constexpr double tau = 10.;
    Shaper uni(n, tau, 1., "unipolar");
    Shaper bip(n, tau, 1., "bipolar");
    constexpr double h = 1.e-4;
    double ratio0 = 0.;
    // Avoid the zero crossing of the bipolar shape, which is at n * tau.
    for (const double t : {3., 7., 15., 25.}) {
      const double d = (uni.Shape(t + h) - uni.Shape(t - h)) / (2. * h);
      const double b = bip.Shape(t);
      EXPECT_TRUE(fabs(b) > 1.e-6);
      const double ratio = d / b;
      if (ratio0 == 0.) {
        ratio0 = ratio;
        // e^sqrt(n) sqrt(n) r^(n-1) / (n^n tau), with r = n - sqrt(n).
        const double r = n - sqrt(1. * n);
        const double expected =
            exp(sqrt(1. * n)) * sqrt(1. * n) * pow(r, n - 1.) /
            (pow(1. * n, 1. * n) * tau);
        EXPECT_CLOSE(ratio, expected, 1.e-3);
      } else {
        EXPECT_CLOSE(ratio, ratio0, 1.e-3);
      }
    }
  }
}

/// ENC delivered at the output
/// Sample noise-only events and compare the variance of the convoluted
/// signal with the requested ENC squared, with a tolerance of five times
/// the standard error estimated from the event-to-event spread.
void TestOutputENC(Sensor& sensor) {
  constexpr double enc = 1000.;
  constexpr std::size_t nBins = 200;
  constexpr std::size_t nEvents = 400;
  Shaper shaper(1, 25., 1., "unipolar");
  sensor.SetTransferFunction(shaper);
  sensor.SetTimeWindow(0., 1., nBins);
  for (const Kind kind :
       {Kind::WhiteGauss, Kind::WhitePoisson, Kind::Series,
        Kind::FftParallel, Kind::FftSeries, Kind::FftFlicker}) {
    // The requested ENC must be delivered irrespective of the number of
    // events the signal has been accumulated over.
    for (const int nAccum : {1, 5}) {
      double var = 0.;
      double err = 0.;
      Sample(sensor, nBins, nEvents, enc, kind, nAccum, var, err, nBins / 2);
      EXPECT_NEAR(var, enc * enc, 5. * err);
    }
  }
  // The ENC is referred to the input: a shaper with gain g delivers an
  // output noise of g times the ENC.
  Shaper shaper5(1, 25., 5., "unipolar");
  sensor.SetTransferFunction(shaper5);
  for (const Kind kind : {Kind::WhiteGauss, Kind::FftParallel}) {
    double var = 0.;
    double err = 0.;
    Sample(sensor, nBins, nEvents, enc, kind, 1, var, err, nBins / 2);
    EXPECT_NEAR(var, 25. * enc * enc, 5. * err);
  }
}

/// The frequency-domain noise is stationary
/// AddWhiteNoise and AddSeriesNoise add the noise only within the time
/// window, so it takes a few peaking times to build up. AddNoise generates
/// the noise in the frequency domain and is stationary from the first bin.
void TestStationarity(Sensor& sensor) {
  constexpr double enc = 1000.;
  constexpr std::size_t nBins = 200;
  constexpr std::size_t nEvents = 400;
  Shaper shaper(1, 25., 1., "unipolar");
  sensor.SetTransferFunction(shaper);
  sensor.SetTimeWindow(0., 1., nBins);
  // Compare the first peaking time with the second half of the window.
  for (const Kind kind : {Kind::FftParallel, Kind::FftSeries,
                          Kind::FftFlicker}) {
    double v0 = 0., e0 = 0., v1 = 0., e1 = 0.;
    Sample(sensor, nBins, nEvents, enc, kind, 1, v0, e0, 0);
    Sample(sensor, nBins, nEvents, enc, kind, 1, v1, e1, nBins / 2);
    EXPECT_NEAR(v0, v1, 5. * sqrt(e0 * e0 + e1 * e1));
  }
  // The time-domain implementations, in contrast, start from zero: the
  // first bin of the convoluted signal only sees the noise in the first
  // bin of the current, weighted by f(0), which vanishes for a shaper of
  // order one or higher.
  for (const Kind kind : {Kind::WhiteGauss, Kind::Series}) {
    double v0 = 0., e0 = 0.;
    Sample(sensor, 1, nEvents, enc, kind, 1, v0, e0, 0);
    EXPECT_NEAR(v0, 0., 1.e-6 * enc * enc);
  }
  // Whereas the frequency-domain noise is at full amplitude right away.
  for (const Kind kind : {Kind::FftParallel, Kind::FftSeries}) {
    double v0 = 0., e0 = 0.;
    Sample(sensor, 1, nEvents, enc, kind, 1, v0, e0, 0);
    EXPECT_NEAR(v0, enc * enc, 5. * e0);
  }
}

/// Frequency domain versus time domain
/// The two implementations are independent, so their autocorrelations
/// agreeing is a meaningful cross-check.
void TestAutocorrelations(Sensor& sensor) {
  constexpr double enc = 1000.;
  constexpr std::size_t nBins = 200;
  constexpr std::size_t nEvents = 600;
  Shaper shaper(1, 25., 1., "unipolar");
  sensor.SetTransferFunction(shaper);
  sensor.SetTimeWindow(0., 1., nBins);
  constexpr std::size_t nLags = 25;
  const auto p =
      Autocorrelation(sensor, nBins, nEvents, enc, Kind::WhiteGauss, nLags);
  const auto pf =
      Autocorrelation(sensor, nBins, nEvents, enc, Kind::FftParallel, nLags);
  const auto s =
      Autocorrelation(sensor, nBins, nEvents, enc, Kind::Series, nLags);
  const auto sf =
      Autocorrelation(sensor, nBins, nEvents, enc, Kind::FftSeries, nLags);
  const auto f =
      Autocorrelation(sensor, nBins, nEvents, enc, Kind::FftFlicker, nLags);
  // Compare at lags where the autocorrelation is large. Around its zero
  // crossing (at about one peaking time for the series noise) the
  // difference between the two is dominated by the sampling uncertainty.
  for (const std::size_t lag : {5, 15}) {
    EXPECT_NEAR(pf[lag], p[lag], 0.1);
    EXPECT_NEAR(sf[lag], s[lag], 0.1);
  }
  // Flicker noise sits between the two: its spectrum is proportional to
  // omega, that of the parallel and series noise to omega^0 and omega^2.
  for (const std::size_t lag : {5, 15, 25}) {
    EXPECT_TRUE(f[lag] < p[lag]);
    EXPECT_TRUE(f[lag] > s[lag]);
  }
}

/// Rate of zero crossings
/// For a stationary Gaussian process the expected number of zero crossings
/// per unit time is given by Rice's formula,
///
///   nu0 = (1 / pi) sqrt(lambda2 / lambda0),
///
/// with lambda0 and lambda2 the zeroth and second moments of the power
/// spectrum. For white noise shaped by f these are the integrals of f
/// squared and of its derivative squared, so that for a unipolar shaper of
/// order n, using the closed forms at the top of this file,
///
///   nu0 = n / (pi tp sqrt(2n - 1)).
///
/// This checks the correlation structure of the noise rather than its
/// amplitude: the tests above pin lambda0 of the generated sequence, this
/// one pins lambda2. Noise that was too smooth or too spiky while keeping
/// the right variance would pass them and fail here.
///
/// Series noise is left out: its second moment is the integral of f''
/// squared, which diverges for n = 1 because f' jumps at the origin, and
/// the measured rate would then be set by the sampling interval.
void TestZeroCrossings(Sensor& sensor) {
  constexpr double enc = 1000.;
  constexpr std::size_t nBins = 2000;
  // Enough for some four thousand crossings per configuration, so that the
  // rate is known to about 1.5%. The point of the check is the shape of the
  // spectrum, which a fault would get wrong by much more than that.
  constexpr std::size_t nEvents = 150;
  constexpr double tStep = 2.;
  constexpr double tp = 25.;
  // Skip the first half of the window: the noise added before the
  // convolution takes a few peaking times to build up.
  constexpr std::size_t j0 = nBins / 2;
  for (const std::size_t n : {1, 2, 3, 4}) {
    Shaper shaper(n, tp / n, 1., "unipolar");
    sensor.SetTransferFunction(shaper);
    sensor.SetTimeWindow(0., tStep, nBins);
    const double expected =
        sqrt(TransferFuncDerivativeSq(n, tp) / TransferFuncSq(n, tp)) / Pi;
    // The same thing written out.
    EXPECT_CLOSE(expected, n / (Pi * tp * sqrt(2. * n - 1.)), 1.e-12);
    // Counting sign changes between consecutive samples misses crossings
    // that come in pairs within one bin, so the estimate is biased low
    // unless nu0 * tStep is small. It is between 0.025 and 0.04 here,
    // where the bias is well below the sampling uncertainty.
    EXPECT_LT(expected * tStep, 0.05);
    for (const Kind kind : {Kind::WhiteGauss, Kind::FftParallel}) {
      std::size_t nCross = 0;
      for (std::size_t i = 0; i < nEvents; ++i) {
        sensor.ClearSignal();
        // Count the event before convoluting: the kinds that add their
        // noise at the output convolute first, and that is refused if no
        // event has been started.
        sensor.NewSignal();
        constexpr bool fft = true;
        ApplyNoise(sensor, kind, enc, fft);
        double vPrev = sensor.GetSignal(label, j0 - 1);
        for (std::size_t j = j0; j < nBins; ++j) {
          const double v = sensor.GetSignal(label, j);
          if (v * vPrev < 0.) ++nCross;
          vPrev = v;
        }
      }
      const double duration = nEvents * (nBins - j0) * tStep;
      const double measured = nCross / duration;
      const double err = sqrt(double(nCross)) / duration;
      EXPECT_NEAR(measured, expected, 4. * err);
    }
  }
}

/// Selecting the spectrum by name
/// The strings must map to the same spectra as the enumeration, and an
/// unknown name must not add anything at all.
void TestSpectrumNames(Sensor& sensor) {
  constexpr double enc = 1000.;
  constexpr std::size_t nBins = 100;
  Shaper shaper(1, 25., 1., "unipolar");
  sensor.SetTransferFunction(shaper);
  sensor.SetTimeWindow(0., 1., nBins);
  const std::vector<std::pair<std::string, Sensor::NoiseType> > names = {
      {"parallel", Sensor::NoiseType::Parallel},
      {"WHITE", Sensor::NoiseType::Parallel},
      {"Series", Sensor::NoiseType::Series},
      {"flicker", Sensor::NoiseType::Flicker},
      {"1/f", Sensor::NoiseType::Flicker}};
  // Note that this block reseeds the global random number generator; it
  // is placed after the blocks that rely on sampling.
  for (const auto& item : names) {
    // Draw the same random numbers for both calls, so that the two
    // sequences must agree bin by bin if the spectra are the same.
    RandomEngineRoot e1(987654);
    Random::SetEngine(e1);
    sensor.ClearSignal();
    sensor.NewSignal();
    sensor.ConvoluteSignals();
    sensor.AddNoise(enc, item.second);
    std::vector<double> reference(nBins, 0.);
    for (std::size_t j = 0; j < nBins; ++j) {
      reference[j] = sensor.GetSignal(label, j);
    }
    RandomEngineRoot e2(987654);
    Random::SetEngine(e2);
    sensor.ClearSignal();
    sensor.NewSignal();
    sensor.ConvoluteSignals();
    sensor.AddNoise(enc, item.first);
    double diff = 0.;
    double norm = 0.;
    for (std::size_t j = 0; j < nBins; ++j) {
      diff += fabs(sensor.GetSignal(label, j) - reference[j]);
      norm += fabs(reference[j]);
    }
    EXPECT_TRUE(norm > 0.);
    EXPECT_NEAR(diff, 0., 1.e-12 * norm);
  }
  // An unknown name is rejected and leaves the signal untouched.
  sensor.ClearSignal();
  sensor.NewSignal();
  sensor.ConvoluteSignals();
  sensor.AddNoise(enc, "wideband");
  double sum = 0.;
  for (std::size_t j = 0; j < nBins; ++j) {
    sum += fabs(sensor.GetSignal(label, j));
  }
  EXPECT_NEAR(sum, 0., 1.e-12);
}

/// AddNoise refuses to run before the convolution
void TestNoiseBeforeConvolution(ComponentUser& cmp) {
  Sensor other;
  other.AddElectrode(&cmp, label);
  other.SetTimeWindow(0., 1., 100);
  Shaper shaper(1, 25., 1., "unipolar");
  other.SetTransferFunction(shaper);
  other.NewSignal();
  other.AddNoise(1000., Sensor::NoiseType::Parallel);
  double sum = 0.;
  for (std::size_t j = 0; j < 100; ++j) sum += fabs(other.GetSignal(label, j));
  EXPECT_NEAR(sum, 0., 1.e-12);
}

/// Series noise is differentiated
/// The point of the series noise is not its amplitude (which is set to the
/// requested ENC either way) but its correlation in time: differentiating
/// suppresses the low frequencies, so the autocorrelation decays much
/// faster and changes sign after about one peaking time.
void TestSeriesNoiseIsDifferentiated(Sensor& sensor) {
  constexpr double enc = 1000.;
  constexpr std::size_t nBins = 200;
  constexpr std::size_t nEvents = 200;
  constexpr double tp = 25.;
  Shaper shaper(1, tp, 1., "unipolar");
  sensor.SetTransferFunction(shaper);
  sensor.SetTimeWindow(0., 1., nBins);
  const std::size_t lag = static_cast<std::size_t>(tp);
  const auto acfWhite =
      Autocorrelation(sensor, nBins, nEvents, enc, Kind::WhiteGauss, lag);
  const auto acfSeries =
      Autocorrelation(sensor, nBins, nEvents, enc, Kind::Series, lag);
  EXPECT_TRUE(acfWhite[lag] > 0.5);
  EXPECT_TRUE(acfSeries[lag] < 0.1);
}

/// Noise without a transfer function is not added
void TestNoiseWithoutTransferFunction(ComponentUser& cmp) {
  Sensor other;
  other.AddElectrode(&cmp, label);
  other.SetTimeWindow(0., 1., 100);
  // Start an event, so that GetSignal returns the content of the bins
  // rather than zero because no event has been registered.
  other.NewSignal();
  other.AddWhiteNoise(1000.);
  other.AddSeriesNoise(1000.);
  double sum = 0.;
  for (std::size_t j = 0; j < 100; ++j) sum += fabs(other.GetSignal(label, j));
  EXPECT_NEAR(sum, 0., 1.e-12);
}

}  // namespace

int main() {
  RandomEngineRoot engine(1234567);
  Random::SetEngine(engine);

  ComponentUser cmp;
  Sensor sensor;
  sensor.AddElectrode(&cmp, label);

  TestTransferFunctionIntegrals(sensor);
  TestUnipolarVersusBipolar();
  TestOutputENC(sensor);
  TestStationarity(sensor);
  TestAutocorrelations(sensor);
  TestZeroCrossings(sensor);
  TestSpectrumNames(sensor);
  TestNoiseBeforeConvolution(cmp);
  TestSeriesNoiseIsDifferentiated(sensor);
  TestNoiseWithoutTransferFunction(cmp);
  return TEST_SUMMARY("Noise.test");
}
