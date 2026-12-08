#include <array>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <utility>
#include <vector>

#include "Assert.hh"
#include "Garfield/AvalancheMC.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/ComponentUser.hh"
#include "Garfield/GeometrySimple.hh"
#include "Garfield/SolidBox.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/MediumSilicon.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "UniformGas.hh"

using namespace Garfield;

namespace {

/// A uniform drift gap of thickness d, with the field along -z so that
/// electrons drift towards +z and positive ions towards -z.
struct Gap {
  Gap(const double thickness, const double field) : d(thickness) {
    // Passive by default: a test that wants multiplication or attachment
    // switches it on itself.
    gas.m_alpha = 0.;
    gas.m_eta = 0.;
    cmp.SetMedium(&gas);
    cmp.SetArea(-10., -10., 0., 10., 10., d);
    cmp.SetElectricField(0., 0., -field);
    sensor.AddComponent(&cmp);
  }
  double d;
  Testing::UniformGas gas;
  ComponentConstant cmp;
  Sensor sensor;
};

/// Mean and standard deviation of a sample.
std::pair<double, double> MeanAndRms(const std::vector<double>& v) {
  const double n = v.size();
  double s = 0., s2 = 0.;
  for (const double x : v) {
    s += x;
    s2 += x * x;
  }
  const double mean = s / n;
  return {mean, sqrt(std::max(0., s2 / n - mean * mean) * n / (n - 1.))};
}

/// The most basic statement the class makes: a carrier in a uniform field
/// travels along the field line at the drift velocity of its medium, and
/// arrives at the far electrode. Electrons drift against the field, ions
/// along it -- a sign error would still deliver the carrier somewhere, so
/// the direction is checked explicitly.
void TestUniformDrift() {
  std::cout << "Uniform drift:\n";
  Gap gap(0.5, 1000.);
  gap.gas.m_dl = gap.gas.m_dt = 0.;
  AvalancheMC drift(&gap.sensor);
  drift.SetTimeSteps(1.);

  EXPECT_TRUE(drift.DriftElectron(0., 0., 0., 0.));
  if (EXPECT_EQUAL(drift.GetElectrons().size(), std::size_t(1))) {
    const auto& electron = drift.GetElectrons().front();
    const auto& p0 = electron.path.front();
    const auto& p1 = electron.path.back();
    std::cout << "  electron: z = " << p1.z << " cm at t = " << p1.t
              << " ns.\n";
    // Reaches the far side of the gap, on the field line it started on.
    EXPECT_NEAR(p1.x, 0., 1.e-12);
    EXPECT_NEAR(p1.y, 0., 1.e-12);
    EXPECT_CLOSE(p1.z, gap.d, 1.e-2);
    // Left drift *medium*, not drift area: the medium of a ComponentConstant
    // ends where its area does, and the medium is what the drift loop looks
    // at first. Both are normal terminations.
    EXPECT_EQUAL(electron.status, StatusLeftDriftMedium);
    // Distance and time are consistent with the drift velocity.
    EXPECT_CLOSE((p1.z - p0.z) / (p1.t - p0.t), gap.gas.m_vd, 1.e-6);
  }

  // An ion started halfway across drifts the other way, and slower.
  EXPECT_TRUE(drift.DriftIon(0., 0., 0.5 * gap.d, 0.));
  if (EXPECT_EQUAL(drift.GetIons().size(), std::size_t(1))) {
    const auto& p0 = drift.GetIons().front().path.front();
    const auto& p1 = drift.GetIons().front().path.back();
    std::cout << "  ion: z = " << p1.z << " cm at t = " << p1.t << " ns.\n";
    EXPECT_LT(p1.z, p0.z);
    EXPECT_NEAR(p1.z, 0., 1.e-2);
    EXPECT_CLOSE((p1.z - p0.z) / (p1.t - p0.t), -gap.gas.m_vdi, 1.e-6);
  }
}

/// Spread of a cloud of electrons that have drifted for a fixed time.
/// Returns the rms in x, y and z.
std::array<double, 3> Spread(Gap& gap, const double tMax, const double dt,
                             const std::size_t nEvents) {
  AvalancheMC drift(&gap.sensor);
  drift.SetTimeSteps(dt);
  drift.SetTimeWindow(0., tMax);
  std::vector<double> xs, ys, zs;
  for (std::size_t i = 0; i < nEvents; ++i) {
    drift.DriftElectron(0., 0., 0., 0.);
    const auto& p1 = drift.GetElectrons().front().path.back();
    xs.push_back(p1.x);
    ys.push_back(p1.y);
    zs.push_back(p1.z);
  }
  return {MeanAndRms(xs).second, MeanAndRms(ys).second, MeanAndRms(zs).second};
}

/// The default step model: the smaller of the components' hint and the
/// distance over which the field does a few eV of work (100 m v^2 for
/// electrons, 100 kT for ions).
void TestAutomaticSteps() {
  std::cout << "Automatic steps:\n";
  Gap gap(0.5, 1000.);
  gap.gas.m_dl = gap.gas.m_dt = 0.;
  AvalancheMC drift(&gap.sensor);
  drift.EnableDriftLines(true);
  // No hint from a ComponentConstant. Electron: the collision scale
  // (57 um at 0.01 cm/ns and 1 kV/cm); ion: 100 kT / (q E) = 25 um at
  // 293 K.
  const double dsE = 100. * ElectronMass / (SpeedOfLight * SpeedOfLight) *
                     gap.gas.m_vd * gap.gas.m_vd / 1000.;
  const double dsI = 100. * BoltzmannConstant * gap.gas.GetTemperature() / 1000.;
  EXPECT_TRUE(drift.DriftElectron(0., 0., 0., 0.));
  if (EXPECT_EQUAL(drift.GetElectrons().size(), std::size_t(1))) {
    const auto& path = drift.GetElectrons().front().path;
    std::cout << "  electron: " << path.size() - 1 << " steps of "
              << 1.e4 * dsE << " um.\n";
    EXPECT_CLOSE(path[1].z - path[0].z, dsE, 1.e-9);
    EXPECT_CLOSE(path[2].z - path[1].z, dsE, 1.e-9);
    EXPECT_CLOSE(path.back().z, gap.d, 1.e-2);
  }
  EXPECT_TRUE(drift.DriftIon(0., 0., gap.d, 0.));
  if (EXPECT_EQUAL(drift.GetIons().size(), std::size_t(1))) {
    const auto& path = drift.GetIons().front().path;
    std::cout << "  ion: " << path.size() - 1 << " steps of " << 1.e4 * dsI
              << " um.\n";
    EXPECT_CLOSE(path[0].z - path[1].z, dsI, 1.e-9);
    EXPECT_NEAR(double(path.size() - 1), gap.d / dsI, 5.);
    EXPECT_NEAR(path.back().z, 0., 1.e-2);
  }
  // A component with a hint of 20 um: both carriers take it.
  ComponentUser user;
  user.SetMedium(&gap.gas);
  user.SetArea(-10., -10., 0., 10., 10., gap.d);
  user.SetElectricField([](const double, const double, const double,
                           double& ex, double& ey, double& ez) {
    ex = ey = 0.;
    ez = -1000.;
  });
  user.SetStepSizeHint([](const double, const double, const double) {
    return 20.e-4;
  });
  Sensor sensor(&user);
  AvalancheMC hinted(&sensor);
  hinted.EnableDriftLines(true);
  // (Each Drift call starts a new avalanche, so read one list at a time.)
  EXPECT_TRUE(hinted.DriftElectron(0., 0., 0., 0.));
  if (EXPECT_EQUAL(hinted.GetElectrons().size(), std::size_t(1))) {
    const auto& pe = hinted.GetElectrons().front().path;
    std::cout << "  with a 20 um hint: " << pe.size() - 1
              << " electron steps.\n";
    EXPECT_CLOSE(pe[1].z - pe[0].z, 20.e-4, 1.e-9);
  }
  EXPECT_TRUE(hinted.DriftIon(0., 0., gap.d, 0.));
  if (EXPECT_EQUAL(hinted.GetIons().size(), std::size_t(1))) {
    const auto& pi = hinted.GetIons().front().path;
    std::cout << "  with a 20 um hint: " << pi.size() - 1 << " ion steps.\n";
    EXPECT_CLOSE(pi[0].z - pi[1].z, 20.e-4, 1.e-9);
  }
  // A geometry with a thin solid inside a 1 cm gas volume: a quarter of
  // the foil's 80 um thickness, i.e. 20 um, beats the collision scale and
  // the hundredth of the extent.
  GeometrySimple geo;
  SolidBox volume(0., 0., 0.5, 10., 10., 0.5);
  SolidBox foil(0., 0., 0.5, 10., 10., 0.004);
  geo.AddSolid(&foil, &gap.gas);
  geo.AddSolid(&volume, &gap.gas);
  ComponentConstant cmp;
  cmp.SetGeometry(&geo);
  cmp.SetElectricField(0., 0., -1000.);
  EXPECT_CLOSE(cmp.StepSizeHint(), 20.e-4, 1.e-9);
  Sensor withGeometry(&cmp);
  AvalancheMC inGeometry(&withGeometry);
  inGeometry.EnableDriftLines(true);
  EXPECT_TRUE(inGeometry.DriftElectron(0., 0., 0., 0.));
  if (inGeometry.GetElectrons().size() == 1) {
    const auto& pe = inGeometry.GetElectrons().front().path;
    std::cout << "  with an 80 um foil in the geometry: " << pe.size() - 1
              << " electron steps.\n";
    EXPECT_CLOSE(pe[1].z - pe[0].z, 20.e-4, 1.e-9);
    EXPECT_CLOSE(pe.back().z, 1., 1.e-2);
  }
}

/// After drifting a path length s, the cloud must be a Gaussian of width
/// sigma = D sqrt(s), with the longitudinal and transverse coefficients
/// applied along the right axes, and independent of the integration step.
void TestDiffusion() {
  std::cout << "Diffusion:\n";
  Gap gap(2., 1000.);
  // Make the two coefficients clearly different, so that mixing them up
  // cannot pass.
  gap.gas.m_dl = 0.006;
  gap.gas.m_dt = 0.002;
  constexpr double tMax = 100.;
  const double s = gap.gas.m_vd * tMax;
  const double sigmaL = gap.gas.m_dl * sqrt(s);
  const double sigmaT = gap.gas.m_dt * sqrt(s);
  std::cout << "  path " << s << " cm, expect sigma_l = " << sigmaL
            << " cm, sigma_t = " << sigmaT << " cm.\n";
  constexpr std::size_t nEvents = 2000;
  // The rms of a sample of n has a relative error of 1/sqrt(2n), i.e. 1.6%
  // here; 8% is five standard deviations.
  constexpr double tol = 0.08;
  for (const double dt : {1., 5.}) {
    const auto rms = Spread(gap, tMax, dt, nEvents);
    std::cout << "  step " << dt << " ns: sigma_x = " << rms[0]
              << ", sigma_y = " << rms[1] << ", sigma_z = " << rms[2]
              << " cm.\n";
    EXPECT_CLOSE(rms[0], sigmaT, tol);
    EXPECT_CLOSE(rms[1], sigmaT, tol);
    EXPECT_CLOSE(rms[2], sigmaL, tol);
  }
}

/// The mean avalanche size over a gap must be exp(alpha d). Attachment is
/// switched off so that "number of electrons" cannot be read two ways.
void TestGain() {
  std::cout << "Gain:\n";
  constexpr double d = 0.02;
  Gap gap(d, 1000.);
  gap.gas.m_alpha = 200.;
  gap.gas.m_eta = 0.;
  gap.gas.m_dl = gap.gas.m_dt = 0.;
  AvalancheMC aval(&gap.sensor);
  aval.SetDistanceSteps(5.e-4);
  aval.EnableAttachment(false);
  const double expected = exp(gap.gas.m_alpha * d);
  constexpr std::size_t nEvents = 1000;
  double sum = 0.;
  for (std::size_t i = 0; i < nEvents; ++i) {
    aval.AvalancheElectron(0., 0., 0., 0., false);
    sum += aval.GetAvalancheSize().first;
  }
  const double gain = sum / nEvents;
  // The size of an exponentially distributed avalanche has a relative
  // spread of about one, so the mean is known to 1/sqrt(n) = 3.2%.
  std::cout << "  mean size " << gain << ", expected " << expected << ".\n";
  EXPECT_CLOSE(gain, expected, 0.12);
}

/// Mean avalanche size per seeded physical electron for seeds of
/// multiplicity w. Independent of w for a correct implementation.
double GainPerElectron(Sensor& sensor, const size_t w, const size_t nEvents) {
  AvalancheMC drift;
  drift.SetSensor(&sensor);
  drift.SetDistanceSteps(2.e-5);
  constexpr double d = 10.e-4;
  double sum = 0.;
  for (size_t i = 0; i < nEvents; ++i) {
    drift.AvalancheElectron(0., 0., -0.45 * d, 0., false, w);
    std::size_t ne = 0, ni = 0;
    drift.GetAvalancheSize(ne, ni);
    sum += double(ne) / w;
  }
  return sum / nEvents;
}

/// Attachment of a weighted group must be sampled per carrier:
/// the survival fraction then fluctuates binomially (rel. variance
/// ~ (1-p)/(w p)), not all-or-nothing (rel. variance (1-p)/p).
void TestWeightedAttachment() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);
  constexpr size_t nE = 10;
  gas.SetFieldGrid(100., 100.e3, nE, true);
  constexpr double gap = 0.1;                 // [cm]
  const double eta = std::log(2.) / gap;      // Survival ~ 0.5 over the gap.
  for (size_t i = 0; i < nE; ++i) {
    gas.SetElectronVelocityE(i, 0, 0, 1.e-3);
    // The tables store the logarithm of the attachment coefficient.
    gas.SetElectronAttachment(i, 0, 0, std::log(eta));
  }
  ComponentConstant cmp;
  cmp.SetMedium(&gas);
  cmp.SetArea(-0.05, -0.05, -0.5 * gap, 0.05, 0.05, 0.5 * gap);
  // Electrons drift towards +z.
  cmp.SetElectricField(0., 0., -1000.);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  sensor.SetArea(-0.05, -0.05, -0.5 * gap, 0.05, 0.05, 0.5 * gap);
  AvalancheMC drift;
  drift.SetSensor(&sensor);
  drift.SetDistanceSteps(2.e-3);
  // Disable diffusion so the path length (and thus the survival
  // probability) is deterministic.
  drift.EnableDiffusion(false);

  constexpr size_t w = 100;
  constexpr size_t nEvents = 200;
  double sum = 0., sum2 = 0.;
  for (size_t i = 0; i < nEvents; ++i) {
    drift.DriftElectron(0., 0., -0.5 * gap + 1.e-6, 0., w);
    std::size_t ne = 0, ni = 0;
    drift.GetAvalancheSize(ne, ni);
    const double f = double(ne) / w;  // Surviving fraction.
    sum += f;
    sum2 += f * f;
  }
  const double mean = sum / nEvents;
  const double var = sum2 / nEvents - mean * mean;
  const double relvar = var / (mean * mean);
  std::printf("Attachment: mean survival %.3f, rel. variance %.4f\n", mean,
              relvar);
  EXPECT_NEAR(mean, 0.5, 0.1);
  // All-or-nothing attachment would give a relative variance of
  // (1 - p) / p ~ 1; per-carrier sampling gives (1 - p) / (w p) ~ 0.01.
  EXPECT_LE(relvar, 0.05);
}

/// With a trapping time tau, the surviving fraction of a carrier group must
/// be exp(-t / tau), where t is the time it takes to cross the gap. This has
/// to hold for electrons and holes alike (the hole branch used to divide the
/// rate by the drift speed, which made the survival velocity dependent), and
/// in avalanche mode as well as when simply drifting (the avalanche path used
/// to take the rate for a coefficient per unit length).
void TestTrappingTime() {
  constexpr double d = 200.e-4;  // Gap [cm].
  constexpr double tau = 5.;     // Trapping time [ns].
  MediumSilicon si;
  si.SetTrappingTime(tau, tau);
  ComponentConstant cmp;
  cmp.SetMedium(&si);
  cmp.SetArea(-0.05, -0.05, -0.5 * d, 0.05, 0.05, 0.5 * d);
  // Electrons drift towards +z, holes towards -z.
  constexpr double ez = -1.e4;
  cmp.SetElectricField(0., 0., ez);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  sensor.SetArea(-0.05, -0.05, -0.5 * d, 0.05, 0.05, 0.5 * d);
  AvalancheMC drift(&sensor);
  drift.SetDistanceSteps(1.e-4);
  // Keep the path length (and thus the crossing time) deterministic.
  drift.EnableDiffusion(false);

  constexpr size_t w = 2000;
  for (const bool aval : {false, true}) {
    for (const bool electron : {true, false}) {
      double vx = 0., vy = 0., vz = 0.;
      // Electrons start at the -z face, holes at the +z face.
      const double z0 = electron ? -0.5 * d + 1.e-6 : 0.5 * d - 1.e-6;
      if (electron) {
        si.ElectronVelocity(0., 0., ez, 0., 0., 0., vx, vy, vz);
        if (aval) {
          drift.AvalancheElectron(0., 0., z0, 0., false, w);
        } else {
          drift.DriftElectron(0., 0., z0, 0., w);
        }
      } else {
        si.HoleVelocity(0., 0., ez, 0., 0., 0., vx, vy, vz);
        if (aval) {
          drift.AvalancheHole(0., 0., z0, 0., false, w);
        } else {
          drift.DriftHole(0., 0., z0, 0., w);
        }
      }
      const double v = std::sqrt(vx * vx + vy * vy + vz * vz);
      const double expected = std::exp(-(d / v) / tau);
      std::size_t ne = 0, ni = 0;
      drift.GetAvalancheSize(ne, ni);
      const double f = double(electron ? ne : ni) / w;
      const char* name = electron ? "electrons" : "holes";
      std::printf("Trapping time: %-9s %-9s survival %.3f, expected %.3f\n",
                  aval ? "avalanche" : "drift", name, f, expected);
      // The surviving fraction must follow exp(-t / tau).
      EXPECT_NEAR(f, expected, 0.05);
    }
  }
}

/// Trap density times capture cross-section is an inverse mean free path
/// along the carrier's trajectory, so the capture rate is N_t * sigma * v_th
/// and the surviving fraction over a gap is exp(-N_t * sigma * v_th * t).
/// Lowering the field makes the carriers linger among the same traps and must
/// therefore trap more of them; taking N_t * sigma for an inverse drift length
/// would make the result independent of the field.
void TestTrapCrossSection() {
  constexpr double d = 200.e-4;    // Gap [cm].
  constexpr double nt = 5.e15;     // Trap density [cm-3].
  constexpr double xsec = 1.e-15;  // Cross-section [cm2].
  MediumSilicon si;
  si.SetTrapCrossSection(xsec, xsec);
  si.SetTrapDensity(nt);
  ComponentConstant cmp;
  cmp.SetMedium(&si);
  cmp.SetArea(-0.05, -0.05, -0.5 * d, 0.05, 0.05, 0.5 * d);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  sensor.SetArea(-0.05, -0.05, -0.5 * d, 0.05, 0.05, 0.5 * d);
  AvalancheMC drift(&sensor);
  drift.SetDistanceSteps(1.e-4);
  drift.EnableDiffusion(false);

  const double vth = si.ElectronThermalVelocity();
  constexpr size_t w = 20000;
  for (const double e : {1.e3, 1.e4, 1.e5}) {
    // Electrons drift towards +z.
    cmp.SetElectricField(0., 0., -e);
    double vx = 0., vy = 0., vz = 0.;
    si.ElectronVelocity(0., 0., -e, 0., 0., 0., vx, vy, vz);
    const double v = std::sqrt(vx * vx + vy * vy + vz * vz);
    drift.DriftElectron(0., 0., -0.5 * d + 1.e-6, 0., w);
    size_t trapped = 0;
    for (const auto& ep : drift.GetElectrons()) {
      if (ep.status == StatusAttached) trapped += ep.weight;
    }
    const double f = double(trapped) / w;
    const double expected = 1. - std::exp(-nt * xsec * vth * (d / v));
    std::printf("Trap cross-section: E = %8.3g V/cm, trapped %.3f, "
                "expected %.3f\n", e, f, expected);
    // The trapped fraction must follow 1 - exp(-N * sigma * v_th * t).
    EXPECT_NEAR(f, expected, 0.05);
  }
}

/// The mean gain per physical electron must not depend on the seed
/// multiplicity (weighted seeds represent w co-located electrons).
void TestWeightedGain() {
  MediumSilicon si;
  constexpr double d = 10.e-4;
  ComponentConstant cmp;
  cmp.SetMedium(&si);
  cmp.SetArea(-0.01, -0.01, -0.5 * d, 0.01, 0.01, 0.5 * d);
  cmp.SetElectricField(0., 0., 3.2e5);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  sensor.SetArea(-0.01, -0.01, -0.5 * d, 0.01, 0.01, 0.5 * d);

  const double g1 = GainPerElectron(sensor, 1, 200);
  const double g5 = GainPerElectron(sensor, 5, 200);
  std::printf("Gain per electron: %.3f (w = 1), %.3f (w = 5), ratio %.3f\n",
              g1, g5, g5 / g1);
  // There must be amplification in the first place.
  EXPECT_GT(g1, 1.2);
  EXPECT_NEAR(g5 / g1, 1., 0.2);
}

/// A seed that cannot be transported must still show up in the results. It
/// used to be dropped: DriftLine returns before taking a step, the path comes
/// back empty, and the particle disappeared from the end points and from the
/// counters - an event with fewer carriers than were seeded, reported as a
/// success. Now it is recorded at the seed point, with the status saying
/// what is wrong with it.
void TestInvalidStartPoint() {
  std::cout << "Invalid start points:\n";
  Gap gap(0.5, 1000.);
  AvalancheMC drift(&gap.sensor);
  drift.SetTimeSteps(1.);

  // Outside the medium (the gap runs from z = 0 to z = d). A particle
  // that could not be transported means the call failed.
  EXPECT_FALSE(drift.DriftElectron(0., 0., 2. * gap.d, 0.));
  if (EXPECT_EQUAL(drift.GetElectrons().size(), std::size_t(1))) {
    const auto& electron = drift.GetElectrons().front();
    std::cout << "  outside the medium: status " << electron.status << ", "
              << electron.path.size() << " point(s) at z = "
              << electron.path.front().z << ".\n";
    EXPECT_EQUAL(electron.status, StatusLeftDriftMedium);
    EXPECT_NEAR(electron.path.front().z, 2. * gap.d, 1.e-12);
    // Start and end of the line are the seed point.
    double x0 = 0., y0 = 0., z0 = 0., t0 = 0.;
    double x1 = 0., y1 = 0., z1 = 0., t1 = 0.;
    int status = 0;
    drift.GetElectronEndpoint(0, x0, y0, z0, t0, x1, y1, z1, t1, status);
    EXPECT_NEAR(z0, 2. * gap.d, 1.e-12);
    EXPECT_NEAR(z1, z0, 1.e-12);
    EXPECT_EQUAL(status, StatusLeftDriftMedium);
  }
  // Inside the medium but outside the drift area of the sensor.
  gap.sensor.SetArea(-1., -1., 0., 1., 1., gap.d);
  AvalancheMC drift2(&gap.sensor);
  drift2.SetTimeSteps(1.);
  EXPECT_FALSE(drift2.DriftIon(5., 0., 0.5 * gap.d, 0.));
  if (EXPECT_EQUAL(drift2.GetIons().size(), std::size_t(1))) {
    const auto& ion = drift2.GetIons().front();
    std::cout << "  outside the area:   status " << ion.status << ", "
              << ion.path.size() << " point(s) at x = " << ion.path.front().x
              << ".\n";
    EXPECT_EQUAL(ion.status, StatusLeftDriftArea);
    EXPECT_NEAR(ion.path.front().x, 5., 1.e-12);
  }
  // The multithreaded path has its own copy of the same code.
  AvalancheMC mt(&gap.sensor);
  mt.SetTimeSteps(1.);
  mt.EnableMultithreading(2);
  EXPECT_FALSE(mt.DriftElectron(0., 0., 2. * gap.d, 0.));
  if (EXPECT_EQUAL(mt.GetElectrons().size(), std::size_t(1))) {
    EXPECT_EQUAL(mt.GetElectrons().front().status, StatusLeftDriftMedium);
  }

  // A valid seed in the same run is unaffected.
  AvalancheMC drift3(&gap.sensor);
  drift3.SetTimeSteps(1.);
  EXPECT_TRUE(drift3.DriftElectron(0., 0., 0., 0.));
  EXPECT_EQUAL(drift3.GetElectrons().size(), std::size_t(1));
  EXPECT_EQUAL(drift3.GetElectrons().front().status, StatusLeftDriftMedium);
  EXPECT_GT(drift3.GetElectrons().front().path.size(), std::size_t(1));
}

/// The return value says whether every particle reached a physical end
/// point. A drift line the class had to give up on makes it false; the
/// ordinary ends (here: leaving the medium at the electrode) do not.
void TestReturnValue() {
  std::cout << "Return value:\n";
  // A drift line that ends at the electrode is a success.
  Gap gap(0.5, 1000.);
  AvalancheMC drift(&gap.sensor);
  drift.SetTimeSteps(1.);
  EXPECT_TRUE(drift.DriftElectron(0., 0., 0., 0.));
  EXPECT_EQUAL(drift.GetElectrons().front().status, StatusLeftDriftMedium);

  // Without a field and without diffusion there is nothing to follow, and
  // the class abandons the line.
  Gap dead(0.5, 0.);
  AvalancheMC stuck(&dead.sensor);
  stuck.SetTimeSteps(1.);
  stuck.EnableDiffusion(false);
  const bool ok = stuck.DriftElectron(0., 0., 0.25 * dead.d, 0.);
  std::cout << "  no field: returned " << (ok ? "true" : "false");
  if (EXPECT_EQUAL(stuck.GetElectrons().size(), std::size_t(1))) {
    const int status = stuck.GetElectrons().front().status;
    std::cout << ", status " << status << ".\n";
    EXPECT_EQUAL(status, StatusCalculationAbandoned);
    EXPECT_TRUE(TransportFailed(status));
  }
  EXPECT_FALSE(ok);
}

/// Same for AvalancheMC: a resume with an empty stack keeps the results.
void TestResumeNothing() {
  std::cout << "Nothing to resume:\n";
  Gap gap(0.5, 1000.);
  AvalancheMC drift(&gap.sensor);
  drift.SetTimeSteps(1.);
  EXPECT_TRUE(drift.DriftElectron(0., 0., 0., 0.));
  const std::size_t n = drift.GetElectrons().size();
  std::cout << "  after the drift line: " << n << " end point(s).\n";
  EXPECT_TRUE(drift.ResumeAvalanche());
  EXPECT_EQUAL(drift.GetElectrons().size(), n);
}

}  // namespace

int main() {
  RandomEngineRoot engine(1234567);
  Random::SetEngine(engine);

  TestUniformDrift();
  TestAutomaticSteps();
  TestDiffusion();
  TestGain();

  TestWeightedGain();
  TestWeightedAttachment();
  TestTrappingTime();
  TestTrapCrossSection();
  TestInvalidStartPoint();
  TestReturnValue();
  TestResumeNothing();
  return TEST_SUMMARY("AvalancheMC.test");
}
