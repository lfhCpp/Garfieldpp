#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "Assert.hh"
#include "Garfield/Exceptions.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumMagboltz.hh"

using namespace Garfield;

namespace {

constexpr std::size_t nE = 10;

/// Fill a small transport table with made-up but field-dependent values.
void FillTable(MediumMagboltz& gas) {
  gas.SetComposition("ar", 80., "co2", 20.);
  gas.SetFieldGrid(100., 100.e3, nE, true);
  for (std::size_t i = 0; i < nE; ++i) {
    gas.SetElectronVelocityE(i, 0, 0, 1.e-3 * (1. + 0.1 * i));
    gas.SetElectronTownsend(i, 0, 0, std::log(10. + i));
    gas.SetElectronLongitudinalDiffusion(i, 0, 0, 1.e-4 * (2. + 0.1 * i));
  }
}

/// Drift velocity along z at a field of -e along z.
double DriftVelocity(Medium& gas, const double e) {
  double vx = 0., vy = 0., vz = 0.;
  gas.ElectronVelocity(0, 0, -e, 0, 0, 0, vx, vy, vz);
  return vz;
}

/// Read back a gas file and compare it with the table it was written from.
void TestRoundTrip(const std::string& filename) {
  MediumMagboltz gas;
  FillTable(gas);

  MediumMagboltz gas2;
  if (!EXPECT_TRUE(gas2.LoadGasFile(filename))) return;
  // Compare the drift velocity at an intermediate field.
  constexpr double e = 3.e3;
  const double v1 = DriftVelocity(gas, e);
  EXPECT_GT(v1, 0.);
  EXPECT_CLOSE(DriftVelocity(gas2, e), v1, 1.e-4);
}

/// A truncated gas file must not load successfully.
void TestTruncated(const std::string& filename) {
  // Read the full file and write out a truncated copy.
  std::ifstream infile(filename, std::ios::binary);
  const std::string contents((std::istreambuf_iterator<char>(infile)),
                             std::istreambuf_iterator<char>());
  infile.close();
  const std::string truncated = filename + ".truncated";
  std::ofstream outfile(truncated, std::ios::binary);
  // Cut the file in the middle of the tables.
  outfile << contents.substr(0, (2 * contents.size()) / 3);
  outfile.close();

  MediumMagboltz gas;
  EXPECT_FALSE(gas.LoadGasFile(truncated));
}

/// A gas file with a malformed (non-numeric) table entry must not load.
void TestMalformed(const std::string& filename) {
  std::ifstream infile(filename, std::ios::binary);
  const std::string contents((std::istreambuf_iterator<char>(infile)),
                             std::istreambuf_iterator<char>());
  infile.close();
  // Corrupt a numeric entry in the table section (after the header).
  const auto pos = contents.find("0.1", contents.size() / 2);
  std::string corrupted = contents;
  if (pos != std::string::npos) {
    corrupted.replace(pos, 3, "x.y");
  } else {
    // Fall back to overwriting a chunk in the table region.
    corrupted.replace(corrupted.size() / 2, 3, "x.y");
  }
  const std::string malformed = filename + ".malformed";
  std::ofstream outfile(malformed, std::ios::binary);
  outfile << corrupted;
  outfile.close();

  MediumMagboltz gas;
  EXPECT_FALSE(gas.LoadGasFile(malformed));
}

/// Value written into the table at grid point (ie, ib), chosen so that no
/// two entries are alike and a misplaced one shows up.
double Entry(const std::size_t ie, const std::size_t ib, const double offset) {
  return offset + 1. + ie + 10. * ib;
}

/// Fill every table that a gas file can carry, including the flux and bulk
/// velocities and the time-of-flight rates -- merging a file that has those
/// used to crash.
void FillFully(MediumGas& gas, const std::vector<double>& efields,
               const std::vector<double>& bfields, const double offset) {
  gas.SetComposition("ar", 80., "co2", 20.);
  gas.SetFieldGrid(efields, bfields, {HalfPi});
  for (std::size_t ie = 0; ie < efields.size(); ++ie) {
    for (std::size_t ib = 0; ib < bfields.size(); ++ib) {
      const double v = Entry(ie, ib, offset);
      gas.SetElectronVelocityE(ie, ib, 0, 1.e-3 * v);
      gas.SetElectronVelocityB(ie, ib, 0, 1.e-4 * v);
      gas.SetElectronVelocityExB(ie, ib, 0, 2.e-4 * v);
      gas.SetElectronFluxVelocity(ie, ib, 0, 1.1e-3 * v);
      gas.SetElectronBulkVelocity(ie, ib, 0, 0.9e-3 * v);
      gas.SetElectronLongitudinalDiffusion(ie, ib, 0, 1.e-4 * v);
      gas.SetElectronTransverseDiffusion(ie, ib, 0, 2.e-4 * v);
      gas.SetElectronTownsend(ie, ib, 0, std::log(10. * v));
      gas.SetElectronAttachment(ie, ib, 0, std::log(v));
      gas.SetElectronTOFIonisation(ie, ib, 0, std::log(3. * v));
      gas.SetElectronTOFAttachment(ie, ib, 0, std::log(2. * v));
      gas.SetElectronLorentzAngle(ie, ib, 0, 0.01 * v);
    }
  }
}

/// Check that the entry at (ie, ib) of the merged table is the one that was
/// written for that grid point, in every table.
bool SameEntry(MediumGas& gas, const std::size_t ie, const std::size_t ib,
               const double offset, const std::size_t ieSrc,
               const std::size_t ibSrc) {
  const double v = Entry(ieSrc, ibSrc, offset);
  double x = 0.;
  bool ok = true;
  auto same = [&](const bool got, const double expected, const char* what) {
    if (!got || std::abs(x - expected) > 1.e-6 * std::abs(expected)) {
      ok = false;
      std::cout << "    (" << ie << "," << ib << ") " << what << ": got "
                << (got ? x : -999.) << ", expected " << expected << ".\n";
    }
  };
  same(gas.GetElectronVelocityE(ie, ib, 0, x), 1.e-3 * v, "ElectronVelocityE");
  same(gas.GetElectronFluxVelocity(ie, ib, 0, x), 1.1e-3 * v, "ElectronFluxVelocity");
  same(gas.GetElectronBulkVelocity(ie, ib, 0, x), 0.9e-3 * v, "ElectronBulkVelocity");
  same(gas.GetElectronTOFIonisation(ie, ib, 0, x), std::log(3. * v), "ElectronTOFIonisation");
  same(gas.GetElectronTOFAttachment(ie, ib, 0, x), std::log(2. * v), "ElectronTOFAttachment");
  same(gas.GetElectronTownsend(ie, ib, 0, x), std::log(10. * v), "ElectronTownsend");
  return ok;
}

/// Two datasets computed at different magnetic fields, with the same E grid,
/// must merge into one table that holds both -- the case that used to crash
/// when the flux velocity and TOF tables were present.
void TestMergeB() {
  std::cout << "Merge along B:\n";
  const std::vector<double> efields = {100., 1000., 10000.};
  const std::string f0 = "merge_b0.gas";
  const std::string f2 = "merge_b2.gas";
  {
    MediumMagboltz gas;
    FillFully(gas, efields, {0.}, 0.);
    EXPECT_TRUE(gas.WriteGasFile(f0));
  }
  {
    MediumMagboltz gas;
    FillFully(gas, efields, {2.}, 100.);
    EXPECT_TRUE(gas.WriteGasFile(f2));
  }

  MediumMagboltz gas;
  if (EXPECT_TRUE(gas.LoadGasFile(f0)) && EXPECT_TRUE(gas.MergeGasFile(f2, false))) {
    std::vector<double> e, b, a;
    gas.GetFieldGrid(e, b, a);
    std::cout << "  merged grid: " << e.size() << " E x " << b.size()
              << " B x " << a.size() << " angles.\n";
    EXPECT_EQUAL(e.size(), efields.size());
    if (EXPECT_EQUAL(b.size(), std::size_t(2))) {
      EXPECT_NEAR(b[0], 0., 1.e-6);
      EXPECT_NEAR(b[1], 2., 1.e-6);
      // Both datasets must survive the merge, each in its own B slice.
      bool ok = true;
      for (std::size_t ie = 0; ie < efields.size(); ++ie) {
        if (!SameEntry(gas, ie, 0, 0., ie, 0)) ok = false;
        if (!SameEntry(gas, ie, 1, 100., ie, 0)) ok = false;
      }
      EXPECT_TRUE(ok);
    }
  }
  std::remove(f0.c_str());
  std::remove(f2.c_str());
}

/// Datasets on different E grids, at the same B, merge into the union of
/// the two grids.
void TestMergeE() {
  std::cout << "Merge along E:\n";
  const std::vector<double> e1 = {100., 1000.};
  const std::vector<double> e2 = {5000., 10000.};
  const std::string f1 = "merge_e1.gas";
  const std::string f2 = "merge_e2.gas";
  {
    MediumMagboltz gas;
    FillFully(gas, e1, {0.}, 0.);
    EXPECT_TRUE(gas.WriteGasFile(f1));
  }
  {
    MediumMagboltz gas;
    FillFully(gas, e2, {0.}, 100.);
    EXPECT_TRUE(gas.WriteGasFile(f2));
  }
  MediumMagboltz gas;
  if (EXPECT_TRUE(gas.LoadGasFile(f1)) && EXPECT_TRUE(gas.MergeGasFile(f2, false))) {
    std::vector<double> e, b, a;
    gas.GetFieldGrid(e, b, a);
    std::cout << "  merged grid: " << e.size() << " E points.\n";
    if (EXPECT_EQUAL(e.size(), std::size_t(4))) {
      // The grid must come out sorted, and hold both halves.
      bool sorted = true;
      for (std::size_t i = 1; i < e.size(); ++i) {
        if (e[i] <= e[i - 1]) sorted = false;
      }
      EXPECT_TRUE(sorted);
      bool ok = true;
      for (std::size_t i = 0; i < 2; ++i) {
        if (!SameEntry(gas, i, 0, 0., i, 0)) ok = false;
        if (!SameEntry(gas, i + 2, 0, 100., i, 0)) ok = false;
      }
      EXPECT_TRUE(ok);
    }
  }
  std::remove(f1.c_str());
  std::remove(f2.c_str());
}

/// Merging datasets that do not belong together must be refused, not
/// silently mixed.
void TestMergeMismatch() {
  std::cout << "Merge mismatches:\n";
  const std::vector<double> efields = {100., 1000., 10000.};
  const std::string fArCo2 = "merge_arco2.gas";
  const std::string fNe = "merge_ne.gas";
  const std::string fSkew = "merge_skew.gas";
  {
    MediumMagboltz gas;
    FillFully(gas, efields, {0.}, 0.);
    EXPECT_TRUE(gas.WriteGasFile(fArCo2));
  }
  {
    // A different gas.
    MediumMagboltz gas;
    gas.SetComposition("ne", 100.);
    gas.SetFieldGrid(efields, {0.}, {HalfPi});
    EXPECT_TRUE(gas.WriteGasFile(fNe));
  }
  {
    // The right gas, but neither the E nor the B axis matches, so there is
    // no plane along which the two tables could be joined.
    MediumMagboltz gas;
    FillFully(gas, {200., 2000., 20000.}, {2.}, 0.);
    EXPECT_TRUE(gas.WriteGasFile(fSkew));
  }
  MediumMagboltz gas;
  if (EXPECT_TRUE(gas.LoadGasFile(fArCo2))) {
    EXPECT_THROW(gas.MergeGasFile(fNe, false), Garfield::Exception);
    EXPECT_THROW(gas.MergeGasFile(fSkew, false), Garfield::Exception);
    EXPECT_THROW(gas.MergeGasFile("no_such_file.gas", false),
                 Garfield::Exception);
    // The table must be intact after the refused merges.
    std::vector<double> e, b, a;
    gas.GetFieldGrid(e, b, a);
    EXPECT_EQUAL(e.size(), efields.size());
    EXPECT_EQUAL(b.size(), std::size_t(1));
    EXPECT_TRUE(SameEntry(gas, 1, 0, 0., 1, 0));
  }
  std::remove(fArCo2.c_str());
  std::remove(fNe.c_str());
  std::remove(fSkew.c_str());
}

/// Every gas must have a W value and a Fano factor, and those of a
/// mixture are the average over its components, weighted by fraction.
void TestGasInfo() {
  std::cout << "W value and Fano factor:\n";
  // W and F of the individual components.
  std::map<std::string, std::pair<double, double> > gases;
  for (const std::string& name :
       {"ar", "co2", "ch4", "n2", "ne", "xe", "iC4H10", "cf4",
        "n2 (phelps)"}) {
    MediumMagboltz gas;
    if (!EXPECT_TRUE(gas.SetComposition(name, 100.))) continue;
    const double w = gas.GetW();
    const double f = gas.GetFanoFactor();
    if (!EXPECT_GT(w, 0.) || !EXPECT_GT(f, 0.)) {
      std::cout << "    no W value or Fano factor for " << name
                << ".\n";
    }
    gases[name] = {w, f};
  }

  // A mixture is the average over its components.
  const double wAr = gases["ar"].first;
  const double fAr = gases["ar"].second;
  const double wCO2 = gases["co2"].first;
  const double fCO2 = gases["co2"].second;
  MediumMagboltz mix;
  mix.SetComposition("ar", 80., "co2", 20.);
  EXPECT_NEAR(mix.GetW(), 0.8 * wAr + 0.2 * wCO2, 1.e-6);
  EXPECT_NEAR(mix.GetFanoFactor(), 0.8 * fAr + 0.2 * fCO2, 1.e-6);

  // Loading a gas file must give the same values as setting the
  // composition by hand.
  const std::string filename = "gasinfo.gas";
  if (EXPECT_TRUE(mix.WriteGasFile(filename))) {
    MediumMagboltz gas;
    if (EXPECT_TRUE(gas.LoadGasFile(filename))) {
      EXPECT_NEAR(gas.GetW(), mix.GetW(), 1.e-6);
      EXPECT_NEAR(gas.GetFanoFactor(), mix.GetFanoFactor(), 1.e-6);
    }
  }
  std::remove(filename.c_str());
}

/// A mobility file with a line that is not a pair of numbers must be
/// refused -- the unguarded conversion used to abort the program.
void TestMobilityFile() {
  std::cout << "Ion mobility file:\n";
  const std::string good = "mobility_good.txt";
  {
    std::ofstream outfile(good);
    outfile << "# E/N (Td)   mobility (cm2/(V s))\n"
            << "10. 1.8\n"
            << "100. 1.7\n"
            << "1000. 1.5\n";
  }
  MediumMagboltz gas;
  EXPECT_TRUE(gas.LoadIonMobility(good, true));

  // The same file with a text line in the middle of the data.
  const std::string bad = "mobility_bad.txt";
  {
    std::ofstream outfile(bad);
    outfile << "10. 1.8\n"
            << "not a number here\n"
            << "1000. 1.5\n";
  }
  MediumMagboltz gas2;
  EXPECT_FALSE(gas2.LoadIonMobility(bad, true));
  std::remove(good.c_str());
  std::remove(bad.c_str());
}

/// The transport parameters are tabulated at the pressure and temperature
/// of the gas file and scaled to the density of the gas. Density, not
/// pressure: the same E/N must give the same drift velocity.
void TestDensityScaling() {
  std::cout << "Density scaling:\n";
  MediumMagboltz gas;
  FillTable(gas);
  const double p0 = gas.GetPressure();
  const double t0 = gas.GetTemperature();
  constexpr double e0 = 3.e3;
  const double v0 = DriftVelocity(gas, e0);
  EXPECT_GT(v0, 0.);

  // At the conditions of the table, nothing is scaled.
  gas.SetPressure(p0);
  gas.SetTemperature(t0);
  EXPECT_NEAR(DriftVelocity(gas, e0), v0, 1.e-12 * v0);

  // Doubling the pressure at fixed temperature halves E/N, so the same
  // velocity is found at twice the field.
  gas.SetPressure(2. * p0);
  EXPECT_NEAR(DriftVelocity(gas, 2. * e0), v0, 1.e-12 * v0);
  gas.SetPressure(p0);

  // Doubling the temperature at fixed pressure halves the density, so the
  // same velocity is found at half the field. This is what the scaling by
  // pressure alone used to get wrong (the velocity did not move at all).
  gas.SetTemperature(2. * t0);
  EXPECT_NEAR(DriftVelocity(gas, 0.5 * e0), v0, 1.e-12 * v0);

  // Same density (p and T both doubled) means the same parameters.
  gas.SetPressure(2. * p0);
  EXPECT_NEAR(DriftVelocity(gas, e0), v0, 1.e-12 * v0);

  // The Townsend coefficient scales with the density, the diffusion
  // coefficient with its square root.
  gas.SetPressure(p0);
  gas.SetTemperature(t0);
  double alpha0 = 0., difl0 = 0., dift0 = 0.;
  EXPECT_TRUE(gas.ElectronTownsend(0, 0, -e0, 0, 0, 0, alpha0));
  EXPECT_TRUE(gas.ElectronDiffusion(0, 0, -e0, 0, 0, 0, difl0, dift0));
  EXPECT_GT(alpha0, 0.);
  EXPECT_GT(difl0, 0.);
  // Half the density, at the field that keeps E/N the same.
  gas.SetTemperature(2. * t0);
  double alpha1 = 0., difl1 = 0., dift1 = 0.;
  EXPECT_TRUE(gas.ElectronTownsend(0, 0, -0.5 * e0, 0, 0, 0, alpha1));
  EXPECT_TRUE(gas.ElectronDiffusion(0, 0, -0.5 * e0, 0, 0, 0, difl1, dift1));
  EXPECT_NEAR(alpha1, 0.5 * alpha0, 1.e-9 * alpha0);
  EXPECT_NEAR(difl1, std::sqrt(2.) * difl0, 1.e-9 * difl0);
}

/// The field grid can also be asked for by value, which is what a script
/// wants: the same numbers as the version filling three output vectors.
void TestFieldGridByValue() {
  std::cout << "Field grid returned by value:\n";
  MediumMagboltz gas;
  FillTable(gas);
  std::vector<double> efields, bfields, angles;
  gas.GetFieldGrid(efields, bfields, angles);
  const auto grid = gas.GetFieldGrid();
  if (!EXPECT_EQUAL(grid[0].size(), efields.size())) return;
  EXPECT_EQUAL(grid[1].size(), bfields.size());
  EXPECT_EQUAL(grid[2].size(), angles.size());
  EXPECT_EQUAL(efields.size(), nE);
  for (std::size_t i = 0; i < efields.size(); ++i) {
    EXPECT_NEAR(grid[0][i], efields[i], 0.);
  }
  for (std::size_t i = 0; i < bfields.size(); ++i) {
    EXPECT_NEAR(grid[1][i], bfields[i], 0.);
  }
  for (std::size_t i = 0; i < angles.size(); ++i) {
    EXPECT_NEAR(grid[2][i], angles[i], 0.);
  }
}

/// Excitation and ionisation levels are listed in the header of a gas file
/// and the table has one column per level. The GASOK bits only say whether
/// the rates are meaningful: if they are flagged as absent, the rates are
/// not kept in memory, but the columns must still be written out. Otherwise
/// the records of the new file are shorter than its header announces and it
/// cannot be read back.
void TestRatesFlaggedAbsent() {
  std::cout << "Excitation/ionisation rates flagged as absent:\n";
  const char* dir = std::getenv("GARFIELD_GASFILE_DIR");
  if (!dir) {
    std::cerr << "    GARFIELD_GASFILE_DIR is not set, skipping.\n";
    return;
  }
  // Read a gas file with excitation and ionisation levels.
  const std::string original = std::string(dir) + "/ar.gas";
  std::ifstream infile(original, std::ios::binary);
  if (!infile) {
    std::cerr << "    Could not open " << original << ", skipping.\n";
    return;
  }
  std::string contents((std::istreambuf_iterator<char>(infile)),
                       std::istreambuf_iterator<char>());
  infile.close();
  // Clear the GASOK bits for the excitation and ionisation rates (15, 16),
  // keeping the levels themselves and the columns in the table.
  const std::string tag = "GASOK bits: ";
  const auto pos = contents.find(tag);
  if (!EXPECT_TRUE(pos != std::string::npos)) return;
  const auto bits = pos + tag.size();
  if (!EXPECT_TRUE(contents[bits + 14] == 'T' && contents[bits + 15] == 'T')) {
    return;
  }
  contents[bits + 14] = contents[bits + 15] = 'F';
  const std::string norates = "gasfiletest_norates.gas";
  {
    std::ofstream outfile(norates, std::ios::binary);
    outfile << contents;
  }

  MediumMagboltz gas;
  if (!EXPECT_TRUE(gas.LoadGasFile(norates, true))) return;
  const std::string rewritten = "gasfiletest_rewritten.gas";
  EXPECT_TRUE(gas.WriteGasFile(rewritten));

  MediumMagboltz gas2;
  if (EXPECT_TRUE(gas2.LoadGasFile(rewritten, true))) {
    std::vector<double> efields, bfields, angles;
    gas.GetFieldGrid(efields, bfields, angles);
    EXPECT_FALSE(efields.empty());
    for (std::size_t i = 0; i < efields.size(); ++i) {
      double v1 = 0., v2 = 0.;
      gas.GetElectronVelocityE(i, 0, 0, v1);
      gas2.GetElectronVelocityE(i, 0, 0, v2);
      EXPECT_GT(v1, 0.);
      EXPECT_NEAR(v2, v1, 1.e-12 * v1);
    }
  }
  std::remove(norates.c_str());
  std::remove(rewritten.c_str());
}

}  // namespace

int main() {
  const std::string filename = "gasfiletest.gas";
  MediumMagboltz gas;
  FillTable(gas);
  // The tests that corrupt the file need it to have been written first.
  if (EXPECT_TRUE(gas.WriteGasFile(filename))) {
    TestRoundTrip(filename);
    TestTruncated(filename);
    TestMalformed(filename);
  }
  TestMergeB();
  TestMergeE();
  TestMergeMismatch();
  TestGasInfo();
  TestDensityScaling();
  TestMobilityFile();
  TestRatesFlaggedAbsent();
  TestFieldGridByValue();
  std::remove(filename.c_str());
  std::remove((filename + ".truncated").c_str());
  std::remove((filename + ".malformed").c_str());
  return TEST_SUMMARY("GasFile.test");
}
