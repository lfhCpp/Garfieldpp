// What every component has to do, whichever component it is.
//
// A Component is asked for a field through a handful of methods with output
// arguments. Whatever it computes, the way it answers has to obey a few
// rules that do not depend on the physics: it must write its outputs rather
// than add to them, give the same answer to the same question, agree with
// itself when the same quantity is available from two methods, and say so
// when it is asked about a point it knows nothing about.
//
// These rules are worth checking together because a violation of any of
// them is invisible in ordinary use -- the field looks plausible, and only
// the second call, or the caller who did not initialise a variable, sees
// the difference. One of them (the potential of ComponentNeBem2d depending
// on the value passed in) was found that way, in a single class; this test
// asks the same questions of all of them.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "Assert.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/ComponentAnsys121.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/ComponentGrid.hh"
#include "Garfield/ComponentNeBem2d.hh"
#include "Garfield/ComponentParallelPlate.hh"
#include "Garfield/ComponentUser.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/MediumPlastic.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

namespace {

using Point = std::array<double, 3>;

/// A component to be checked, with a point inside its active region, a
/// point outside it, and the label of an electrode (empty if it has none).
struct Subject {
  std::string name;
  Component* cmp = nullptr;
  Point inside;
  Point outside;
  std::string label;
  bool hasOutside = true;
};

/// A medium that is not the one of the component, to be passed in as the
/// initial value of the output argument: a component that reads it instead
/// of writing it is then caught.
MediumPlastic decoy;

/// The output arguments must be written, not added to, and the same
/// question must get the same answer.
void CheckField(const Subject& s) {
  const double x = s.inside[0], y = s.inside[1], z = s.inside[2];
  double ex1 = 0., ey1 = 0., ez1 = 0., v1 = 0.;
  Medium* m1 = nullptr;
  int status1 = -99;
  s.cmp->ElectricField(x, y, z, ex1, ey1, ez1, v1, m1, status1);
  // The point is supposed to be in the active region.
  if (!EXPECT_EQUAL(status1, 0)) return;

  // The same call, with everything preset to something else.
  double ex2 = -999., ey2 = 555., ez2 = -1.e6, v2 = 12345.;
  Medium* m2 = &decoy;
  int status2 = 77;
  s.cmp->ElectricField(x, y, z, ex2, ey2, ez2, v2, m2, status2);
  EXPECT_NEAR(ex2, ex1, 1.e-12 * (1. + std::abs(ex1)));
  EXPECT_NEAR(ey2, ey1, 1.e-12 * (1. + std::abs(ey1)));
  EXPECT_NEAR(ez2, ez1, 1.e-12 * (1. + std::abs(ez1)));
  EXPECT_NEAR(v2, v1, 1.e-12 * (1. + std::abs(v1)));
  EXPECT_EQUAL(status2, status1);
  EXPECT_TRUE(m2 == m1);

  // Asking twice gives the same answer: the component keeps no state that
  // the caller does not know about.
  double ex3 = 0., ey3 = 0., ez3 = 0., v3 = 0.;
  Medium* m3 = nullptr;
  int status3 = -99;
  s.cmp->ElectricField(x, y, z, ex3, ey3, ez3, v3, m3, status3);
  EXPECT_NEAR(ex3, ex1, 1.e-12 * (1. + std::abs(ex1)));
  EXPECT_NEAR(v3, v1, 1.e-12 * (1. + std::abs(v1)));

  // The overload without the potential gives the same field.
  double ex4 = -999., ey4 = -999., ez4 = -999.;
  Medium* m4 = &decoy;
  int status4 = 77;
  s.cmp->ElectricField(x, y, z, ex4, ey4, ez4, m4, status4);
  EXPECT_NEAR(ex4, ex1, 1.e-9 * (1. + std::abs(ex1)));
  EXPECT_NEAR(ey4, ey1, 1.e-9 * (1. + std::abs(ey1)));
  EXPECT_NEAR(ez4, ez1, 1.e-9 * (1. + std::abs(ez1)));
  EXPECT_EQUAL(status4, status1);

  // The medium is the same whichever way it is asked for.
  EXPECT_TRUE(s.cmp->GetMedium(x, y, z) == m1);
}

/// A point the component knows nothing about has to be flagged.
void CheckOutside(const Subject& s) {
  if (!s.hasOutside) return;
  double ex = 0., ey = 0., ez = 0., v = 0.;
  Medium* m = &decoy;
  int status = 0;
  s.cmp->ElectricField(s.outside[0], s.outside[1], s.outside[2], ex, ey, ez, v,
                       m, status);
  EXPECT_TRUE(status != 0);
  // ... and there is no medium there.
  EXPECT_TRUE(m == nullptr);
}

/// The same rules for the weighting field and potential.
void CheckWeighting(const Subject& s) {
  if (s.label.empty()) return;
  // A component that can say which electrodes it has must list the one that
  // was set up. An empty list means the component does not distinguish its
  // electrodes at all -- the maps on a grid, for instance, hold a single
  // unnamed weighting field, which is returned whatever the label. Sensor
  // relies on this list to warn about a label that does not exist.
  const auto labels = s.cmp->GetElectrodeLabels();
  if (!labels.empty()) {
    EXPECT_TRUE(std::find(labels.begin(), labels.end(), s.label) !=
                labels.end());
  } else {
    std::cout << "  " << s.name << " does not enumerate its electrodes.\n";
  }
  const double x = s.inside[0], y = s.inside[1], z = s.inside[2];
  double wx1 = 0., wy1 = 0., wz1 = 0.;
  s.cmp->WeightingField(x, y, z, wx1, wy1, wz1, s.label);
  double wx2 = -999., wy2 = 555., wz2 = -1.e6;
  s.cmp->WeightingField(x, y, z, wx2, wy2, wz2, s.label);
  EXPECT_NEAR(wx2, wx1, 1.e-12 * (1. + std::abs(wx1)));
  EXPECT_NEAR(wy2, wy1, 1.e-12 * (1. + std::abs(wy1)));
  EXPECT_NEAR(wz2, wz1, 1.e-12 * (1. + std::abs(wz1)));

  const double w1 = s.cmp->WeightingPotential(x, y, z, s.label);
  const double w2 = s.cmp->WeightingPotential(x, y, z, s.label);
  EXPECT_NEAR(w2, w1, 1.e-12 * (1. + std::abs(w1)));

  // An electrode that does not exist induces nothing: the weighting field
  // and the weighting potential are zero. (ComponentAnalyticField used to
  // return -1 here, which is the value it uses for "no weighting potential
  // at this point" -- a different thing, and one that Sensor acts on.)
  double ux = -999., uy = -999., uz = -999.;
  s.cmp->WeightingField(x, y, z, ux, uy, uz, "no such electrode");
  EXPECT_NEAR(ux, 0., 1.e-12);
  EXPECT_NEAR(uy, 0., 1.e-12);
  EXPECT_NEAR(uz, 0., 1.e-12);
  const double u = s.cmp->WeightingPotential(x, y, z, "no such electrode");
  EXPECT_NEAR(u, 0., 1.e-12);
}

/// The other half of the electrode-label contract: what the labels are for.
/// A component that is asked about an electrode it does not have returns a
/// weighting field of zero (checked above), so the signal comes out empty --
/// easy to mistake for a physics result. Sensor therefore compares the label
/// against GetElectrodeLabels() when the electrode is added, and says so if
/// it is not among them.
void CheckSensorWarnsAboutUnknownLabel() {
  std::cout << "Sensor::AddElectrode:\n";
  const std::string label = "pad";
  ComponentUser cmp;
  cmp.SetWeightingPotential(
      [](const double, const double y, const double) { return 1. - y / 0.2; },
      label);

  // Capture what the Sensor writes while the electrodes are added.
  std::ostringstream captured;
  std::streambuf* old = std::cerr.rdbuf(captured.rdbuf());
  Sensor good;
  good.AddElectrode(&cmp, label);
  const std::string quiet = captured.str();
  captured.str("");
  Sensor typo;
  typo.AddElectrode(&cmp, "pdd");
  const std::string complaint = captured.str();
  std::cerr.rdbuf(old);

  // The electrode that exists is added without comment; the one that does
  // not is reported, with the labels that are available.
  EXPECT_TRUE(quiet.find("does not have an electrode") == std::string::npos);
  EXPECT_TRUE(complaint.find("does not have an electrode") !=
              std::string::npos);
  EXPECT_TRUE(complaint.find("pdd") != std::string::npos);
  EXPECT_TRUE(complaint.find(label) != std::string::npos);
  // The electrode is added all the same: the component may be completed
  // afterwards, and refusing would be worse than warning.
  EXPECT_EQUAL(typo.GetNumberOfElectrodes(), std::size_t(1));
}

void Check(const Subject& s) {
  std::cout << s.name << ":\n";
  CheckField(s);
  CheckOutside(s);
  CheckWeighting(s);
}

/// Write a small field map for ComponentGrid, as Grid.test does.
std::string WriteMap() {
  const std::string fname = "contract.test.field.txt";
  FILE* f = std::fopen(fname.c_str(), "w");
  if (!f) return "";
  for (int i = 0; i <= 4; ++i) {
    for (int j = 0; j <= 4; ++j) {
      for (int k = 0; k <= 4; ++k) {
        const double x = 0.25 * i, y = 0.25 * j, z = 0.25 * k;
        std::fprintf(f, "%g %g %g %g %g %g %g\n", x, y, z, 1. + x, 2. - y,
                     3. * z, 10. - x + 2. * y);
      }
    }
  }
  std::fclose(f);
  return fname;
}

/// A component that does not act on the periodicity flags must say so, and
/// must not keep them: IsPeriodic and its siblings read the same flags back,
/// so a stored one that is never applied is a field that claims a symmetry it
/// does not have. (ComponentConstant and ComponentUser used to store them and
/// mention it only with debugging switched on.)
void CheckUnsupportedPeriodicity() {
  std::cout << "Unsupported periodicities:\n";
  ComponentConstant constant;
  constant.SetElectricField(0., 0., -1000.);
  ComponentUser user;
  user.SetElectricField([](const double, const double, const double, double& ex,
                           double& ey, double& ez) {
    ex = ey = 0.;
    ez = -1000.;
  });
  std::vector<std::pair<std::string, Component*> > components = {
      {"ComponentConstant", &constant}, {"ComponentUser", &user}};
  for (const auto& c : components) {
    std::ostringstream captured;
    auto* buf = std::cerr.rdbuf(captured.rdbuf());
    c.second->EnablePeriodicityX();
    c.second->EnableMirrorPeriodicityY();
    c.second->EnableAxialPeriodicityZ();
    std::cerr.rdbuf(buf);
    std::cout << "  " << c.first << ": "
              << (captured.str().empty() ? "said nothing" : "warned") << ".\n";
    EXPECT_FALSE(captured.str().empty());
    bool px = false, py = false, pz = false;
    c.second->IsPeriodic(px, py, pz);
    EXPECT_FALSE(px || py || pz);
    c.second->IsMirrorPeriodic(px, py, pz);
    EXPECT_FALSE(px || py || pz);
    c.second->IsAxiallyPeriodic(px, py, pz);
    EXPECT_FALSE(px || py || pz);
    // Switching one off again is not a request and must stay quiet.
    std::ostringstream quiet;
    buf = std::cerr.rdbuf(quiet.rdbuf());
    c.second->EnablePeriodicityX(false);
    std::cerr.rdbuf(buf);
    EXPECT_TRUE(quiet.str().empty());
  }
}

}  // namespace

int main() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);
  std::vector<Subject> subjects;

  // A uniform field in a box.
  ComponentConstant constant;
  constant.SetMedium(&gas);
  constant.SetArea(-1., -1., -1., 1., 1., 1.);
  constant.SetElectricField(0., 0., -1000.);
  constant.SetWeightingField(0., 0., -0.5, "readout");
  constant.SetWeightingPotential(0., 0., 0., 0.);
  subjects.push_back({"ComponentConstant", &constant, {0.2, 0.3, -0.1},
                      {5., 0., 0.}, "readout"});

  // A field given by the user as a function.
  ComponentUser user;
  user.SetMedium(&gas);
  user.SetArea(-1., -1., -1., 1., 1., 1.);
  user.SetElectricField([](const double x, const double y, const double z,
                           double& ex, double& ey, double& ez) {
    ex = 100. * x;
    ey = -50. * y;
    ez = 25. * z;
  });
  user.SetWeightingPotential(
      [](const double, const double y, const double) { return 1. - y; },
      "readout");
  subjects.push_back({"ComponentUser", &user, {0.2, 0.3, -0.1}, {5., 0., 0.},
                      "readout"});

  // A wire in a tube.
  ComponentAnalyticField analytic;
  analytic.SetMedium(&gas);
  analytic.AddTube(1., 0., 0, "tube");
  analytic.AddWire(0., 0., 0.01, 1000., "s");
  subjects.push_back({"ComponentAnalyticField", &analytic, {0.3, 0.2, 0.},
                      {2., 0., 0.}, "s"});

  // The two-dimensional boundary-element solver.
  ComponentNeBem2d nebem;
  nebem.SetMedium(&gas);
  nebem.AddSegment(-1., 0., 1., 0., 0., 20);
  nebem.AddSegment(-1., 1., 1., 1., 100., 20);
  nebem.SetNumberOfDivisions(3);
  if (EXPECT_TRUE(nebem.Initialise())) {
    subjects.push_back({"ComponentNeBem2d", &nebem, {0., 0.5, 0.},
                        {0., 0., 0.}, "", false});
  }

  // A stack of parallel plates.
  ComponentParallelPlate plate;
  plate.Setup(3, {8., 1., 8.}, {0.02, 0.02, 0.02}, -6000., {});
  plate.SetMedium(&gas);
  subjects.push_back({"ComponentParallelPlate", &plate, {0., 0.03, 0.},
                      {0., 1., 0.}, ""});

  // A map on a regular grid.
  ComponentGrid grid;
  const std::string fname = WriteMap();
  if (EXPECT_TRUE(!fname.empty())) {
    EXPECT_TRUE(grid.SetMesh(5, 5, 5, 0., 1., 0., 1., 0., 1.));
    if (EXPECT_TRUE(grid.LoadElectricField(fname, "xyz", true, false))) {
      grid.SetMedium(&gas);
      subjects.push_back({"ComponentGrid", &grid, {0.4, 0.6, 0.3},
                          {5., 0.5, 0.5}, ""});
    }
  }

  // A field map, if the maps of the examples are available.
  ComponentAnsys121 ansys;
  const char* dir = std::getenv("GARFIELD_MAP_DIR");
  if (dir) {
    const std::string d = std::string(dir) + "/Ansys121/fieldmaps/strip/";
    if (EXPECT_TRUE(ansys.Initialise(d + "ELIST.lis", d + "NLIST.lis",
                                     d + "MPLIST.lis", d + "PRNSOL.lis",
                                     "micron"))) {
      for (std::size_t i = 0; i < ansys.GetNumberOfMaterials(); ++i) {
        if (ansys.GetPermittivity(i) < 100.) ansys.SetMedium(i, &gas);
      }
      double x0 = 0., y0 = 0., z0 = 0., x1 = 0., y1 = 0., z1 = 0.;
      if (ansys.GetBoundingBox(x0, y0, z0, x1, y1, z1)) {
        subjects.push_back({"ComponentAnsys121", &ansys,
                            {0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.},
                            {x1 + (x1 - x0), 0.5 * (y0 + y1), 0.}, ""});
      }
    }
  }

  for (const auto& s : subjects) Check(s);
  std::cout << subjects.size() << " components checked.\n";
  EXPECT_GT(subjects.size(), std::size_t(5));

  CheckSensorWarnsAboutUnknownLabel();
  CheckUnsupportedPeriodicity();
  std::remove(fname.c_str());
  return TEST_SUMMARY("ComponentContract.test");
}
