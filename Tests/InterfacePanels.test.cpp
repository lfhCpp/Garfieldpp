// Segment-crossing queries on a set of interface panels.
//
// InterfacePanels stores the triangles (in three dimensions) or segments
// (in two dimensions, or in the (r, z) half-plane for a rotationally
// symmetric map) that separate active from non-active regions, and answers
// the question whether a drift step crosses one of them. All the checks
// below have exact ground truth: the panels are axis-aligned or simple
// enough for the crossing position to be written down, and the acceleration
// grid is compared with a brute-force scan over all panels.

#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <vector>

#include "Assert.hh"
#include "Garfield/InterfacePanels.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"

using namespace Garfield;

namespace {

using Point = std::array<double, 3>;
using Triangle = std::array<Point, 3>;

/// Add a unit square in the plane z = z0, spanning x and y in [0, 1].
void AddSquareZ(InterfacePanels& panels, const double z0) {
  panels.AddTriangle({{{0., 0., z0}, {1., 0., z0}, {1., 1., z0}}});
  panels.AddTriangle({{{0., 0., z0}, {1., 1., z0}, {0., 1., z0}}});
}

/// Add a unit square in the plane x = x0, spanning y and z in [0, 1].
void AddSquareX(InterfacePanels& panels, const double x0) {
  panels.AddTriangle({{{x0, 0., 0.}, {x0, 1., 0.}, {x0, 1., 1.}}});
  panels.AddTriangle({{{x0, 0., 0.}, {x0, 1., 1.}, {x0, 0., 1.}}});
}

/// Housekeeping: adding, counting, removing and clearing panels, and the
/// states in which a query must refuse to answer.
void TestSetup() {
  InterfacePanels panels;
  EXPECT_EQUAL(panels.GetNumberOfPanels(), std::size_t(0));
  // Nothing to build a grid from.
  EXPECT_FALSE(panels.Initialise());
  EXPECT_FALSE(panels.IsInitialised());
  double tc = -1.;
  EXPECT_FALSE(panels.Crossed({0., 0., 0.}, {0., 0., 1.}, tc));

  AddSquareZ(panels, 0.5);
  EXPECT_EQUAL(panels.GetNumberOfPanels(), std::size_t(2));
  // A query before the grid has been built must not answer either.
  EXPECT_FALSE(panels.Crossed({0.5, 0.5, 0.}, {0.5, 0.5, 1.}, tc));
  if (!EXPECT_TRUE(panels.Initialise())) return;
  EXPECT_TRUE(panels.IsInitialised());
  EXPECT_TRUE(panels.Crossed({0.5, 0.5, 0.}, {0.5, 0.5, 1.}, tc));

  // The stored panel must come back as it was added.
  const auto& tri = panels.GetPanel(0);
  EXPECT_NEAR(tri[1][0], 1., 1.e-12);
  EXPECT_NEAR(tri[2][1], 1., 1.e-12);
  EXPECT_NEAR(tri[0][2], 0.5, 1.e-12);

  // Changing the set of panels invalidates the grid; queries against a
  // stale grid would address panels that are no longer there.
  panels.RemovePanel(0);
  EXPECT_EQUAL(panels.GetNumberOfPanels(), std::size_t(1));
  EXPECT_FALSE(panels.IsInitialised());
  EXPECT_FALSE(panels.Crossed({0.5, 0.5, 0.}, {0.5, 0.5, 1.}, tc));
  EXPECT_TRUE(panels.Initialise());

  panels.AddTriangle({{{0., 0., 2.}, {1., 0., 2.}, {1., 1., 2.}}});
  EXPECT_FALSE(panels.IsInitialised());

  // Triangles and segments cannot be mixed.
  panels.AddSegment({0., 0.}, {1., 1.});
  EXPECT_FALSE(panels.Initialise());

  panels.Clear();
  EXPECT_EQUAL(panels.GetNumberOfPanels(), std::size_t(0));
  EXPECT_FALSE(panels.IsInitialised());
}

/// A step crossing a single flat panel: the crossing position is the
/// fraction of the step at which it reaches the plane of the panel.
void TestTriangleCrossing() {
  InterfacePanels panels;
  AddSquareZ(panels, 0.5);
  if (!EXPECT_TRUE(panels.Initialise())) return;

  double tc = -1.;
  // Straight through the middle.
  if (EXPECT_TRUE(panels.Crossed({0.2, 0.2, 0.}, {0.2, 0.2, 1.}, tc))) {
    EXPECT_NEAR(tc, 0.5, 1.e-12);
  }
  // The same, from the other side.
  if (EXPECT_TRUE(panels.Crossed({0.2, 0.2, 1.}, {0.2, 0.2, 0.}, tc))) {
    EXPECT_NEAR(tc, 0.5, 1.e-12);
  }
  // Oblique: crosses the plane at x = y = 0.5, inside the square.
  if (EXPECT_TRUE(panels.Crossed({0.1, 0.1, 0.}, {0.9, 0.9, 1.}, tc))) {
    EXPECT_NEAR(tc, 0.5, 1.e-12);
  }
  // A step that stops short of the panel.
  EXPECT_FALSE(panels.Crossed({0.2, 0.2, 0.}, {0.2, 0.2, 0.4}, tc));
  // Beside the panel: reaches the plane outside the square.
  EXPECT_FALSE(panels.Crossed({1.5, 0.5, 0.}, {1.5, 0.5, 1.}, tc));
  EXPECT_FALSE(panels.Crossed({-0.2, 0.5, 0.}, {-0.2, 0.5, 1.}, tc));
  // A step within the plane of the panel does not cross it.
  EXPECT_FALSE(panels.Crossed({0.2, 0.2, 0.5}, {0.8, 0.8, 0.5}, tc));
  // A step of zero length cannot cross anything.
  EXPECT_FALSE(panels.Crossed({0.2, 0.2, 0.5}, {0.2, 0.2, 0.5}, tc));
}

/// With several panels in the way, the nearest crossing is returned.
void TestNearestCrossing() {
  InterfacePanels panels;
  AddSquareZ(panels, 0.2);
  AddSquareZ(panels, 0.7);
  if (!EXPECT_TRUE(panels.Initialise())) return;

  double tc = -1.;
  if (EXPECT_TRUE(panels.Crossed({0.5, 0.5, 0.}, {0.5, 0.5, 1.}, tc))) {
    EXPECT_NEAR(tc, 0.2, 1.e-12);
  }
  // Coming from the other side, the panel at z = 0.7 is met first.
  if (EXPECT_TRUE(panels.Crossed({0.5, 0.5, 1.}, {0.5, 0.5, 0.}, tc))) {
    EXPECT_NEAR(tc, 0.3, 1.e-12);
  }
}

/// A step that starts on a panel must not be reported as crossing it -- the
/// carrier has just been placed there -- but must still see the next one.
void TestStartAndEndOnPanel() {
  InterfacePanels panels;
  AddSquareZ(panels, 0.5);
  AddSquareZ(panels, 0.75);
  if (!EXPECT_TRUE(panels.Initialise())) return;

  double tc = -1.;
  // Starts on the first panel, ends before the second one.
  EXPECT_FALSE(panels.Crossed({0.5, 0.5, 0.5}, {0.5, 0.5, 0.6}, tc));
  // Starts on the first panel and reaches the second one.
  if (EXPECT_TRUE(panels.Crossed({0.5, 0.5, 0.5}, {0.5, 0.5, 1.}, tc))) {
    EXPECT_NEAR(tc, 0.5, 1.e-12);
  }

  InterfacePanels one;
  AddSquareZ(one, 0.5);
  if (!EXPECT_TRUE(one.Initialise())) return;
  // A step ending exactly on a panel crosses it, at the very end.
  if (EXPECT_TRUE(one.Crossed({0.5, 0.5, 0.}, {0.5, 0.5, 0.5}, tc))) {
    EXPECT_NEAR(tc, 1., 1.e-12);
  }
  // A step ending just short of the panel, within roundoff, is accepted as
  // well (otherwise a panel could slip through the gap between two steps),
  // and the crossing position is clamped to the end of the step.
  const double zEnd = 0.5 * (1. - 1.e-9);
  if (EXPECT_TRUE(one.Crossed({0.5, 0.5, 0.}, {0.5, 0.5, zEnd}, tc))) {
    EXPECT_NEAR(tc, 1., 1.e-12);
  }
  // A step ending clearly short of the panel does not cross it.
  EXPECT_FALSE(one.Crossed({0.5, 0.5, 0.}, {0.5, 0.5, 0.4999}, tc));
}

/// Polygons are triangulated internally; the triangulation has to cover the
/// polygon and nothing else, also if it is not convex.
void TestPolygon() {
  InterfacePanels convex;
  // A square, given as a polygon.
  EXPECT_TRUE(convex.AddPolygon({0., 1., 1., 0.}, {0., 0., 1., 1.},
                                {0.5, 0.5, 0.5, 0.5}));
  EXPECT_EQUAL(convex.GetNumberOfPanels(), std::size_t(2));
  if (!EXPECT_TRUE(convex.Initialise())) return;
  double tc = -1.;
  if (EXPECT_TRUE(convex.Crossed({0.3, 0.7, 0.}, {0.3, 0.7, 1.}, tc))) {
    EXPECT_NEAR(tc, 0.5, 1.e-12);
  }

  // An L-shaped (concave) polygon in the same plane. Ear clipping must not
  // cover the notch, which is outside the polygon.
  InterfacePanels concave;
  EXPECT_TRUE(concave.AddPolygon({0., 2., 2., 1., 1., 0.},
                                 {0., 0., 1., 1., 2., 2.},
                                 {0.5, 0.5, 0.5, 0.5, 0.5, 0.5}));
  EXPECT_EQUAL(concave.GetNumberOfPanels(), std::size_t(4));
  if (!EXPECT_TRUE(concave.Initialise())) return;
  // Inside the two arms of the L.
  EXPECT_TRUE(concave.Crossed({1.5, 0.5, 0.}, {1.5, 0.5, 1.}, tc));
  EXPECT_TRUE(concave.Crossed({0.5, 1.5, 0.}, {0.5, 1.5, 1.}, tc));
  // In the notch, and outside the bounding box.
  EXPECT_FALSE(concave.Crossed({1.5, 1.5, 0.}, {1.5, 1.5, 1.}, tc));
  EXPECT_FALSE(concave.Crossed({2.5, 0.5, 0.}, {2.5, 0.5, 1.}, tc));

  // Fewer than three vertices, or vectors of different length.
  InterfacePanels bad;
  EXPECT_FALSE(bad.AddPolygon({0., 1.}, {0., 1.}, {0., 0.}));
  EXPECT_FALSE(bad.AddPolygon({0., 1., 2.}, {0., 1.}, {0., 0., 0.}));
  EXPECT_EQUAL(bad.GetNumberOfPanels(), std::size_t(0));
  // A degenerate polygon (all vertices on a line) cannot be triangulated.
  EXPECT_FALSE(bad.AddPolygon({0., 1., 2., 3.}, {0., 0., 0., 0.},
                              {0., 0., 0., 0.}));
}

/// Two-dimensional interfaces are segments in the x-y plane, taken to
/// extend to infinity along z.
void TestSegments() {
  InterfacePanels panels;
  // A wall at x = 0.5, for y between 0 and 1.
  panels.AddSegment({0.5, 0.}, {0.5, 1.});
  EXPECT_EQUAL(panels.GetNumberOfPanels(), std::size_t(1));
  if (!EXPECT_TRUE(panels.Initialise())) return;

  double tc = -1.;
  if (EXPECT_TRUE(panels.Crossed({0., 0.5, 0.}, {1., 0.5, 0.}, tc))) {
    EXPECT_NEAR(tc, 0.5, 1.e-12);
  }
  // The result must not depend on z, nor on the z component of the step.
  double tc2 = -1.;
  if (EXPECT_TRUE(panels.Crossed({0., 0.5, 100.}, {1., 0.5, 100.}, tc2))) {
    EXPECT_NEAR(tc2, tc, 1.e-12);
  }
  if (EXPECT_TRUE(panels.Crossed({0., 0.5, -3.}, {1., 0.5, 7.}, tc2))) {
    EXPECT_NEAR(tc2, tc, 1.e-12);
  }
  // Beyond the end of the segment.
  EXPECT_FALSE(panels.Crossed({0., 1.5, 0.}, {1., 1.5, 0.}, tc));
  // Parallel to the segment.
  EXPECT_FALSE(panels.Crossed({0.5, 0., 0.}, {0.5, 1., 0.}, tc));
  // Stopping short of the wall.
  EXPECT_FALSE(panels.Crossed({0., 0.5, 0.}, {0.4, 0.5, 0.}, tc));
}

/// Rotationally symmetric interfaces: the segments live in the (r, z)
/// half-plane and are revolved around one of the axes.
void TestRotational() {
  InterfacePanels panels;
  // Cylinder of radius one, from z = 0 to z = 2.
  panels.AddSegment({1., 0.}, {1., 2.});
  if (!EXPECT_TRUE(panels.Initialise())) return;
  constexpr std::size_t axis = 2;  // Revolve around z.

  double tc = -1.;
  // Radially outwards: r = 1 is reached halfway.
  if (EXPECT_TRUE(panels.CrossedRotational({0., 0., 1.}, {2., 0., 1.}, axis,
                                           tc))) {
    EXPECT_NEAR(tc, 0.5, 1.e-9);
  }
  // A chord at y = 0.5: the wall is met where x^2 = 1 - 0.25.
  const double xc = std::sqrt(0.75);
  if (EXPECT_TRUE(panels.CrossedRotational({-2., 0.5, 1.}, {2., 0.5, 1.},
                                           axis, tc))) {
    EXPECT_NEAR(tc, (2. - xc) / 4., 1.e-9);
  }
  // Slanted, crossing the wall at z = 1, well inside the cylinder.
  if (EXPECT_TRUE(panels.CrossedRotational({0., 0., 0.5}, {2., 0., 1.5},
                                           axis, tc))) {
    EXPECT_NEAR(tc, 0.5, 1.e-9);
  }
  // A step that stays inside the cylinder.
  EXPECT_FALSE(panels.CrossedRotational({0., 0., 1.}, {0.5, 0.5, 1.}, axis,
                                        tc));
  // A step at the right radius but outside the extent of the wall in z.
  EXPECT_FALSE(panels.CrossedRotational({0., 0., 3.}, {2., 0., 3.}, axis,
                                        tc));
  // The same query around another axis: the cylinder is now along x, so a
  // step along x at r = 0 does not meet it.
  EXPECT_FALSE(panels.CrossedRotational({0., 0., 1.}, {2., 0., 1.}, 0, tc));

  // Rotational queries need segments, not triangles.
  InterfacePanels tri;
  AddSquareZ(tri, 0.5);
  EXPECT_TRUE(tri.Initialise());
  EXPECT_FALSE(tri.CrossedRotational({0., 0., 0.}, {0., 0., 1.}, axis, tc));
}

/// Periodic layouts: the step is given in global coordinates and mapped
/// into the base cell, which is where the panels are stored.
void TestFolded() {
  InterfacePanels panels;
  // A wall at x = 0.5 of the base cell, which is the unit cube.
  AddSquareX(panels, 0.5);
  if (!EXPECT_TRUE(panels.Initialise())) return;

  // Simple periodicity along x.
  auto fold = [](const Point& x) {
    return Point{x[0] - std::floor(x[0]), x[1], x[2]};
  };
  double tc = -1.;
  // From x = 0.2 to x = 1.8: the wall is met at x = 0.5 and again in the
  // next copy of the cell, at x = 1.5. The first one is the answer.
  if (EXPECT_TRUE(panels.CrossedFolded({0.2, 0.5, 0.5}, {1.8, 0.5, 0.5},
                                       fold, tc))) {
    EXPECT_NEAR(tc, (0.5 - 0.2) / 1.6, 1.e-9);
  }
  // Starting past the wall of the first copy, the next one is met.
  if (EXPECT_TRUE(panels.CrossedFolded({0.6, 0.5, 0.5}, {1.8, 0.5, 0.5},
                                       fold, tc))) {
    EXPECT_NEAR(tc, (1.5 - 0.6) / 1.2, 1.e-9);
  }
  // A step that stays between two walls.
  EXPECT_FALSE(panels.CrossedFolded({0.6, 0.5, 0.5}, {1.4, 0.5, 0.5}, fold,
                                    tc));
  // Outside the extent of the wall in y, in every copy.
  EXPECT_FALSE(panels.CrossedFolded({0.2, 1.5, 0.5}, {1.8, 1.5, 0.5}, fold,
                                    tc));

  // Mirror periodicity: the cells alternate between the base cell and its
  // reflection, so a step from x = 0.2 to x = 1.9 meets the wall at
  // x = 0.5 and then, mirrored, at x = 1.5.
  auto mirror = [](const Point& x) {
    const double period = 2.;
    double u = x[0] - period * std::floor(x[0] / period);
    if (u > 1.) u = period - u;
    return Point{u, x[1], x[2]};
  };
  if (EXPECT_TRUE(panels.CrossedFolded({0.2, 0.5, 0.5}, {1.9, 0.5, 0.5},
                                       mirror, tc))) {
    EXPECT_NEAR(tc, (0.5 - 0.2) / 1.7, 1.e-9);
  }
  if (EXPECT_TRUE(panels.CrossedFolded({0.7, 0.5, 0.5}, {1.9, 0.5, 0.5},
                                       mirror, tc))) {
    EXPECT_NEAR(tc, (1.5 - 0.7) / 1.2, 1.e-9);
  }
}

/// Brute-force segment/triangle intersection, with the same acceptance
/// window as the class under test: crossings at the very start of the step
/// are ignored, a small overshoot at the end is accepted.
bool CrossedBruteForce(const std::vector<Triangle>& triangles, const Point& xa,
                       const Point& xb, double& tc) {
  constexpr double tMin = 1.e-9;
  constexpr double tOver = 1.e-6;
  constexpr double eps = 1.e-10;
  const Point dir = {xb[0] - xa[0], xb[1] - xa[1], xb[2] - xa[2]};
  double tBest = 2.;
  for (const auto& tri : triangles) {
    const Point e1 = {tri[1][0] - tri[0][0], tri[1][1] - tri[0][1],
                      tri[1][2] - tri[0][2]};
    const Point e2 = {tri[2][0] - tri[0][0], tri[2][1] - tri[0][1],
                      tri[2][2] - tri[0][2]};
    const Point p = {dir[1] * e2[2] - dir[2] * e2[1],
                     dir[2] * e2[0] - dir[0] * e2[2],
                     dir[0] * e2[1] - dir[1] * e2[0]};
    const double det = e1[0] * p[0] + e1[1] * p[1] + e1[2] * p[2];
    if (std::abs(det) < 1.e-300) continue;
    const double invDet = 1. / det;
    const Point sv = {xa[0] - tri[0][0], xa[1] - tri[0][1], xa[2] - tri[0][2]};
    const double u = (sv[0] * p[0] + sv[1] * p[1] + sv[2] * p[2]) * invDet;
    if (u < -eps || u > 1. + eps) continue;
    const Point q = {sv[1] * e1[2] - sv[2] * e1[1], sv[2] * e1[0] - sv[0] * e1[2],
                     sv[0] * e1[1] - sv[1] * e1[0]};
    const double v = (dir[0] * q[0] + dir[1] * q[1] + dir[2] * q[2]) * invDet;
    if (v < -eps || u + v > 1. + eps) continue;
    const double t = (e2[0] * q[0] + e2[1] * q[1] + e2[2] * q[2]) * invDet;
    if (t < tMin || t > 1. + tOver) continue;
    if (t < tBest) tBest = t;
  }
  if (tBest > 1. + tOver) return false;
  tc = std::min(tBest, 1.);
  return true;
}

/// The acceleration grid must not change the answer. Compare it with a scan
/// over all panels, for random panels and random steps.
void TestGridAgainstBruteForce() {
  constexpr std::size_t nTriangles = 200;
  constexpr std::size_t nSteps = 2000;
  InterfacePanels panels;
  std::vector<Triangle> triangles;
  triangles.reserve(nTriangles);
  for (std::size_t i = 0; i < nTriangles; ++i) {
    // Small triangles, scattered over the unit cube, so that most of them
    // occupy a single cell of the grid and the binning is exercised.
    const Point x0 = {RndmUniform(), RndmUniform(), RndmUniform()};
    Triangle tri;
    for (std::size_t k = 0; k < 3; ++k) {
      for (std::size_t j = 0; j < 3; ++j) {
        tri[k][j] = x0[j] + 0.3 * (RndmUniform() - 0.5);
      }
    }
    triangles.push_back(tri);
    panels.AddTriangle(tri);
  }
  if (!EXPECT_TRUE(panels.Initialise())) return;

  std::size_t nCrossed = 0;
  std::size_t nMismatch = 0;
  double maxdt = 0.;
  for (std::size_t i = 0; i < nSteps; ++i) {
    const Point xa = {RndmUniform(), RndmUniform(), RndmUniform()};
    const Point xb = {RndmUniform(), RndmUniform(), RndmUniform()};
    double t1 = -1., t2 = -1.;
    const bool c1 = panels.Crossed(xa, xb, t1);
    const bool c2 = CrossedBruteForce(triangles, xa, xb, t2);
    if (c1 != c2) {
      ++nMismatch;
      continue;
    }
    if (c1) {
      ++nCrossed;
      maxdt = std::max(maxdt, std::abs(t1 - t2));
    }
  }
  std::cout << "Grid vs. brute force: " << nCrossed << " of " << nSteps
            << " steps cross a panel, largest difference in the crossing "
            << "position " << maxdt << ".\n";
  EXPECT_EQUAL(nMismatch, std::size_t(0));
  EXPECT_LE(maxdt, 1.e-12);
  // Make sure the comparison was not trivial.
  EXPECT_GT(nCrossed, std::size_t(100));
}

}  // namespace

int main() {
  RandomEngineRoot engine(1234567);
  Random::SetEngine(engine);

  TestSetup();
  TestTriangleCrossing();
  TestNearestCrossing();
  TestStartAndEndOnPanel();
  TestPolygon();
  TestSegments();
  TestRotational();
  TestFolded();
  TestGridAgainstBruteForce();
  return TEST_SUMMARY("InterfacePanels.test");
}
