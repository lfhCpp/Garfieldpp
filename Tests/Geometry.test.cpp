// Solids, polygons and the simple geometry container.
//
// The solids are checked against the shape they are defined to have: a
// point is inside if the closed form of the body says so, and the bounding
// box is the smallest box containing it. Where a solid is built from a
// profile (the extrusion) or from a body with a bite taken out of it (the
// hole), the checks cover both regions.
//
// Note that the boundary conventions differ: a point exactly on the surface
// of a box, a tube or a sphere counts as inside, one on the surface of a
// wire does not.

#include <array>
#include <cmath>
#include <iostream>
#include <vector>

#include "Assert.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/GeometrySimple.hh"
#include "Garfield/MediumPlastic.hh"
#include "Garfield/Polygon.hh"
#include "Garfield/SolidBox.hh"
#include "Garfield/SolidExtrusion.hh"
#include "Garfield/SolidHole.hh"
#include "Garfield/SolidRidge.hh"
#include "Garfield/SolidSphere.hh"
#include "Garfield/SolidTube.hh"
#include "Garfield/SolidWire.hh"

using namespace Garfield;

namespace {

/// Check the bounding box of a solid against the expected values.
void CheckBoundingBox(const Solid& solid, const double x0, const double y0,
                      const double z0, const double x1, const double y1,
                      const double z1, const double tol = 1.e-12) {
  double xmin = 0., ymin = 0., zmin = 0., xmax = 0., ymax = 0., zmax = 0.;
  if (!EXPECT_TRUE(solid.GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax))) {
    return;
  }
  EXPECT_NEAR(xmin, x0, tol);
  EXPECT_NEAR(ymin, y0, tol);
  EXPECT_NEAR(zmin, z0, tol);
  EXPECT_NEAR(xmax, x1, tol);
  EXPECT_NEAR(ymax, y1, tol);
  EXPECT_NEAR(zmax, z1, tol);
}

void TestBox() {
  SolidBox box(1., 2., 3., 0.5, 1., 1.5);
  EXPECT_TRUE(box.IsBox());
  EXPECT_TRUE(box.IsInside(1., 2., 3., false));
  EXPECT_TRUE(box.IsInside(1.4, 2.9, 4.4, false));
  // The surface belongs to the box.
  EXPECT_TRUE(box.IsInside(1.5, 2., 3., false));
  EXPECT_TRUE(box.IsInside(1., 1., 1.5, false));
  EXPECT_FALSE(box.IsInside(1.6, 2., 3., false));
  EXPECT_FALSE(box.IsInside(1., 3.1, 3., false));
  EXPECT_FALSE(box.IsInside(1., 2., 4.6, false));
  CheckBoundingBox(box, 0.5, 1., 1.5, 1.5, 3., 4.5);
  EXPECT_NEAR(box.GetHalfLengthX(), 0.5, 1.e-12);
  EXPECT_NEAR(box.GetHalfLengthY(), 1., 1.e-12);
  EXPECT_NEAR(box.GetHalfLengthZ(), 1.5, 1.e-12);

  // A box rotated by 90 degrees about y: its local z axis points along x,
  // so the half-lengths along x and z are interchanged.
  SolidBox rotated(0., 0., 0., 0.5, 1., 1.5, 1., 0., 0.);
  EXPECT_TRUE(rotated.IsInside(1.4, 0., 0., false));
  EXPECT_FALSE(rotated.IsInside(1.6, 0., 0., false));
  EXPECT_TRUE(rotated.IsInside(0., 0., 0.4, false));
  EXPECT_FALSE(rotated.IsInside(0., 0., 0.6, false));
}

void TestTube() {
  constexpr double r = 2.;
  constexpr double lz = 3.;
  SolidTube tube(0., 0., 0., r, lz);
  EXPECT_TRUE(tube.IsTube());
  EXPECT_TRUE(tube.IsInside(0., 0., 0., false));
  EXPECT_TRUE(tube.IsInside(1.4, 1.4, 2.9, false));
  // Just inside and just outside the mantle.
  EXPECT_TRUE(tube.IsInside(r - 1.e-6, 0., 0., false));
  EXPECT_FALSE(tube.IsInside(r + 1.e-6, 0., 0., false));
  EXPECT_FALSE(tube.IsInside(1.5, 1.5, 0., false));
  EXPECT_FALSE(tube.IsInside(0., 0., lz + 1.e-6, false));
  CheckBoundingBox(tube, -r, -r, -lz, r, r, lz);
  EXPECT_NEAR(tube.GetOuterRadius(), r, 1.e-12);

  // Hollow tube: the bore is not part of the solid.
  constexpr double ri = 1.;
  SolidTube pipe(0., 0., 0., ri, r, lz);
  EXPECT_FALSE(pipe.IsInside(0., 0., 0., false));
  EXPECT_FALSE(pipe.IsInside(0.5, 0.5, 0., false));
  EXPECT_TRUE(pipe.IsInside(1.5, 0., 0., false));
  EXPECT_NEAR(pipe.GetInnerRadius(), ri, 1.e-12);
  CheckBoundingBox(pipe, -r, -r, -lz, r, r, lz);

  // A tube along x.
  SolidTube along(0., 0., 0., r, lz, 1., 0., 0.);
  EXPECT_TRUE(along.IsInside(2.9, 0., 0., false));
  EXPECT_FALSE(along.IsInside(3.1, 0., 0., false));
  EXPECT_TRUE(along.IsInside(0., 1.9, 0., false));
  EXPECT_FALSE(along.IsInside(0., 2.1, 0., false));
}

void TestSphere() {
  constexpr double r = 2.;
  SolidSphere sphere(1., 0., 0., r);
  EXPECT_TRUE(sphere.IsSphere());
  EXPECT_TRUE(sphere.IsInside(1., 0., 0., false));
  EXPECT_TRUE(sphere.IsInside(1. + r - 1.e-6, 0., 0., false));
  EXPECT_FALSE(sphere.IsInside(1. + r + 1.e-6, 0., 0., false));
  // On the diagonal, at the same distance from the centre.
  const double d = r / sqrt(3.);
  EXPECT_TRUE(sphere.IsInside(1. + 0.99 * d, 0.99 * d, 0.99 * d, false));
  EXPECT_FALSE(sphere.IsInside(1. + 1.01 * d, 1.01 * d, 1.01 * d, false));
  CheckBoundingBox(sphere, 1. - r, -r, -r, 1. + r, r, r);

  // Hollow sphere.
  SolidSphere shell(0., 0., 0., 1., r);
  EXPECT_FALSE(shell.IsInside(0., 0., 0., false));
  EXPECT_FALSE(shell.IsInside(0.5, 0., 0., false));
  EXPECT_TRUE(shell.IsInside(1.5, 0., 0., false));
}

void TestHole() {
  // Box with a conical hole: radius 0.5 at the bottom, 1 at the top.
  constexpr double rLow = 0.5;
  constexpr double rUp = 1.;
  constexpr double lz = 2.;
  SolidHole hole(0., 0., 0., rUp, rLow, 3., 3., lz);
  EXPECT_TRUE(hole.IsHole());
  // Away from the hole, the solid is the box.
  EXPECT_TRUE(hole.IsInside(2.5, 2.5, 0., false));
  EXPECT_TRUE(hole.IsInside(2.5, 0., -lz, false));
  // On the axis the point is in the hole, at the bottom face as well: the
  // hole goes all the way through.
  EXPECT_FALSE(hole.IsInside(0., 0., -lz, false));
  EXPECT_FALSE(hole.IsInside(3.5, 0., 0., false));
  // On the axis, the point is in the hole at every height.
  EXPECT_FALSE(hole.IsInside(0., 0., -0.5 * lz, false));
  EXPECT_FALSE(hole.IsInside(0., 0., 0.5 * lz, false));
  // The radius of the hole grows linearly from the bottom to the top.
  for (const double f : {0., 0.25, 0.5, 0.75, 1.}) {
    const double z = -lz + 2. * lz * f;
    const double r = rLow + f * (rUp - rLow);
    EXPECT_FALSE(hole.IsInside(0.99 * r, 0., z, false));
    EXPECT_TRUE(hole.IsInside(1.01 * r, 0., z, false));
  }
  CheckBoundingBox(hole, -3., -3., -lz, 3., 3., lz);
}

void TestRidge() {
  // A ridge is a prism standing on the plane z = cz, with its apex line at
  // x = cx + offset, running along y. The roof slopes down from the apex to
  // the two edges of the base.
  constexpr double lx = 1.;
  constexpr double ly = 2.;
  constexpr double hz = 1.;
  SolidRidge ridge(0., 0., 0., lx, ly, hz, 0.);
  EXPECT_TRUE(ridge.IsRidge());
  CheckBoundingBox(ridge, -lx, -ly, 0., lx, ly, hz);
  EXPECT_NEAR(ridge.GetRidgeHeight(), hz, 1.e-12);

  // Under the roof, at various positions along the ridge.
  EXPECT_TRUE(ridge.IsInside(0., 0., 0.5, false));
  EXPECT_TRUE(ridge.IsInside(0., 1.9, 0.5, false));
  EXPECT_TRUE(ridge.IsInside(0., -1.9, 0.5, false));
  EXPECT_TRUE(ridge.IsInside(0.4, 0., 0.5, false));
  EXPECT_TRUE(ridge.IsInside(-0.4, 1.5, 0.5, false));
  // Above the roof: at |x| = 0.9 the roof is at z = 0.1.
  EXPECT_FALSE(ridge.IsInside(0.9, 0., 0.9, false));
  EXPECT_FALSE(ridge.IsInside(-0.9, 0., 0.9, false));
  EXPECT_FALSE(ridge.IsInside(0.9, 1.5, 0.9, false));
  // Below the base, above the apex, and beyond the ends.
  EXPECT_FALSE(ridge.IsInside(0., 0., -0.1, false));
  EXPECT_FALSE(ridge.IsInside(0., 0., 1.1, false));
  EXPECT_FALSE(ridge.IsInside(0., 2.1, 0.5, false));
  EXPECT_FALSE(ridge.IsInside(1.1, 0., 0.1, false));

  // An asymmetric ridge: the apex sits at x = 0.5, so the roof on the right
  // falls from z = 1 at x = 0.5 to z = 0 at x = 1.
  SolidRidge tilted(0., 0., 0., lx, ly, hz, 0.5);
  EXPECT_NEAR(tilted.GetRidgeOffset(), 0.5, 1.e-12);
  EXPECT_TRUE(tilted.IsInside(0.75, 0., 0.45, false));
  EXPECT_FALSE(tilted.IsInside(0.75, 0., 0.55, false));
  // ... and on the left from z = 0 at x = -1 to z = 1 at x = 0.5.
  EXPECT_TRUE(tilted.IsInside(-0.25, 0., 0.45, false));
  EXPECT_FALSE(tilted.IsInside(-0.25, 0., 0.55, false));
}

void TestExtrusion() {
  // An L-shaped profile, extruded along z.
  const std::vector<double> xp = {0., 2., 2., 1., 1., 0.};
  const std::vector<double> yp = {0., 0., 1., 1., 2., 2.};
  constexpr double lz = 0.5;
  SolidExtrusion ext(lz, xp, yp);
  EXPECT_TRUE(ext.IsExtrusion());
  // In the two arms of the L.
  EXPECT_TRUE(ext.IsInside(1.5, 0.5, 0., false));
  EXPECT_TRUE(ext.IsInside(0.5, 1.5, 0., false));
  EXPECT_TRUE(ext.IsInside(0.5, 0.5, 0.4, false));
  // In the notch, and outside the profile altogether.
  EXPECT_FALSE(ext.IsInside(1.5, 1.5, 0., false));
  EXPECT_FALSE(ext.IsInside(2.5, 0.5, 0., false));
  // Beyond the ends.
  EXPECT_FALSE(ext.IsInside(0.5, 0.5, 0.6, false));
  EXPECT_FALSE(ext.IsInside(0.5, 0.5, -0.6, false));
  // The bounding box of an extrusion is deliberately generous: it is the
  // box of a sphere large enough to contain the profile in any orientation,
  // not the box of the profile itself.
  const double d = sqrt(2. * 2. + lz * lz);
  CheckBoundingBox(ext, -d, -d, -d, d, d, d);

  std::vector<double> xv, yv;
  if (EXPECT_TRUE(ext.GetProfile(xv, yv))) {
    EXPECT_EQUAL(xv.size(), xp.size());
    EXPECT_EQUAL(yv.size(), yp.size());
  }
}

void TestWire() {
  constexpr double r = 0.01;
  constexpr double lz = 1.;
  SolidWire wire(0., 0., 0., r, lz);
  EXPECT_TRUE(wire.IsWire());
  EXPECT_TRUE(wire.IsInside(0., 0., 0., false));
  EXPECT_TRUE(wire.IsInside(0.5 * r, 0., 0.9, false));
  // The surface counts as inside, as it does for the other solids
  // (see TestSurfaceConvention).
  EXPECT_TRUE(wire.IsInside(r, 0., 0., false));
  EXPECT_FALSE(wire.IsInside(2. * r, 0., 0., false));
  EXPECT_FALSE(wire.IsInside(0., 0., 1.1, false));
  EXPECT_NEAR(wire.GetRadius(), r, 1.e-12);
  CheckBoundingBox(wire, -r, -r, -lz, r, r, lz);
}

/// One statement of the convention: a point exactly on the surface belongs
/// to the solid. It matters where two solids touch, and for a drift line
/// that ends on a boundary. SolidWire used to be the exception.
void TestSurfaceConvention() {
  std::cout << "Surface convention:\n";
  constexpr double r = 2.;
  constexpr double lz = 3.;
  SolidTube tube(0., 0., 0., r, lz);
  EXPECT_TRUE(tube.IsInside(r, 0., 0., false));
  EXPECT_TRUE(tube.IsInside(0., 0., lz, false));
  SolidSphere sphere(0., 0., 0., r);
  EXPECT_TRUE(sphere.IsInside(r, 0., 0., false));
  SolidBox box(0., 0., 0., 1., 1., 1.);
  EXPECT_TRUE(box.IsInside(1., 0., 0., false));
  EXPECT_TRUE(box.IsInside(1., 1., 1., false));
  constexpr double rw = 0.01;
  SolidWire wire(0., 0., 0., rw, lz);
  EXPECT_TRUE(wire.IsInside(rw, 0., 0., false));
  EXPECT_TRUE(wire.IsInside(0., 0., lz, false));
  // The hollow variants: the inner surface belongs to the solid too.
  SolidTube pipe(0., 0., 0., 1., r, lz);
  EXPECT_TRUE(pipe.IsInside(1., 0., 0., false));
  SolidSphere shell(0., 0., 0., 1., r);
  EXPECT_TRUE(shell.IsInside(1., 0., 0., false));
}

/// Point-in-polygon tests, the workhorse of the extrusion and hole solids.
void TestPolygon() {
  // A square.
  const std::vector<double> xs = {0., 1., 1., 0.};
  const std::vector<double> ys = {0., 0., 1., 1.};
  bool inside = false, edge = false;
  Polygon::Inside(xs, ys, 0.5, 0.5, inside, edge);
  EXPECT_TRUE(inside);
  EXPECT_FALSE(edge);
  Polygon::Inside(xs, ys, 1.5, 0.5, inside, edge);
  EXPECT_FALSE(inside);
  EXPECT_FALSE(edge);
  // On an edge and on a corner.
  Polygon::Inside(xs, ys, 1., 0.5, inside, edge);
  EXPECT_TRUE(edge);
  Polygon::Inside(xs, ys, 0., 0., inside, edge);
  EXPECT_TRUE(edge);

  // A concave polygon: the notch is outside.
  const std::vector<double> xl = {0., 2., 2., 1., 1., 0.};
  const std::vector<double> yl = {0., 0., 1., 1., 2., 2.};
  Polygon::Inside(xl, yl, 1.5, 0.5, inside, edge);
  EXPECT_TRUE(inside);
  Polygon::Inside(xl, yl, 1.5, 1.5, inside, edge);
  EXPECT_FALSE(inside);
  Polygon::Inside(xl, yl, 0.5, 1.5, inside, edge);
  EXPECT_TRUE(inside);

  // The area is signed: it changes sign with the orientation.
  EXPECT_NEAR(std::abs(Polygon::Area(xs, ys)), 1., 1.e-12);
  const std::vector<double> xr(xs.rbegin(), xs.rend());
  const std::vector<double> yr(ys.rbegin(), ys.rend());
  EXPECT_NEAR(Polygon::Area(xr, yr), -Polygon::Area(xs, ys), 1.e-12);
  // The L covers three of the four unit squares.
  EXPECT_NEAR(std::abs(Polygon::Area(xl, yl)), 3., 1.e-12);

  EXPECT_TRUE(Polygon::NonTrivial(xs, ys));
  // A polygon of zero area, and one with too few points.
  const std::vector<double> xc = {0., 1., 2.};
  const std::vector<double> yc = {0., 0., 0.};
  EXPECT_FALSE(Polygon::NonTrivial(xc, yc));
  EXPECT_FALSE(Polygon::NonTrivial({0., 1.}, {0., 1.}));

  // A "butterfly": the quadrilateral 0-1-2-3 crosses itself. Reordering the
  // points must turn it into a simple polygon, of the area of the square.
  std::vector<double> xb = {0., 1., 0., 1.};
  std::vector<double> yb = {0., 0., 1., 1.};
  std::vector<double> zb = {0., 0., 0., 0.};
  EXPECT_LT(std::abs(Polygon::Area(xb, yb)), 1.e-12);
  Polygon::EliminateButterflies(xb, yb, zb);
  EXPECT_NEAR(std::abs(Polygon::Area(xb, yb)), 1., 1.e-12);
}

/// The container: which solid a point is in, and what that implies for the
/// medium and the bounding box.
void TestGeometrySimple() {
  MediumPlastic plastic;
  MediumPlastic other;
  GeometrySimple geo;
  // Nothing added yet.
  EXPECT_EQUAL(geo.GetNumberOfSolids(), std::size_t(0));
  EXPECT_TRUE(geo.GetMedium(0., 0., 0.) == nullptr);
  double xmin = 0., ymin = 0., zmin = 0., xmax = 0., ymax = 0., zmax = 0.;
  EXPECT_FALSE(geo.GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax));

  SolidBox box(0., 0., 0., 1., 1., 1.);
  SolidBox far(5., 0., 0., 1., 1., 1.);
  geo.AddSolid(&box, &plastic);
  geo.AddSolid(&far, &other);
  EXPECT_EQUAL(geo.GetNumberOfSolids(), std::size_t(2));
  EXPECT_TRUE(geo.GetMedium(0., 0., 0.) == &plastic);
  EXPECT_TRUE(geo.GetMedium(5., 0., 0.) == &other);
  EXPECT_TRUE(geo.IsInside(0.5, 0.5, 0.5));
  EXPECT_FALSE(geo.IsInside(3., 0., 0.));
  // A point in none of the solids has no medium, unless a medium has been
  // set for the space in between.
  EXPECT_TRUE(geo.GetMedium(3., 0., 0.) == nullptr);
  geo.SetMedium(&plastic);
  EXPECT_TRUE(geo.GetMedium(3., 0., 0.) == &plastic);

  // The bounding box covers all solids.
  if (EXPECT_TRUE(geo.GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax))) {
    EXPECT_NEAR(xmin, -1., 1.e-12);
    EXPECT_NEAR(ymin, -1., 1.e-12);
    EXPECT_NEAR(zmin, -1., 1.e-12);
    EXPECT_NEAR(xmax, 6., 1.e-12);
    EXPECT_NEAR(ymax, 1., 1.e-12);
    EXPECT_NEAR(zmax, 1., 1.e-12);
  }

  // The point is in the bounding box but not in a solid.
  EXPECT_TRUE(geo.IsInBoundingBox(3., 0., 0.));
  EXPECT_FALSE(geo.IsInBoundingBox(0., 0., 5.));

  // Which solid a point is in.
  EXPECT_TRUE(geo.GetSolid(0., 0., 0.) == &box);
  EXPECT_TRUE(geo.GetSolid(5., 0., 0.) == &far);
  EXPECT_TRUE(geo.GetSolid(3., 0., 0.) == nullptr);
  // The solid at a point, together with the medium inside it. Passing a
  // medium must select this overload and not the one taking the
  // "tesselated" flag.
  Medium* medium = nullptr;
  EXPECT_TRUE(geo.GetSolid(0., 0., 0., medium) == &box);
  EXPECT_TRUE(medium == &plastic);
  EXPECT_TRUE(geo.GetSolid(5., 0., 0., medium) == &far);
  EXPECT_TRUE(medium == &other);
  // Outside the solids, the medium is the one filling the rest of the
  // geometry, which is what GetMedium returns there as well.
  EXPECT_TRUE(geo.GetSolid(3., 0., 0., medium) == nullptr);
  EXPECT_TRUE(medium == geo.GetMedium(3., 0., 0.));
  // A boolean still selects the overload taking the tesselation flag.
  EXPECT_TRUE(geo.GetSolid(0., 0., 0., true) == &box);
  // By index.
  medium = nullptr;
  EXPECT_TRUE(geo.GetSolid(std::size_t(0), medium) == &box);
  EXPECT_TRUE(medium == &plastic);

  // Where solids overlap, the one that was added first wins.
  GeometrySimple overlap;
  SolidBox first(0., 0., 0., 1., 1., 1.);
  SolidBox second(0.5, 0., 0., 1., 1., 1.);
  overlap.AddSolid(&first, &plastic);
  overlap.AddSolid(&second, &other);
  EXPECT_TRUE(overlap.GetMedium(0.75, 0., 0.) == &plastic);
  EXPECT_TRUE(overlap.GetMedium(1.25, 0., 0.) == &other);

  geo.Clear();
  EXPECT_EQUAL(geo.GetNumberOfSolids(), std::size_t(0));
}


/// Properties of the set of panels describing the surface of a solid.
struct PanelStats {
  std::size_t nPanels = 0;
  double area = 0.;                          ///< Total area.
  std::array<double, 3> vectorArea = {0., 0., 0.};  ///< Sum of A * n.
  double volume = 0.;                        ///< From the divergence theorem.
  double maxNonUnit = 0.;    ///< Largest deviation of |n| from one.
  double maxNonPerp = 0.;    ///< Largest deviation of |n . n_geometric| from one.
  double maxNonPlanar = 0.;  ///< Largest out-of-plane excursion of a vertex.
  bool sameId = true;        ///< All panels refer to the solid they belong to.
};

/// Collect the panels of a solid and work out the properties above.
///
/// The panels of a closed body satisfy two exact relations, whatever the
/// shape and however finely it is tesselated: the areas weighted with the
/// outward normals add up to zero, and the divergence theorem applied to
/// the vector field x gives three times the volume,
///   3 V = sum over panels of (centroid . normal) * area.
/// Both use the normal stored with the panel, so they only come out right
/// if those normals are the outward ones.
bool Panels(Solid& solid, PanelStats& stats) {
  std::vector<Panel> panels;
  if (!EXPECT_TRUE(solid.SolidPanels(panels))) return false;
  stats.nPanels = panels.size();
  for (const auto& panel : panels) {
    const std::size_t nv = panel.xv.size();
    if (!EXPECT_GE(nv, std::size_t(3))) continue;
    if (!EXPECT_EQUAL(panel.yv.size(), nv)) continue;
    if (!EXPECT_EQUAL(panel.zv.size(), nv)) continue;
    if (panel.volume != solid.GetId()) stats.sameId = false;

    const std::array<double, 3> n = {panel.a, panel.b, panel.c};
    const double nmag = sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    stats.maxNonUnit = std::max(stats.maxNonUnit, std::abs(nmag - 1.));
    if (nmag < 1.e-12) continue;

    // Signed area and area centroid, from a fan triangulation about the
    // first vertex. The signs are taken with respect to the stored normal,
    // so that a polygon which is not convex is treated correctly.
    const std::array<double, 3> v0 = {panel.xv[0], panel.yv[0], panel.zv[0]};
    double aSigned = 0.;
    std::array<double, 3> centroid = {0., 0., 0.};
    std::array<double, 3> vectorArea = {0., 0., 0.};
    for (std::size_t i = 1; i + 1 < nv; ++i) {
      const std::array<double, 3> e1 = {panel.xv[i] - v0[0],
                                        panel.yv[i] - v0[1],
                                        panel.zv[i] - v0[2]};
      const std::array<double, 3> e2 = {panel.xv[i + 1] - v0[0],
                                        panel.yv[i + 1] - v0[1],
                                        panel.zv[i + 1] - v0[2]};
      const std::array<double, 3> cross = {e1[1] * e2[2] - e1[2] * e2[1],
                                           e1[2] * e2[0] - e1[0] * e2[2],
                                           e1[0] * e2[1] - e1[1] * e2[0]};
      for (std::size_t k = 0; k < 3; ++k) vectorArea[k] += 0.5 * cross[k];
      const double s = 0.5 * (cross[0] * n[0] + cross[1] * n[1] +
                              cross[2] * n[2]) / nmag;
      aSigned += s;
      for (std::size_t k = 0; k < 3; ++k) {
        const double vk = k == 0 ? panel.xv[i] : (k == 1 ? panel.yv[i]
                                                         : panel.zv[i]);
        const double wk = k == 0 ? panel.xv[i + 1]
                                 : (k == 1 ? panel.yv[i + 1]
                                           : panel.zv[i + 1]);
        centroid[k] += s * (v0[k] + vk + wk) / 3.;
      }
    }
    const double a = std::abs(aSigned);
    if (a < 1.e-12) continue;
    for (std::size_t k = 0; k < 3; ++k) centroid[k] /= aSigned;

    // The stored normal must be perpendicular to the panel.
    const double vaMag = sqrt(vectorArea[0] * vectorArea[0] +
                              vectorArea[1] * vectorArea[1] +
                              vectorArea[2] * vectorArea[2]);
    if (vaMag > 1.e-12) {
      const double dot = (vectorArea[0] * n[0] + vectorArea[1] * n[1] +
                          vectorArea[2] * n[2]) / (vaMag * nmag);
      stats.maxNonPerp = std::max(stats.maxNonPerp, std::abs(std::abs(dot) - 1.));
    }
    // The vertices must lie in one plane.
    for (std::size_t i = 0; i < nv; ++i) {
      const double d = ((panel.xv[i] - centroid[0]) * n[0] +
                        (panel.yv[i] - centroid[1]) * n[1] +
                        (panel.zv[i] - centroid[2]) * n[2]) / nmag;
      stats.maxNonPlanar = std::max(stats.maxNonPlanar, std::abs(d) / sqrt(a));
    }

    stats.area += a;
    for (std::size_t k = 0; k < 3; ++k) stats.vectorArea[k] += a * n[k] / nmag;
    stats.volume += a * (centroid[0] * n[0] + centroid[1] * n[1] +
                         centroid[2] * n[2]) / (3. * nmag);
  }
  return true;
}

/// Checks that hold for the panels of any closed solid.
void CheckPanels(const PanelStats& stats, const char* name) {
  std::cout << name << ": " << stats.nPanels << " panels, area "
            << stats.area << ", volume " << stats.volume << ".\n";
  EXPECT_TRUE(stats.sameId);
  EXPECT_LE(stats.maxNonUnit, 1.e-9);
  EXPECT_LE(stats.maxNonPerp, 1.e-9);
  EXPECT_LE(stats.maxNonPlanar, 1.e-9);
  // The surface is closed and the normals point outwards.
  const double closure = sqrt(stats.vectorArea[0] * stats.vectorArea[0] +
                              stats.vectorArea[1] * stats.vectorArea[1] +
                              stats.vectorArea[2] * stats.vectorArea[2]);
  EXPECT_LE(closure, 1.e-9 * stats.area);
  EXPECT_GT(stats.volume, 0.);
}

/// Panels of the solids that are made of flat faces: their area and volume
/// are known exactly.
void TestPanelsFlat() {
  constexpr double lx = 1., ly = 2., lz = 3.;
  SolidBox box(0., 0., 0., lx, ly, lz);
  PanelStats stats;
  if (Panels(box, stats)) {
    CheckPanels(stats, "Box");
    EXPECT_EQUAL(stats.nPanels, std::size_t(6));
    EXPECT_NEAR(stats.area, 8. * (lx * ly + ly * lz + lx * lz), 1.e-9);
    EXPECT_NEAR(stats.volume, 8. * lx * ly * lz, 1.e-9);
  }

  // Neither area nor volume may depend on the orientation.
  SolidBox rotated(1., -2., 3., lx, ly, lz, 1., 2., 3.);
  PanelStats statsRotated;
  if (Panels(rotated, statsRotated)) {
    CheckPanels(statsRotated, "Box (rotated and shifted)");
    EXPECT_NEAR(statsRotated.area, stats.area, 1.e-9);
    EXPECT_NEAR(statsRotated.volume, stats.volume, 1.e-9);
  }

  // A ridge is a prism: base, two end triangles and two roof faces.
  constexpr double hz = 1.;
  SolidRidge ridge(0., 0., 0., lx, ly, hz, 0.);
  PanelStats statsRidge;
  if (Panels(ridge, statsRidge)) {
    CheckPanels(statsRidge, "Ridge");
    EXPECT_EQUAL(statsRidge.nPanels, std::size_t(5));
    const double roof = 2. * ly * sqrt(lx * lx + hz * hz);
    EXPECT_NEAR(statsRidge.area, 4. * lx * ly + 2. * lx * hz + 2. * roof,
                1.e-9);
    EXPECT_NEAR(statsRidge.volume, 2. * lx * ly * hz, 1.e-9);
  }

  // An extrusion of an L-shaped (non-convex) profile: the lids are the
  // profile itself, so its area enters directly.
  const std::vector<double> xp = {0., 2., 2., 1., 1., 0.};
  const std::vector<double> yp = {0., 0., 1., 1., 2., 2.};
  constexpr double lzExt = 0.5;
  SolidExtrusion ext(lzExt, xp, yp);
  PanelStats statsExt;
  if (Panels(ext, statsExt)) {
    CheckPanels(statsExt, "Extrusion");
    const double aProfile = std::abs(Polygon::Area(xp, yp));
    EXPECT_NEAR(statsExt.volume, aProfile * 2. * lzExt, 1.e-9);
    // Two lids and one face per segment of the profile.
    double perimeter = 0.;
    for (std::size_t i = 0; i < xp.size(); ++i) {
      const std::size_t j = (i + 1) % xp.size();
      perimeter += sqrt(pow(xp[j] - xp[i], 2) + pow(yp[j] - yp[i], 2));
    }
    EXPECT_NEAR(statsExt.area, 2. * aProfile + perimeter * 2. * lzExt, 1.e-9);
  }
}

/// Panels of the solids with curved surfaces. Those are approximated by
/// polygons, so the volume is that of the polyhedron, which is known too.
void TestPanelsCurved() {
  constexpr double r = 2.;
  constexpr double lz = 3.;
  constexpr std::size_t nSectors = 4;
  // The circle is approximated by a polygon with 4 (n - 1) corners, whose
  // corners are on the circle.
  const double nP = 4. * (nSectors - 1);
  const double aPolygon = 0.5 * nP * r * r * sin(TwoPi / nP);

  SolidTube tube(0., 0., 0., r, lz);
  tube.SetSectors(nSectors);
  PanelStats stats;
  if (Panels(tube, stats)) {
    CheckPanels(stats, "Tube");
    // Two lids and one face per side of the polygon.
    EXPECT_EQUAL(stats.nPanels, std::size_t(nP) + 2);
    EXPECT_NEAR(stats.volume, aPolygon * 2. * lz, 1.e-9);
    // The tesselated body is inscribed in the tube.
    EXPECT_LT(stats.volume, Pi * r * r * 2. * lz);
  }

  // Hollow tube: the difference of the two polygons.
  constexpr double ri = 1.;
  SolidTube pipe(0., 0., 0., ri, r, lz);
  pipe.SetSectors(nSectors);
  PanelStats statsPipe;
  if (Panels(pipe, statsPipe)) {
    CheckPanels(statsPipe, "Tube (hollow)");
    const double aInner = 0.5 * nP * ri * ri * sin(TwoPi / nP);
    EXPECT_NEAR(statsPipe.volume, (aPolygon - aInner) * 2. * lz, 1.e-9);
  }

  // Sphere: the volume of the tesselated body approaches that of the
  // sphere from below.
  SolidSphere sphere(1., -1., 2., r);
  PanelStats statsSphere;
  if (Panels(sphere, statsSphere)) {
    CheckPanels(statsSphere, "Sphere");
    const double vSphere = 4. * Pi * r * r * r / 3.;
    const double aSphere = 4. * Pi * r * r;
    // The default tesselation is coarse (ten meridians), so the polyhedron
    // is a few per cent smaller than the sphere it is inscribed in.
    EXPECT_LT(statsSphere.volume, vSphere);
    EXPECT_GT(statsSphere.volume, 0.9 * vSphere);
    EXPECT_LT(statsSphere.area, aSphere);
    EXPECT_GT(statsSphere.area, 0.9 * aSphere);
    // Refining the tesselation must approach the sphere from below.
    sphere.SetMeridians(30);
    PanelStats fine;
    if (Panels(sphere, fine)) {
      CheckPanels(fine, "Sphere (30 meridians)");
      EXPECT_GT(fine.nPanels, statsSphere.nPanels);
      EXPECT_LT(fine.volume, vSphere);
      EXPECT_GT(fine.volume, statsSphere.volume);
      EXPECT_GT(fine.volume, 0.98 * vSphere);
      EXPECT_LT(fine.area, aSphere);
      EXPECT_GT(fine.area, statsSphere.area);
    }
  }

  // A box with a hole in it: the volume is that of the box minus the
  // frustum that has been taken out.
  constexpr double rLow = 0.5;
  constexpr double rUp = 1.;
  constexpr double lBox = 3.;
  constexpr double lzHole = 2.;
  SolidHole hole(0., 0., 0., rUp, rLow, lBox, lBox, lzHole);
  hole.SetSectors(nSectors);
  PanelStats statsHole;
  if (Panels(hole, statsHole)) {
    CheckPanels(statsHole, "Hole");
    // Volume of a frustum with polygonal cross-section.
    const double a1 = 0.5 * nP * rLow * rLow * sin(TwoPi / nP);
    const double a2 = 0.5 * nP * rUp * rUp * sin(TwoPi / nP);
    const double vHole = (2. * lzHole / 3.) * (a1 + a2 + sqrt(a1 * a2));
    const double vBox = 8. * lBox * lBox * lzHole;
    EXPECT_NEAR(statsHole.volume, vBox - vHole, 1.e-9);
  }

  // A wire is a line charge, not a body: it has no panels.
  SolidWire wire(0., 0., 0., 0.01, 1.);
  std::vector<Panel> panels;
  EXPECT_TRUE(wire.SolidPanels(panels));
  EXPECT_TRUE(panels.empty());
}

}  // namespace

int main() {
  TestBox();
  TestTube();
  TestSphere();
  TestHole();
  TestRidge();
  TestExtrusion();
  TestWire();
  TestSurfaceConvention();
  TestPolygon();
  TestPanelsFlat();
  TestPanelsCurved();
  TestGeometrySimple();
  return TEST_SUMMARY("Geometry.test");
}
