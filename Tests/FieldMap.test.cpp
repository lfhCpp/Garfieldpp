#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>

#include "Assert.hh"
#include "Garfield/ComponentComsol.hh"
#include "Garfield/ComponentFieldMap.hh"
#include "Garfield/MediumMagboltz.hh"

using namespace Garfield;

namespace {

/// Test potential (linear, so both element orders interpolate it exactly).
double Phi(const double x, const double y, const double z) {
  return 2. + 3. * x - 5. * y + 7. * z;
}
/// Weighting potential.
double W(const double x, const double /*y*/, const double /*z*/) { return x; }

/// Field map on a unit cube, split into six linear tetrahedra
/// (Kuhn split along the main diagonal).
class LinearTetMap : public ComponentFieldMap {
 public:
  LinearTetMap(Medium* medium) : ComponentFieldMap("LinearTetMap") {
    m_elementType = ElementType::LinearTetrahedron;
    m_is3d = true;
    // Corner nodes of the unit cube (index = i + 2 j + 4 k).
    for (int k = 0; k < 2; ++k) {
      for (int j = 0; j < 2; ++j) {
        for (int i = 0; i < 2; ++i) {
          Node node;
          node.x = i;
          node.y = j;
          node.z = k;
          m_nodes.push_back(std::move(node));
        }
      }
    }
    // Kuhn split: one tetrahedron per permutation of the axes; all six
    // share the main diagonal from (0, 0, 0) to (1, 1, 1).
    constexpr int perms[6][3] = {{1, 2, 4}, {1, 4, 2}, {2, 1, 4},
                                 {2, 4, 1}, {4, 1, 2}, {4, 2, 1}};
    for (const auto& p : perms) {
      Element element;
      element.emap[0] = 0;
      element.emap[1] = p[0];
      element.emap[2] = p[0] + p[1];
      element.emap[3] = 7;
      element.matmap = 0;
      m_elements.push_back(std::move(element));
      m_degenerate.push_back(false);
    }
    Material material;
    material.eps = 1.;
    material.driftmedium = true;
    material.medium = medium;
    m_materials.push_back(std::move(material));
    // Potentials at the nodes.
    for (const auto& node : m_nodes) {
      m_pot.push_back(Phi(node.x, node.y, node.z));
      m_wpot["s"].push_back(W(node.x, node.y, node.z));
    }
    m_mapvmin = *std::min_element(m_pot.begin(), m_pot.end());
    m_mapvmax = *std::max_element(m_pot.begin(), m_pot.end());
    m_ready = true;
    Prepare();
  }
};

/// Tolerance for quantities that are interpolated exactly.
constexpr double tol = 1.e-12;

/// Probe points inside different tetrahedra, on faces and edges.
const double points[][3] = {{0.7, 0.3, 0.1},   {0.1, 0.8, 0.3},
                            {0.3, 0.1, 0.8},   {0.5, 0.5, 0.5},
                            {0.25, 0.25, 0.7}, {0., 0., 0.5},
                            {1., 1., 1.},      {0.5, 0.5, 0.}};

/// A linear potential must be interpolated exactly, everywhere in the mesh.
void TestInterpolation(ComponentFieldMap& cmp) {
  for (const auto& p : points) {
    double ex = 0., ey = 0., ez = 0., v = 0.;
    Medium* medium = nullptr;
    int status = -99;
    cmp.ElectricField(p[0], p[1], p[2], ex, ey, ez, v, medium, status);
    if (!EXPECT_EQUAL(status, 0)) continue;
    EXPECT_NEAR(v, Phi(p[0], p[1], p[2]), tol);
    EXPECT_NEAR(ex, -3., tol);
    EXPECT_NEAR(ey, 5., tol);
    EXPECT_NEAR(ez, -7., tol);
    // Weighting potential and field.
    EXPECT_NEAR(cmp.WeightingPotential(p[0], p[1], p[2], "s"),
                W(p[0], p[1], p[2]), tol);
    double wx = 0., wy = 0., wz = 0.;
    cmp.WeightingField(p[0], p[1], p[2], wx, wy, wz, "s");
    EXPECT_NEAR(wx, -1., tol);
    EXPECT_NEAR(wy, 0., tol);
    EXPECT_NEAR(wz, 0., tol);
  }
}

/// A point outside the mesh must be flagged as such.
void TestOutside(ComponentFieldMap& cmp) {
  double ex = 0., ey = 0., ez = 0., v = 0.;
  Medium* medium = nullptr;
  int status = 0;
  cmp.ElectricField(1.5, 0.5, 0.5, ex, ey, ez, v, medium, status);
  EXPECT_EQUAL(status, -6);
}

/// Elements and nodes must be counted correctly, and the element volumes
/// must add up to the volume of the cube.
void TestBookkeeping(ComponentFieldMap& cmp) {
  EXPECT_EQUAL(cmp.GetNumberOfElements(), size_t(6));
  EXPECT_EQUAL(cmp.GetNumberOfNodes(), size_t(8));
  double vsum = 0.;
  for (size_t i = 0; i < 6; ++i) {
    double vol = 0., dmin = 0., dmax = 0.;
    cmp.GetElement(i, vol, dmin, dmax);
    vsum += vol;
  }
  EXPECT_NEAR(vsum, 1., tol);
}

/// Import a first-order Comsol field map of the same cube
/// (written out by the test itself) and check the interpolation.
void TestComsolLinearImport(Medium* medium) {
  // Mesh file: unit cube, six linear tetrahedra (Kuhn split).
  std::ofstream fmesh("fieldmaptest_mesh.mphtxt");
  fmesh << "# Created by the Garfield++ FieldMap test\n"
        << "3 # sdim\n"
        << "8 # number of mesh points\n"
        << "# Mesh point coordinates\n"
        << "0 0 0\n1 0 0\n0 1 0\n1 1 0\n"
        << "0 0 1\n1 0 1\n0 1 1\n1 1 1\n"
        << "3 tet # type name\n"
        << "4 # number of nodes per element\n"
        << "6 # number of elements\n"
        << "# Elements\n"
        << "0 1 3 7\n0 1 5 7\n0 2 3 7\n"
        << "0 2 6 7\n0 4 5 7\n0 4 6 7\n"
        << "# Geometric entity indices\n"
        << "1\n1\n1\n1\n1\n1\n";
  fmesh.close();
  // Materials file: one material, unit permittivity, domain 1.
  std::ofstream fmat("fieldmaptest_mat.txt");
  fmat << "1\n1.0\n1\n1 0\n";
  fmat.close();
  // Potentials at the nodes.
  std::ofstream ffield("fieldmaptest_field.txt");
  ffield << "% Model: Garfield++ FieldMap test\n"
         << "% Length unit: cm\n"
         << "% x y z V (V)\n";
  for (int k = 0; k < 2; ++k) {
    for (int j = 0; j < 2; ++j) {
      for (int i = 0; i < 2; ++i) {
        ffield << i << " " << j << " " << k << " "
               << Phi(i, j, k) << "\n";
      }
    }
  }
  ffield.close();

  ComponentComsol cmp;
  bool ok = cmp.Initialise("fieldmaptest_mesh.mphtxt", "fieldmaptest_mat.txt",
                           "fieldmaptest_field.txt", "cm");
  std::remove("fieldmaptest_mesh.mphtxt");
  std::remove("fieldmaptest_mat.txt");
  std::remove("fieldmaptest_field.txt");
  if (!EXPECT_TRUE(ok)) return;
  cmp.SetGas(medium);

  for (const auto& p : points) {
    double ex = 0., ey = 0., ez = 0., v = 0.;
    Medium* m = nullptr;
    int status = -99;
    cmp.ElectricField(p[0], p[1], p[2], ex, ey, ez, v, m, status);
    if (!EXPECT_EQUAL(status, 0)) continue;
    EXPECT_NEAR(v, Phi(p[0], p[1], p[2]), tol);
    EXPECT_NEAR(ex, -3., tol);
    EXPECT_NEAR(ey, 5., tol);
    EXPECT_NEAR(ez, -7., tol);
  }
}

}  // namespace

int main() {
  MediumMagboltz gas;
  gas.SetComposition("ar", 100.);
  LinearTetMap cmp(&gas);

  TestInterpolation(cmp);
  TestOutside(cmp);
  TestBookkeeping(cmp);
  TestComsolLinearImport(&gas);
  return TEST_SUMMARY("FieldMap.test");
}
