#include <cmath>
#include <iostream>
#include <string>

#include "Garfield/MediumMagboltz.hh"
#include "Garfield/SharedCellDrift.hh"
using namespace Garfield;

int main(int argc, char** argv) {
  MirrorMesh m;
  m.geometry = {2, 1, 1., 2., 0., 1.};
  m.nodes = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j)
      m.nodes.push_back((m.nodes[i] + m.nodes[j]) * .5);
  m.tree.push_back({{0, 0, 0}, {1, 1, 1}, 0, 1});
  m.tet.push_back({{0, 1, 2, 3, 4, 5, 6, 7, 8, 9}, {-1, -1, -1, -1}});
  std::vector<double> bias, delta;
  for (auto p : m.nodes) {
    bias.push_back(p.x + 2 * p.y + 3 * p.z);
    delta.push_back(p.z);
  }
  for (int i = 0; i < 20; ++i) m.map.push_back(i % 10);
  MediumMagboltz gas("ar", 90., "ch4", 10.);
  SharedCellDrift drift(gas, std::move(m));
  drift.UpdateField(bias, delta);
  if (argc == 2 && std::string(argv[1]) == "--cuda") drift.SetUseCuda();
  for (double dz : {1., 0.}) {
    std::vector<MicroscopicBatch::Vec> p{{.1, .2, .3}, {1.9, -.2, .3}};
    drift.ElectricFields(p);
    if (!(std::abs(p[0].x + 1) + std::abs(p[1].x - 1) + std::abs(p[0].y + 2) +
              std::abs(p[1].y - 2) + std::abs(p[0].z + 3 + dz) +
              std::abs(p[1].z + 3 + dz) <
          1.e-10))
      return 1;
    drift.UpdateField(bias, std::vector<double>(10));
  }
  std::cout << "Shared drift field passed\n";
}
