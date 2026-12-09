#include <cstdlib>
#include <iostream>
#include <vector>

#include "Garfield/ComponentPoissonComsol3d.hh"
#include "Garfield/MediumMagboltz.hh"

using namespace Garfield;

int main(int argc, char* argv[]) {
  ComponentPoissonComsol3d::Options options;
  options.meshFile = "mesh.mphtxt";
  options.materialFile = "dielectrics.dat";
  options.biasFieldFile = "potential.txt";
  options.unit = "mm";
  for (int i = 1; i < argc; ++i) {
    if (std::string(argv[i]) == "--cuda") {
      options.useCuda = true;
    } else {
      std::cerr << "Usage: " << argv[0] << " [--cuda]\n";
      return EXIT_FAILURE;
    }
  }

  MediumMagboltz gas("ar", 80., "co2", 20.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  if (!gas.Initialise(true)) return EXIT_FAILURE;

  ComponentPoissonComsol3d field;
  if (!field.Initialise(options, &gas)) return EXIT_FAILURE;

  // Select an interior point from the first non-conductor tetrahedron.
  bool foundPoint = false;
  double x = 0., y = 0., z = 0.;
  for (std::size_t i = 0; i < field.GetNumberOfElements(); ++i) {
    std::size_t material = 0;
    bool driftable = false;
    std::vector<std::size_t> nodes;
    if (!field.GetElementRegion(i, material, driftable) ||
        field.GetPermittivity(material) >=
            options.conductorPermittivityThreshold ||
        !field.GetElementNodes(i, nodes) || nodes.size() < 4) {
      continue;
    }
    bool valid = true;
    for (std::size_t j = 0; j < 4; ++j) {
      double xn = 0., yn = 0., zn = 0.;
      valid &= field.GetNode(nodes[j], xn, yn, zn);
      x += xn;
      y += yn;
      z += zn;
    }
    if (valid) {
      x *= 0.25;
      y *= 0.25;
      z *= 0.25;
      foundPoint = true;
      break;
    }
    x = y = z = 0.;
  }
  if (!foundPoint) {
    std::cerr << "Could not find a gas tetrahedron in the imported mesh.\n";
    return EXIT_FAILURE;
  }

  // One call replaces the full instantaneous charge distribution and solves.
  const std::vector<ComponentPoissonComsol3d::ChargeDeposit> cloud = {
      {x, y, z, 1.e5}};
  if (!field.UpdateSpaceCharge(cloud)) return EXIT_FAILURE;
  std::cout << "Solved one charge-cloud update at (" << x << ", " << y << ", "
            << z << ") cm using " << (options.useCuda ? "CUDA" : "CPU")
            << ". Deposited charge = " << field.GetTotalDepositedCharge()
            << " e.\n";
  return EXIT_SUCCESS;
}
