#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <limits>
#include <array>
#include <string>
#include <vector>

#include "Garfield/ComponentPoissonComsol3d.hh"
#include "Garfield/MediumMagboltz.hh"

using namespace Garfield;

int main(int argc, char* argv[]) {
  ComponentPoissonComsol3d::Options options;
  bool testBiasScale = false;
  bool testElectrodeSuperposition = false;
  bool hasProbe = false;
  std::array<double, 3> requestedProbe{{0., 0., 0.}};
  options.meshFile = "mesh.mphtxt";
  options.materialFile = "dielectrics.dat";
  options.biasFieldFile = "potential.txt";
  options.unit = "mm";
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--cuda") {
      options.useCuda = true;
    } else if (arg == "--mesh" && i + 1 < argc) {
      options.meshFile = argv[++i];
    } else if (arg == "--materials" && i + 1 < argc) {
      options.materialFile = argv[++i];
    } else if (arg == "--bias-field" && i + 1 < argc) {
      options.biasFieldFile = argv[++i];
    } else if (arg == "--probe" && i + 3 < argc) {
      hasProbe = true;
      for (size_t axis = 0; axis < 3; ++axis) {
        requestedProbe[axis] = std::stod(argv[++i]);
      }
    } else if (arg == "--periodic-x") {
      options.periodicX = true;
    } else if (arg == "--periodic-y") {
      options.periodicY = true;
    } else if (arg == "--periodic-z") {
      options.periodicZ = true;
    } else if (arg == "--mirror-x") {
      options.mirrorPeriodicX = true;
    } else if (arg == "--mirror-y") {
      options.mirrorPeriodicY = true;
    } else if (arg == "--mirror-z") {
      options.mirrorPeriodicZ = true;
    } else if (arg == "--bias-scale" && i + 1 < argc) {
      options.biasScale = std::stod(argv[++i]);
    } else if (arg == "--test-bias-scale") {
      testBiasScale = true;
    } else if (arg == "--test-electrode-superposition") {
      testElectrodeSuperposition = true;
    } else if ((arg == "--anode-weighting" || arg == "--cathode-weighting") &&
               i + 3 < argc) {
      ComponentPoissonComsol3d::Options::BiasElectrode electrode;
      const bool anode = arg == "--anode-weighting";
      electrode.label = anode ? "Anode1" : "NHV";
      electrode.weightingPotentialFile = argv[++i];
      electrode.referenceVoltage = std::stod(argv[++i]);
      electrode.voltage = std::stod(argv[++i]);
      options.biasElectrodes.push_back(std::move(electrode));
    } else {
      std::cerr << "Usage: " << argv[0]
                << " [--mesh file] [--materials file] [--bias-field file]"
                   " [--probe x-cm y-cm z-cm]"
                   " [--cuda] [--bias-scale factor] [--periodic-x|y|z]"
                   " [--mirror-x|y|z]"
                   " [--test-bias-scale] [--test-electrode-superposition]"
                   " [--anode-weighting file reference-V target-V]"
                   " [--cathode-weighting file reference-V target-V]\n";
      return EXIT_FAILURE;
    }
  }

  MediumMagboltz gas("ar", 80., "co2", 20.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  if (!gas.Initialise(true)) return EXIT_FAILURE;

  ComponentPoissonComsol3d field;
  if (!field.Initialise(options, &gas)) return EXIT_FAILURE;

  // Select the gas tetrahedron closest to the requested point (or mesh center).
  bool foundPoint = false;
  double x = 0., y = 0., z = 0.;
  std::array<double, 3> meshMin{{std::numeric_limits<double>::max(),
                                  std::numeric_limits<double>::max(),
                                  std::numeric_limits<double>::max()}};
  std::array<double, 3> meshMax{{std::numeric_limits<double>::lowest(),
                                  std::numeric_limits<double>::lowest(),
                                  std::numeric_limits<double>::lowest()}};
  for (size_t i = 0; i < field.GetNumberOfNodes(); ++i) {
    double xn = 0., yn = 0., zn = 0.;
    if (!field.GetNode(i, xn, yn, zn)) return EXIT_FAILURE;
    const std::array<double, 3> p{{xn, yn, zn}};
    for (size_t axis = 0; axis < 3; ++axis) {
      meshMin[axis] = std::min(meshMin[axis], p[axis]);
      meshMax[axis] = std::max(meshMax[axis], p[axis]);
    }
  }
  std::array<double, 3> target = requestedProbe;
  if (!hasProbe) {
    for (size_t axis = 0; axis < 3; ++axis) {
      target[axis] = 0.5 * (meshMin[axis] + meshMax[axis]);
    }
  }
  double bestDistance = std::numeric_limits<double>::max();
  for (std::size_t i = 0; i < field.GetNumberOfElements(); ++i) {
    std::size_t material = 0;
    bool driftable = false;
    std::vector<std::size_t> nodes;
    if (!field.GetElementRegion(i, material, driftable) || !driftable ||
        field.GetPermittivity(material) >=
            options.conductorPermittivityThreshold ||
        !field.GetElementNodes(i, nodes) || nodes.size() < 4) {
      continue;
    }
    bool valid = true;
    double sx = 0., sy = 0., sz = 0.;
    for (std::size_t j = 0; j < 4; ++j) {
      double xn = 0., yn = 0., zn = 0.;
      valid &= field.GetNode(nodes[j], xn, yn, zn);
      sx += xn;
      sy += yn;
      sz += zn;
    }
    if (valid) {
      const double xc = 0.25 * sx, yc = 0.25 * sy, zc = 0.25 * sz;
      const double dx = xc - target[0], dy = yc - target[1], dz = zc - target[2];
      const double distance = dx * dx + dy * dy + dz * dz;
      if (distance < bestDistance) {
        bestDistance = distance;
        x = xc;
        y = yc;
        z = zc;
        foundPoint = true;
      }
    }
  }
  if (!foundPoint) {
    std::cerr << "Could not find a gas tetrahedron in the imported mesh.\n";
    return EXIT_FAILURE;
  }

  std::array<double, 3> biasField{{0., 0., 0.}};
  double biasPotential = 0.;
  Medium* biasMedium = nullptr;
  int biasStatus = -1;
  field.ElectricField(x, y, z, biasField[0], biasField[1], biasField[2],
                      biasPotential, biasMedium, biasStatus);
  if (biasStatus != 0) return EXIT_FAILURE;

  if (testBiasScale) {
    double ex0 = 0., ey0 = 0., ez0 = 0., v0 = 0.;
    double ex1 = 0., ey1 = 0., ez1 = 0., v1 = 0.;
    Medium* medium = nullptr;
    int status = -1;
    field.ElectricField(x, y, z, ex0, ey0, ez0, v0, medium, status);
    if (status != 0 || !field.SetBiasScale(2. * options.biasScale)) {
      return EXIT_FAILURE;
    }
    field.ElectricField(x, y, z, ex1, ey1, ez1, v1, medium, status);
    const double error = std::max({std::abs(ex1 - 2. * ex0),
                                   std::abs(ey1 - 2. * ey0),
                                   std::abs(ez1 - 2. * ez0),
                                   std::abs(v1 - 2. * v0)});
    if (status != 0 || error > 1.e-6 ||
        !field.SetBiasScale(options.biasScale)) {
      std::cerr << "Bias-scale superposition check failed; max error="
                << error << ".\n";
      return EXIT_FAILURE;
    }
    std::cout << "Bias-scale superposition check passed; max error=" << error
              << ".\n";
  }
  if (testElectrodeSuperposition) {
    if (options.biasElectrodes.empty()) {
      std::cerr << "Provide weighting maps to test electrode superposition.\n";
      return EXIT_FAILURE;
    }
    double ex0 = 0., ey0 = 0., ez0 = 0., v0 = 0.;
    double ex1 = 0., ey1 = 0., ez1 = 0., v1 = 0.;
    Medium* medium = nullptr;
    int status = -1;
    field.ElectricField(x, y, z, ex0, ey0, ez0, v0, medium, status);
    for (const auto& electrode : options.biasElectrodes) {
      if (!field.SetBiasVoltage(electrode.label, 2. * electrode.voltage)) {
        return EXIT_FAILURE;
      }
    }
    field.ElectricField(x, y, z, ex1, ey1, ez1, v1, medium, status);
    const double error = std::max({std::abs(ex1 - 2. * ex0),
                                   std::abs(ey1 - 2. * ey0),
                                   std::abs(ez1 - 2. * ez0),
                                   std::abs(v1 - 2. * v0)});
    for (const auto& electrode : options.biasElectrodes) {
      field.SetBiasVoltage(electrode.label, electrode.voltage);
    }
    // The weighting-potential maps are rounded COMSOL exports and their
    // superposition can differ slightly from the exported bias solution.
    if (status != 0 || error > 1.e-3) {
      std::cerr << "Electrode-bias superposition check failed; max error="
                << error << ".\n";
      return EXIT_FAILURE;
    }
    std::cout << "Electrode-bias superposition check passed; max error="
              << error << ".\n";
  }

  // One call replaces the full instantaneous charge distribution and solves.
  const std::vector<ComponentPoissonComsol3d::ChargeDeposit> cloud = {
      {x, y, z, 1.e5}};
  if (!field.UpdateSpaceCharge(cloud)) return EXIT_FAILURE;
  double ex = 0., ey = 0., ez = 0., potential = 0.;
  Medium* medium = nullptr;
  int status = -1;
  field.ElectricField(x, y, z, ex, ey, ez, potential, medium, status);
  if (status != 0 || !std::isfinite(ex + ey + ez + potential)) {
    std::cerr << "Field query failed after space-charge update.\n";
    return EXIT_FAILURE;
  }
  if (testBiasScale) {
    if (!field.SetBiasScale(2. * options.biasScale)) return EXIT_FAILURE;
    double ex2 = 0., ey2 = 0., ez2 = 0., v2 = 0.;
    field.ElectricField(x, y, z, ex2, ey2, ez2, v2, medium, status);
    const double error = std::max({std::abs(ex2 - ex - biasField[0]),
                                   std::abs(ey2 - ey - biasField[1]),
                                   std::abs(ez2 - ez - biasField[2]),
                                   std::abs(v2 - potential - biasPotential)});
    if (status != 0 || error > 1.e-6 ||
        !field.SetBiasScale(options.biasScale)) {
      std::cerr << "Bias change must preserve the charge-induced field; "
                << "max superposition error=" << error << ".\n";
      return EXIT_FAILURE;
    }
    std::cout << "Bias change preserved the space-charge correction; max "
              << "superposition error=" << error << ".\n";
  }
  std::cout << std::setprecision(12);
  std::cout << "Solved one charge-cloud update at (" << x << ", " << y << ", "
            << z << ") cm using " << (options.useCuda ? "CUDA" : "CPU")
            << ". Deposited charge = " << field.GetTotalDepositedCharge()
            << " e; E=(" << ex << ", " << ey << ", " << ez << ") V/cm, V="
            << potential << " V.\n";
  return EXIT_SUCCESS;
}
