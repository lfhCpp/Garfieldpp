#ifndef G_TEST_MAGBOLTZ_GAS_H
#define G_TEST_MAGBOLTZ_GAS_H

/// Helpers for tests that compare a microscopic simulation with the swarm
/// parameters tabulated in a gas file.
///
/// Garfield uses the Magboltz cross-sections in two ways: it integrates them
/// over the collisions of a single electron (AvalancheMicroscopic), and it
/// takes the swarm parameters that the Magboltz solver derives from the same
/// cross-sections (the tables in a gas file). The two have to agree, which
/// is what the tests using these helpers check. The gas files live in the
/// Examples directory; CMake points GARFIELD_GASFILE_DIR at them.

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "Garfield/MediumMagboltz.hh"

namespace Testing {

/// Load a gas file (by name) from the directory GARFIELD_GASFILE_DIR.
inline bool LoadGasTable(Garfield::MediumMagboltz& table,
                         const std::string& filename) {
  const char* dir = std::getenv("GARFIELD_GASFILE_DIR");
  if (!dir) {
    std::cerr << "GARFIELD_GASFILE_DIR is not set; cannot locate "
              << filename << ".\n";
    return false;
  }
  return table.LoadGasFile(std::string(dir) + "/" + filename);
}

/// Set up a medium with the composition, temperature and pressure of a gas
/// table, and load the cross-sections for microscopic tracking.
inline bool SameGas(Garfield::MediumMagboltz& table,
                    Garfield::MediumMagboltz& gas) {
  std::vector<std::string> names;
  std::vector<double> fractions;
  for (unsigned int i = 0; i < table.GetNumberOfComponents(); ++i) {
    std::string name;
    double f = 0.;
    table.GetComponent(i, name, f);
    names.push_back(name);
    fractions.push_back(100. * f);
  }
  bool ok = false;
  if (names.size() == 1) {
    ok = gas.SetComposition(names[0], fractions[0]);
  } else if (names.size() == 2) {
    ok = gas.SetComposition(names[0], fractions[0], names[1], fractions[1]);
  } else if (names.size() == 3) {
    ok = gas.SetComposition(names[0], fractions[0], names[1], fractions[1],
                            names[2], fractions[2]);
  }
  if (!ok) return false;
  gas.SetTemperature(table.GetTemperature());
  gas.SetPressure(table.GetPressure());
  return gas.Initialise(true);
}

/// The grid point of a gas table closest to a given field.
inline double NearestField(Garfield::MediumMagboltz& table,
                           const double target) {
  std::vector<double> efields, bfields, angles;
  table.GetFieldGrid(efields, bfields, angles);
  double best = target;
  double dmin = -1.;
  for (const double e : efields) {
    const double d = std::abs(e - target);
    if (dmin < 0. || d < dmin) {
      dmin = d;
      best = e;
    }
  }
  return best;
}

}  // namespace Testing

#endif
