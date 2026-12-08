#include "Garfield/ComponentElmer2d.hh"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

namespace Garfield {

namespace {

bool ReadTimeSlice(std::ifstream& fvolt, const size_t nNodes,
                   std::vector<double>& pot, double& time,
                   const std::string& filename, int& il) {
  std::string line;
  bool foundTime = false;
  while (std::getline(fvolt, line)) {
    ++il;
    if (line.rfind("Time:", 0) != 0) continue;
    std::istringstream data(line);
    std::string keyword;
    int istep = 0, ioutput = 0;
    if (!(data >> keyword >> istep >> ioutput >> time)) {
      throw Exception("Error reading file " + filename + " (line " +
                      std::to_string(il) + ")");
    }
    time *= 1.e9;
    foundTime = true;
    break;
  }
  if (!foundTime) return false;

  bool foundPerm = false;
  while (std::getline(fvolt, line)) {
    ++il;
    if (line.rfind("Perm:", 0) == 0) {
      foundPerm = true;
      break;
    }
  }
  if (!foundPerm) {
    throw Exception("Error reading past header of potentials file " + filename);
  }

  for (size_t j = 0; j < nNodes; ++j) {
    if (!std::getline(fvolt, line)) {
      throw Exception("Error reading file " + filename + " (line " +
                      std::to_string(il) + ")");
    }
    ++il;
  }

  pot.assign(nNodes, 0.);
  for (size_t j = 0; j < nNodes; ++j) {
    if (!std::getline(fvolt, line)) {
      throw Exception("Error reading file " + filename + " (line " +
                      std::to_string(il) + ")");
    }
    ++il;
    std::istringstream data(line);
    if (!(data >> pot[j])) {
      throw Exception("Error reading file " + filename + " (line " +
                      std::to_string(il) + ")");
    }
  }

  return true;
}

}  // namespace

ComponentElmer2d::ComponentElmer2d() : ComponentFieldMap("Elmer2d") {
  m_is3d = false;
  m_elementType = ElementType::Serendipity;

  // Default bounding box
  m_minBoundingBox[2] = -50;
  m_maxBoundingBox[2] = 50;
}

ComponentElmer2d::ComponentElmer2d(const std::string& header,
                                   const std::string& elist,
                                   const std::string& nlist,
                                   const std::string& mplist,
                                   const std::string& volt,
                                   const std::string& unit)
    : ComponentElmer2d() {
  Initialise(header, elist, nlist, mplist, volt, unit);
}

bool ComponentElmer2d::Initialise(const std::string& header,
                                  const std::string& elist,
                                  const std::string& nlist,
                                  const std::string& mplist,
                                  const std::string& volt,
                                  const std::string& unit) {
  const std::string hdr = m_className + "::Initialise:";
  ComponentFieldMap::Reset();

  // Keep track of the success.
  bool ok = true;

  // Buffer for reading
  constexpr int size = 100;
  char line[size];

  // Open the header.
  std::ifstream fheader(header);
  if (!fheader)
    throw Exception("Could not open file " + header +
                    " for reading.\nThe file perhaps does not exist");

  // Read the header to get the number of nodes and elements.
  fheader.getline(line, size, '\n');
  char* token = strtok(line, " ");
  bool readerror = false;
  const int nNodes = ReadInteger(token, 0, readerror);
  token = strtok(nullptr, " ");
  const int nElements = ReadInteger(token, 0, readerror);
  std::cout << hdr << "\n    Read " << nNodes << " nodes and " << nElements
            << " elements from file " << header << ".\n";
  if (readerror) {
    fheader.close();
    throw Exception("Error reading file " + header);
  }

  // Close the header file.
  fheader.close();

  // Open the nodes list.
  std::ifstream fnodes(nlist);
  if (!fnodes)
    throw Exception("Could not open file " + nlist +
                    " for reading.\nThe file perhaps does not exist");

  // Check the value of the unit.
  double funit = ScalingFactor(unit);
  if (funit <= 0.) {
    std::cerr << hdr << " Unknown length unit " << unit << " Will use cm.\n";
    funit = 1.0;
  }
  if (m_debug) std::cout << "    Unit scaling factor = " << funit << ".\n";

  // Read the nodes from the file.
  for (int il = 0; il < nNodes; il++) {
    // Get a line from the nodes file.
    fnodes.getline(line, size, '\n');

    // Ignore the first two characters.
    token = strtok(line, " ");
    token = strtok(nullptr, " ");

    // Get the node coordinates.
    token = strtok(nullptr, " ");
    double xnode = ReadDouble(token, -1, readerror);
    token = strtok(nullptr, " ");
    double ynode = ReadDouble(token, -1, readerror);
    token = strtok(nullptr, " ");
    double znode = ReadDouble(token, -1, readerror);
    if (readerror) {
      fnodes.close();
      throw Exception("Error reading file " + nlist + " (line " +
                      std::to_string(il) + ")");
    }

    // Set up and create a new node.
    Node node;
    node.x = xnode * funit;
    node.y = ynode * funit;
    node.z = znode * funit;
    m_nodes.push_back(std::move(node));
  }

  // Close the nodes file.
  fnodes.close();

  // Read the potentials.
  if (!LoadPotentials(volt, m_pot)) return false;

  // Open the materials file.
  std::ifstream fmplist(mplist);
  if (!fmplist)
    throw Exception("Could not open file " + mplist +
                    " for reading.\nThe file perhaps does not exist");

  // Read the dielectric constants from the materials file.
  fmplist.getline(line, size, '\n');
  token = strtok(line, " ");
  if (readerror) {
    std::cerr << hdr << "\n    Error reading number of materials from "
              << mplist << ".\n";
    fmplist.close();
    return false;
  }
  const std::size_t nMaterials = ReadInteger(token, 0, readerror);
  m_materials.resize(nMaterials);
  for (auto& material : m_materials) {
    material.ohm = -1;
    material.eps = -1;
    material.medium = nullptr;
  }
  for (int il = 2; il < ((int)nMaterials + 2); il++) {
    fmplist.getline(line, size, '\n');
    token = strtok(line, " ");
    ReadInteger(token, -1, readerror);
    token = strtok(nullptr, " ");
    double dc = ReadDouble(token, -1.0, readerror);
    if (readerror) {
      fmplist.close();
      throw Exception("Error reading file " + mplist + " (line " +
                      std::to_string(il) + ")");
    }
    m_materials[il - 2].eps = dc;
    std::cout << "    Set material " << il - 2 << " of " << nMaterials
              << " to eps " << dc << ".\n";
  }

  // Close the materials file.
  fmplist.close();

  // Find lowest epsilon, check for eps = 0, set default drift medium.
  if (!SetDefaultDriftMedium()) return false;

  // Open the elements file.
  std::ifstream felems(elist);
  if (!felems)
    throw Exception("Could not open file " + elist +
                    " for reading.\nThe file perhaps does not exist");

  // Read the elements and their material indices.
  for (int il = 0; il < nElements; il++) {
    // Get a line
    felems.getline(line, size, '\n');

    // Split into tokens.
    token = strtok(line, " ");
    // Read the 2nd-order element.
    token = strtok(nullptr, " ");
    int imat = ReadInteger(token, -1, readerror) - 1;
    token = strtok(nullptr, " ");
    std::vector<int> inode;
    for (size_t k = 0; k < 8; ++k) {
      token = strtok(nullptr, " ");
      const int in = ReadInteger(token, -1, readerror);
      if (!readerror) inode.push_back(in);
    }
    token = strtok(nullptr, " ");
    if (inode.size() != 8) {
      felems.close();
      throw Exception("Error reading file " + elist + " (line " +
                      std::to_string(il) + ").\nRead " +
                      std::to_string(inode.size()) +
                      " node indices for element (expected 8)");
    }

    if (m_debug && il < 10) {
      std::cout << "    Read nodes ";
      for (size_t k = 0; k < 8; ++k) {
        std::cout << inode[k];
        if (k < 7) std::cout << ", ";
      }
      std::cout << "\n    from element " << il + 1 << " of " << nElements
                << " with material " << imat << ".\n";
    }

    // Check the material number and ensure that epsilon is non-negative.
    if (imat < 0 || imat > (int)nMaterials) {
      std::cerr << hdr << "\n    Out-of-range material number on file " << elist
                << " (line " << il << ").\n";
      std::cerr << "    Element: " << il << ", material: " << imat << "\n";
      ok = false;
      break;
    }
    if (m_materials[imat].eps < 0) {
      std::cerr << hdr << "\n    Element " << il << " in " << elist << "\n"
                << "    uses material " << imat << " which does not have\n"
                << "    a positive permittivity in " << mplist << ".\n";
      ok = false;
      break;
    }

    // Check the node numbers.
    bool degenerate = false;
    for (size_t k = 0; k < 8; ++k) {
      if (inode[k] < 1) {
        std::cerr << hdr << "\n    Found a node number < 1 on file " << elist
                  << " (line " << il << ").\n    Element: " << il
                  << ", material: " << imat << ".\n";
        ok = false;
      }
      // These elements must not be degenerate.
      for (size_t kk = k + 1; kk < 8; ++kk) {
        if (inode[k] == inode[kk]) degenerate = true;
      }
    }
    if (degenerate) {
      std::cerr << hdr << "\n    Element " << il << " of file " << elist
                << " is degenerate,\n"
                << "    no such elements are allowed in this type of map.\n";
      ok = false;
    }
    if (!ok) break;
    Element element;
    // Store the material reference.
    element.matmap = imat;
    // Store the node references.
    //               3 -- 6 -- 2
    //               |         |
    //               7         5
    //               |         |
    //               0 -- 4 -- 1
    // Note: Ordering of Elmer elements is described in the
    // ElmerSolver manual (appendix D. at the time of this comment).
    // In order to work properly with Coordinates4 and Coordinates5, the
    // Elmer ordering 0,1,2,3,4,5,6,7 (counter-clockwise about the element)
    // will need to be changed to 3,2,1,0,6,5,4,7 (clockwise about the element)
    // if the normal of the defined element points in the -Z direction.

    // Check the direction of the element normal, +Z or -Z.
    double x01 = m_nodes[inode[1] - 1].x - m_nodes[inode[0] - 1].x;
    double y01 = m_nodes[inode[1] - 1].y - m_nodes[inode[0] - 1].y;
    double x12 = m_nodes[inode[2] - 1].x - m_nodes[inode[1] - 1].x;
    double y12 = m_nodes[inode[2] - 1].y - m_nodes[inode[1] - 1].y;
    const double crossprod = x01 * y12 - y01 * x12;
    if (crossprod < 0) {
      element.emap[3] = inode[0] - 1;
      element.emap[2] = inode[1] - 1;
      element.emap[1] = inode[2] - 1;
      element.emap[0] = inode[3] - 1;
      element.emap[6] = inode[4] - 1;
      element.emap[5] = inode[5] - 1;
      element.emap[4] = inode[6] - 1;
      element.emap[7] = inode[7] - 1;
    } else {
      element.emap[0] = inode[0] - 1;
      element.emap[1] = inode[1] - 1;
      element.emap[2] = inode[2] - 1;
      element.emap[3] = inode[3] - 1;
      element.emap[4] = inode[4] - 1;
      element.emap[5] = inode[5] - 1;
      element.emap[6] = inode[6] - 1;
      element.emap[7] = inode[7] - 1;
    }
    m_elements.push_back(std::move(element));
  }

  // Close the elements file.
  felems.close();
  if (!ok) return false;

  m_degenerate.assign(m_elements.size(), false);
  // Set the ready flag.
  m_ready = true;
  std::cout << "    Finished.\n";

  Prepare();
  return true;
}

bool ComponentElmer2d::SetWeightingField(const std::string& wvolt,
                                         const std::string& label) {
  const std::string hdr = m_className + "::SetWeightingField:";
  if (!m_ready)
    throw Exception("Map not available.\nWeighting field cannot be added");

  std::cout << m_className << "::SetWeightingField:\n"
            << "    Loading field map for electrode " << label << ".\n";
  // Check if a weighting field with the same label already exists.
  if (m_wpot.count(label) > 0) {
    std::cout << "    Replacing existing weighting field.\n";
    m_wpot[label].clear();
  }
  std::vector<double> pot(m_nodes.size(), 0.);
  if (!LoadPotentials(wvolt, pot)) return false;
  m_wpot[label] = std::move(pot);
  return true;
}

bool ComponentElmer2d::SetDynamicWeightingPotential(const std::string& wvolt,
                                                    const std::string& label) {
  const std::string hdr = m_className + "::SetDynamicWeightingPotential:";
  if (!m_ready) {
    throw Exception("Map not available.\nWeighting field cannot be added");
  }

  std::cout << hdr << "\n"
            << "    Loading transient field map for electrode " << label
            << ".\n";

  std::ifstream fvolt(wvolt);
  if (!fvolt) {
    throw Exception("Could not open file " + wvolt +
                    " for reading.\nThe file perhaps does not exist");
  }

  if (m_dwpot.count(label) > 0) {
    std::cout << "    Replacing existing transient weighting field.\n";
    m_dwpot[label].clear();
  }

  std::vector<double> reference;
  const auto it = m_wpot.find(label);
  const bool hasPrompt = (it != m_wpot.end() && !it->second.empty());
  if (hasPrompt) reference = it->second;

  std::vector<std::vector<double> > dpot(m_nodes.size());
  std::vector<double> pot;
  std::vector<double> times;
  double time = 0.;
  int il = 0;
  size_t nSlices = 0;
  while (ReadTimeSlice(fvolt, m_nodes.size(), pot, time, wvolt, il)) {
    if (reference.empty()) {
      reference = pot;
      m_wpot[label] = reference;
    } else if (reference.size() != pot.size()) {
      throw Exception("Unexpected mismatch in weighting potential size.");
    }
    if (!times.empty() && time < times.back()) {
      throw Exception("Time slices in " + wvolt +
                      " are not stored in ascending order.");
    }
    times.push_back(time);
    for (size_t i = 0; i < pot.size(); ++i) {
      dpot[i].push_back(pot[i] - reference[i]);
    }
    ++nSlices;
  }
  fvolt.close();

  if (times.empty()) {
    std::cerr << hdr << "\n"
              << "    No time slices were found in " << wvolt << ".\n";
    return false;
  }

  if (!m_wdtimes.empty() &&
      (m_wdtimes.size() != times.size() ||
       m_wdtimes.front() != times.front() ||
       m_wdtimes.back() != times.back())) {
    std::cout << hdr << "\n"
              << "    Replacing the existing delayed-signal time grid.\n";
  }
  m_wdtimes = std::move(times);
  m_dwpot[label] = std::move(dpot);

  std::cout << "    Read " << nSlices << " time slices from file " << wvolt
            << ".\n";
  if (hasPrompt) {
    std::cout << "    Stored the transient correction relative to the prompt "
                 "weighting potential.\n";
  } else {
    std::cout << "    Using the first time slice as the prompt reference.\n";
  }
  return true;
}

bool ComponentElmer2d::LoadPotentials(const std::string& volt,
                                      std::vector<double>& pot) {
  // Open the voltage list.
  std::ifstream fvolt(volt);
  if (!fvolt)
    throw Exception("Could not open file " + volt +
                    " for reading.\nThe file perhaps does not exist");

  int il = 0;
  double time = 0.;
  if (!ReadTimeSlice(fvolt, m_nodes.size(), pot, time, volt, il)) {
    std::cerr << m_className << "::LoadPotentials:\n"
              << "    No time slice found in " << volt << ".\n";
    fvolt.close();
    return false;
  }
  fvolt.close();
  std::cout << "    Read potentials from file " << volt << ".\n";
  return true;
}

void ComponentElmer2d::SetRangeZ(const double zmin, const double zmax) {
  if (fabs(zmax - zmin) <= 0.) throw Exception("Zero range is not permitted");
  m_minBoundingBox[2] = m_mapmin[2] = std::min(zmin, zmax);
  m_maxBoundingBox[2] = m_mapmax[2] = std::max(zmin, zmax);
}

}  // namespace Garfield
