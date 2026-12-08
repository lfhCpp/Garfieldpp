#include "Garfield/AvalancheGrid.hh"

#include <array>
#include <cmath>
#include <iostream>
#include <limits>

#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentParallelPlate.hh"
#include "Garfield/Exceptions.hh"
#include "Garfield/Medium.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"

namespace {

int AvalancheSize(const double dx, const int ni, const double alpha,
                  const double eta) {
  // Size of an avalanche of ni electrons after it has propagated over a
  // distance dx, following Legler's model.
  constexpr double eps = 1.e-8;
  if (ni <= 0) return 0;
  if (alpha < eps && eta < eps) {
    // Neither multiplication nor attachment.
    return ni;
  }

  if (ni < 1000) {
    // Sample the size of the avalanche started by each of the electrons.
    long nf = 0;
    for (int i = 0; i < ni; i++) {
      nf += Garfield::RndmLegler(dx, alpha, eta);
    }
    return nf;
  }

  // Above 1000 electrons, use the central limit theorem.
  double mu = 0.;
  double sigma = 0.;
  if (alpha < eps) {
    // Attachment only; the number of survivors is binomially distributed.
    const double p = exp(-eta * dx);
    mu = ni * p;
    sigma = sqrt(mu * (1. - p));
  } else if (std::abs(alpha - eta) < eps) {
    // Critical field; the mean size does not change.
    mu = ni;
    sigma = sqrt(2. * alpha * dx * ni);
  } else {
    const double k = eta / alpha;
    const double m = exp((alpha - eta) * dx);
    mu = ni * m;
    sigma = sqrt(mu * (1. + k) * (m - 1.) / (1. - k));
  }
  const double nf = Garfield::RndmGaussian(mu, sigma);
  // Negative sizes are unphysical; sizes beyond the range of the return
  // type cannot be converted to it.
  if (!(nf > 0.)) return 0;
  constexpr int nMax = std::numeric_limits<int>::max();
  return nf < nMax ? (int)nf : nMax;
}

// Set up the grid points along one axis.
void MakeGrid(const double xmin, const double xmax, const int nsteps,
              std::vector<double> &grid, double &step) {
  step = (xmax - xmin) / nsteps;
  // A range of zero length corresponds to a single grid point. Make sure
  // the step size is not zero, as it is used as a divisor.
  if (step == 0.) step = 1.;
  grid.clear();
  for (int i = 0; i < nsteps; i++) grid.push_back(xmin + i * step);
}

// Determine the direction of the drift velocity, which has to be along one
// of the coordinate axes. Returns false if it is not.
bool AxisAlignedDirection(const double vx, const double vy, const double vz,
                          std::array<int, 3> &n) {
  const int nx = vx > 0. ? 1 : (vx < 0. ? -1 : 0);
  const int ny = vy > 0. ? 1 : (vy < 0. ? -1 : 0);
  const int nz = vz > 0. ? 1 : (vz < 0. ? -1 : 0);
  if (std::abs(nx) + std::abs(ny) + std::abs(nz) != 1) return false;
  n = {nx, ny, nz};
  return true;
}

}  // namespace

namespace Garfield {

AvalancheGrid::AvalancheGrid(Sensor *sensor) { SetSensor(sensor); }

void AvalancheGrid::Print() const {
  std::cout << m_className << "::Print:\n";
  if (!m_sensor) {
    std::cout << "    Sensor:          not set.\n";
  } else {
    std::cout << "    Sensor:          " << m_sensor->GetNumberOfComponents()
              << " component(s), " << m_sensor->GetNumberOfElectrodes()
              << " electrode(s)\n";
  }
  std::cout << "    Grid:            ";
  if (!m_gridset) {
    std::cout << "not set (SetGrid, or taken from the imported electrons)\n";
  } else {
    auto axis = [](const char* name, const std::vector<double>& grid,
                   const double step) {
      std::cout << "      " << name << ": ";
      if (grid.empty()) {
        std::cout << "not set\n";
      } else {
        std::cout << grid.size() << " points from " << grid.front()
                  << " to " << grid.back() << " cm, step " << step << " cm\n";
      }
    };
    std::cout << "\n";
    axis("x", m_xgrid, m_xStepSize);
    axis("y", m_ygrid, m_yStepSize);
    axis("z", m_zgrid, m_zStepSize);
  }
  // The transport parameters are taken from the sensor unless the user has
  // set them by hand, which is what these three are for.
  std::cout << "    Townsend coeff.: ";
  if (m_Townsend < 0.) {
    std::cout << "from the sensor\n";
  } else {
    std::cout << m_Townsend << " 1/cm (user-defined)\n";
  }
  std::cout << "    Attachment:      ";
  if (m_Attachment < 0.) {
    std::cout << "from the sensor\n";
  } else {
    std::cout << m_Attachment << " 1/cm (user-defined)\n";
  }
  std::cout << "    Drift velocity:  ";
  if (m_Velocity >= 0.) {
    std::cout << "from the sensor\n";
  } else {
    // Stored negated (see SetElectronVelocity); print the speed.
    std::cout << -m_Velocity << " cm/ns along (" << m_velNormal[0]
              << ", " << m_velNormal[1] << ", " << m_velNormal[2]
              << ") (user-defined)\n";
  }
  std::cout << "    Saturation:      " << m_MaxSize << " electrons";
  if (m_Saturated) {
    std::cout << " (reached at " << m_SaturationTime << " ns)";
  }
  std::cout << "\n";
}

void AvalancheGrid::SetSensor(Sensor *sensor) {
  if (!sensor) throw Exception("sensor can't be nullptr");
  m_sensor = sensor;
}

void AvalancheGrid::SetElectronVelocity(const double vx, const double vy,
                                        const double vz) {
  if (!AxisAlignedDirection(vx, vy, vz, m_velNormal)) {
    std::cerr << m_className << "::SetElectronVelocity:\n"
              << "    The drift velocity must be along one of the coordinate "
                 "axes.\n";
    return;
  }
  // The speed is stored as a negative number, see GetParameters.
  m_Velocity = -std::sqrt(vx * vx + vy * vy + vz * vz);
}

void AvalancheGrid::SetGrid(const double xmin, const double xmax,
                            const int xsteps, const double ymin,
                            const double ymax, const int ysteps,
                            const double zmin, const double zmax,
                            const int zsteps) {
  // A range of zero length is allowed; it corresponds to a single grid
  // point, as needed for a geometry which is uniform along that axis.
  if (xmin > xmax || ymin > ymax || zmin > zmax) {
    throw Exception("Grid is not properly defined (lower bound above upper)");
  }
  if (xsteps <= 0 || ysteps <= 0 || zsteps <= 0) {
    throw Exception("Number of grid points must be positive");
  }

  MakeGrid(xmin, xmax, xsteps, m_xgrid, m_xStepSize);
  MakeGrid(ymin, ymax, ysteps, m_ygrid, m_yStepSize);
  MakeGrid(zmin, zmax, zsteps, m_zgrid, m_zStepSize);
  m_gridset = true;

  if (m_debug) {
    std::cout << m_className << "::SetGrid: Grid created:\n"
              << "       x range = (" << xmin << "," << xmax << ").\n"
              << "       y range = (" << ymin << "," << ymax << ").\n"
              << "       z range = (" << zmin << "," << zmax << ").\n";
  }
}

bool AvalancheGrid::SnapToGrid(const double x, const double y, const double z,
                               const double /*v*/, const int n) {
  // Snap electron from AvalancheMicroscopic to the predefined grid.
  if (!m_gridset) throw Exception("Grid is not defined");
  // Finding the position on the grid. An axis with a single grid point
  // means that the geometry is uniform along that axis, so any coordinate
  // is mapped to that point.
  // TODO: The choice of grid point should be dependent on the direction of
  // drift (note that y is rounded down while x and z are rounded to the
  // nearest grid point).
  const int iX = m_xgrid.size() == 1
                     ? 0
                     : (int)round((x - m_xgrid.front()) / m_xStepSize);
  const int iY = m_ygrid.size() == 1
                     ? 0
                     : (int)floor((y - m_ygrid.front()) / m_yStepSize);
  const int iZ = m_zgrid.size() == 1
                     ? 0
                     : (int)round((z - m_zgrid.front()) / m_zStepSize);

  if (m_debug) {
    std::cout << m_className << "::SnapToGrid: ix = " << iX << ", iy = " << iY
              << ", iz = " << iZ << ".\n\n";
  }
  if (iX < 0 || (unsigned)iX >= m_xgrid.size() || iY < 0 ||
      (unsigned)iY >= m_ygrid.size() || iZ < 0 ||
      (unsigned)iZ >= m_zgrid.size()) {
    if (m_debug)
      std::cerr << m_className << "::SnapToGrid: Point is outside the grid.\n";
    return false;
  }

  AvalancheNode newNode;
  newNode.ix = iX;
  newNode.iy = iY;
  newNode.iz = iZ;
  if (!GetParameters(newNode)) {
    if (m_debug)
      std::cerr << m_className
                << "::SnapToGrid: Could not retrieve parameters from sensor.\n";
    return false;
  }

  // Distance between the electron and the grid point it is assigned to,
  // measured along the drift direction (only one component of velNormal is
  // non-zero). If the grid point is ahead of the electron, the electron is
  // placed further along its path than it actually is; the multiplication
  // over this distance is applied here. If the grid point is behind the
  // electron, no correction is made and the electron will travel slightly
  // further than it should.
  const double step = (m_xgrid[iX] - x) * newNode.velNormal[0] +
                      (m_ygrid[iY] - y) * newNode.velNormal[1] +
                      (m_zgrid[iZ] - z) * newNode.velNormal[2];

  const int nn =
      step > 0. ? AvalancheSize(step, n, newNode.townsend, newNode.attachment)
                : n;
  if (nn == 0) {
    if (m_debug)
      std::cerr << m_className << "::SnapToGrid: n from 1 to 0 -> cancel.\n";
    return false;
  }

  newNode.n = nn < m_MaxSize ? nn : m_MaxSize;
  m_nTotal += newNode.n;

  bool alreadyExists = false;

  for (AvalancheNode &existingNode : m_activeNodes) {
    if (existingNode.ix == newNode.ix && existingNode.iy == newNode.iy &&
        existingNode.iz == newNode.iz) {
      alreadyExists = true;
      existingNode.n += newNode.n;
    }
  }

  // TODO: What if time changes as you are importing avalanches?
  newNode.time = m_time;
  if (!alreadyExists) m_activeNodes.push_back(std::move(newNode));

  if (m_debug) {
    std::cout << m_className << "::SnapToGrid: n from 1 to " << nn << ".\n"
              << "    Snapped to (x,y,z) = (" << x << " -> " << m_xgrid[iX]
              << ", " << y << " -> " << m_ygrid[iY] << ", " << z << " -> "
              << m_zgrid[iZ] << ").\n";
  }
  return true;
}

void AvalancheGrid::NextAvalancheGridPoint() {
  // This main function propagates the electrons and applies the avalanche
  // statistics.
  m_run = false;
  if (m_debug) std::cout << m_className << "::NextAvalancheGridPoint:\n";
  for (AvalancheNode &node : m_activeNodes) {  // For every avalanche node
    if (!node.active) continue;
    m_run = true;

    if (m_debug) {
      std::cout << "  Node (" << node.ix << "," << node.iy << "," << node.iz
                << ").\n";
    }
    // Index of the next grid point along the drift direction. Nodes which
    // have reached the edge of the grid are deactivated at the end of the
    // propagation, but a node can also have been placed there to begin with.
    const int ixNext = node.ix + node.velNormal[0];
    const int iyNext = node.iy + node.velNormal[1];
    const int izNext = node.iz + node.velNormal[2];
    if (ixNext < 0 || ixNext >= (int)m_xgrid.size() || iyNext < 0 ||
        iyNext >= (int)m_ygrid.size() || izNext < 0 ||
        izNext >= (int)m_zgrid.size()) {
      if (m_debug) {
        std::cout << m_className << "::NextAvalancheGridPoint:\n"
                  << "    Node is at the edge of the grid.\n";
      }
      DeactivateNode(node);
      continue;
    }
    // Get the initial avalanche size.
    const int ni = node.n;
    if (node.path.xs.empty()) {
      // Starting point of the path: the number of electrons at that point,
      // at the time the node is there. Sensor::AddSignalWeightingPotential
      // averages the entries of consecutive points, so the entries are the
      // sizes themselves, not averages over a step.
      node.path.xs.push_back(
          {m_xgrid[node.ix], m_ygrid[node.iy], m_zgrid[node.iz]});
      node.path.ts.push_back(node.time);
      node.path.qs.push_back(ni);
    }
    // If empty go to next point.
    if (ni == 0) continue;
    // If the total avalanche size is smaller than the set saturation
    // limit the AvalancheSize function is utilized to obtain the size
    // after its propagation to the next z-coordinate grid point. Else,
    // the size will be kept constant under the propagation.
    const int nTot = m_nLayer.empty() ? m_nTotal : m_nLayer[node.layer - 1];
    if (nTot < m_MaxSize) {
      int nf = AvalancheSize(node.stepSize, ni, node.townsend, node.attachment);
      if (m_MaxSize - nTot < nf - ni) nf = m_MaxSize - nTot + ni;
      node.n = nf;
    } else {
      m_Saturated = true;
      if (m_SaturationTime == -1) m_SaturationTime = node.time + node.dt;
    }
    // Produce induced signal on readout electrodes.
    node.path.xs.push_back(
        {m_xgrid[ixNext], m_ygrid[iyNext], m_zgrid[izNext]});
    node.path.ts.push_back(node.time + node.dt);
    node.path.qs.push_back(node.n);

    // Update total number of electrons.
    if (!m_nLayer.empty()) m_nLayer[node.layer - 1] += node.n - ni;
    m_nTotal += node.n - ni;

    if (m_debug) std::cerr << "n = " << ni << " -> " << node.n << ".\n";

    // Update position index.
    node.ix += node.velNormal[0];
    node.iy += node.velNormal[1];
    node.iz += node.velNormal[2];

    // After all active grid points have propagated, update the time.
    if (m_debug) std::cerr << "t = " << node.time << " -> ";
    node.time += node.dt;
    if (m_debug) std::cerr << node.time << ".\n";

    DeactivateNode(node);
  }
  if (m_debug) std::cerr << "N = " << m_nTotal << ".\n\n";
}

void AvalancheGrid::DeactivateNode(AvalancheNode &node) {
  if (node.n == 0) node.active = false;

  if (node.velNormal[2] != 0) {
    if ((node.velNormal[2] < 0 && node.iz == 0) ||
        (node.velNormal[2] > 0 && node.iz == (int)m_zgrid.size() - 1))
      node.active = false;
  } else if (node.velNormal[1] != 0) {
    if ((node.velNormal[1] < 0 && node.iy == 0) ||
        (node.velNormal[1] > 0 && node.iy == (int)m_ygrid.size() - 1))
      node.active = false;
  } else {
    if ((node.velNormal[0] < 0 && node.ix == 0) ||
        (node.velNormal[0] > 0 && node.ix == (int)m_xgrid.size() - 1))
      node.active = false;
  }

  double e[3], v;
  int status;
  Medium *m = nullptr;
  m_sensor->ElectricField(m_xgrid[node.ix], m_ygrid[node.iy], m_zgrid[node.iz],
                          e[0], e[1], e[2], v, m, status);

  if (status == -5 || status == -6) {
    // If not inside a gas gap return false to terminate
    node.active = false;
  }

  if (!node.active) {
    // If node has terminated then the signal from the avalanche is calculated
    // (provided it has travelled at least one step).
    if (node.path.ts.size() > 1) {
      m_sensor->AddSignalWeightingPotential(-1, node.path.ts, node.path.xs,
                                            node.path.qs);
    }
    if (m_debug) {
      std::cout << m_className << "::DeactivateNode: Node deactivated.\n";
    }
  }
}

void AvalancheGrid::StartGridAvalanche() {
  // Start the AvalancheGrid algorithm.
  if (!m_run || m_activeNodes.empty() || !m_sensor) return;

  std::cout << m_className
            << "::StartGridAvalanche: Starting grid based simulation with "
            << m_nTotal << " initial electrons.\n";
  if (m_nTotal <= 0) {
    std::cerr << m_className << "::StartGridAvalanche: Cancelled.\n";
    return;
  }

  // If the sensor contains a parallel plate component, assign the nodes
  // to a layer and initialize the per-layer avalanche size counters.
  const auto nComponents = m_sensor->GetNumberOfComponents();
  for (size_t i = 0; i < nComponents; ++i) {
    auto cmp = m_sensor->GetComponent(i);
    auto pp = dynamic_cast<ComponentParallelPlate *>(cmp);
    if (!pp) continue;
    m_nLayer.assign(pp->NumberOfLayers(), 0);
    for (auto &node : m_activeNodes) {
      const double y = m_ygrid[node.iy];
      // The layers are numbered starting from one; GetLayer returns -1 for
      // a point outside the stack.
      const int im = pp->GetLayer(y);
      if (im < 1) {
        std::cerr << m_className << "::StartGridAvalanche:\n"
                  << "    Node at y = " << y
                  << " is outside the layers of the parallel-plate "
                     "component. Skipping it.\n";
        node.active = false;
        continue;
      }
      node.layer = im;
      m_nLayer[im - 1] += node.n;
    }
    break;
  }

  m_nestart = m_nTotal;

  // Main loop.
  while (m_run == true) {
    if (m_debug)
      std::cout
          << "============ \n"
          << m_className
          << "::StartGridAvalanche: Looping over nodes.\n ============ \n";
    NextAvalancheGridPoint();
  }

  std::vector<double> tlist = {};
  for (AvalancheNode &node : m_activeNodes) {
    tlist.push_back(node.time);
  }
  double maxTime = *max_element(std::begin(tlist), std::end(tlist));

  if (m_Saturated)
    std::cerr << m_className
              << "::StartGridAvalanche: Avalanche maximum size of " << m_MaxSize
              << " electrons reached at " << m_SaturationTime << " ns.\n";

  std::cerr << m_className
            << "::StartGridAvalanche: Final avalanche size = " << m_nTotal
            << " ended at t = " << maxTime << " ns.\n";

  return;
}

void AvalancheGrid::AddElectron(const double x, const double y, const double z,
                                const double t, const int n) {
  if (m_time == 0 && m_time != t && m_debug)
    std::cerr << m_className
              << "::AddElectron: Overwriting start time of avalanche for t "
                 "= 0 to "
              << t << ".\n";
  m_time = t;
  const bool ok = SnapToGrid(x, y, z, 0, n);
  if (ok && m_debug) {
    std::cout << m_className
              << "::AddElectron: Electron added at (t,x,y,z) =  (" << t << ","
              << x << "," << y << "," << z << ").\n";
  }
}

void AvalancheGrid::AddElectrons(AvalancheMicroscopic *avmc) {
  // Get the information of the electrons from the AvalancheMicroscopic class.
  if (!avmc) return;

  // Get initial positions of electrons
  for (const auto &electron : avmc->GetElectrons()) {
    // Skip electrons that are not stopped due to
    // the upper bound of the time range.
    if (electron.status != -17) continue;
    const auto &p1 = electron.path.at(0);
    const auto &p2 = electron.path.back();
    // HS: why use only the z component?
    const double vel = (p2.z - p1.z) / (p2.t - p1.t);
    m_time = p2.t;
    const bool ok = SnapToGrid(p2.x, p2.y, p2.z, vel);
    if (ok && m_debug) {
      std::cout << m_className
                << "::AddElectrons: Electron added at "
                   "(x,y,z) =  ("
                << p2.x << "," << p2.y << "," << p2.z << ").\n";
    }
  }
}

bool AvalancheGrid::GetParameters(AvalancheNode &node) {
  if (!m_sensor) return false;

  double x = m_xgrid[node.ix];
  double y = m_ygrid[node.iy];
  double z = m_zgrid[node.iz];

  if (m_debug) {
    std::cout << m_className
              << "::GetParameters: Getting parameters at "
                 "(x,y,z) =  ("
              << x << "," << y << "," << z << ").\n";
  }
  double e[3], v;
  int status;
  Medium *m = nullptr;
  m_sensor->ElectricField(x, y, z, e[0], e[1], e[2], v, m, status);

  if (m_debug) std::cout << "    Status = " << status << ".\n";
  // If not inside a gas gap return false to terminate
  if (status == -5 || status == -6) return false;

  if (m_Townsend >= 0) {
    node.townsend = m_Townsend;
  } else {
    // If Townsend coef. is not set by user, take it from the sensor.
    m->ElectronTownsend(e[0], e[1], e[2], 0., 0., 0., node.townsend);
  }

  if (m_Attachment >= 0) {
    node.attachment = m_Attachment;
  } else {
    // If attachment coef. is not set by user, take it from the sensor.
    m->ElectronAttachment(e[0], e[1], e[2], 0., 0., 0., node.attachment);
  }

  if (m_Velocity < 0.) {
    node.velocity = m_Velocity;
    node.velNormal = m_velNormal;
  } else {
    // If velocity is not set by user, take it from the sensor.
    double vx, vy, vz;
    m->ElectronVelocity(e[0], e[1], e[2], 0., 0., 0., vx, vy, vz);

    if (!AxisAlignedDirection(vx, vy, vz, node.velNormal)) {
      if (m_debug) {
        std::cerr << m_className << "::GetParameters:\n"
                  << "    The drift velocity is not along one of the "
                     "coordinate axes.\n";
      }
      return false;
    }
    node.velocity = -std::sqrt(vx * vx + vy * vy + vz * vz);
  }

  if (node.velNormal[0] != 0) {
    node.stepSize = m_xStepSize;
  } else if (node.velNormal[1] != 0) {
    node.stepSize = m_yStepSize;
  } else {
    node.stepSize = m_zStepSize;
  }

  if (m_debug) {
    std::cout << m_className << "::GetParameters:\n"
              << "    stepSize = " << node.stepSize << " [cm].\n"
              << "    velNormal = (" << node.velNormal[0] << ", "
              << node.velNormal[1] << ", " << node.velNormal[2] << ") [1].\n";
  }
  node.dt = std::abs(node.stepSize / node.velocity);

  // print
  if (m_debug || !m_printPar) {
    std::cout << m_className << "::GetParameters:\n"
              << "    Electric field = (" << 1.e-3 * e[0] << ", "
              << 1.e-3 * e[1] << ", " << 1.e-3 * e[2] << ") [kV/cm].\n"
              << "  Townsend = " << node.townsend
              << " [1/cm], Attachment = " << node.attachment
              << " [1/cm], Velocity = " << node.velocity << " [cm/ns].\n";
  }
  if (m_debug) std::cout << "    Time steps per loop " << node.dt << " ns.\n";
  m_printPar = true;
  return true;
}

void AvalancheGrid::Reset() {
  std::cout << m_className << "::Reset: Resetting AvalancheGrid.\n";
  m_time = 0.;
  m_nTotal = 0;
  m_run = true;

  m_Saturated = false;
  m_SaturationTime = -1;

  m_activeNodes.clear();
  m_nLayer.clear();
}

}  // namespace Garfield
