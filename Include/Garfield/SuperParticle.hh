#ifndef G_SUPER_PARTICLE_H
#define G_SUPER_PARTICLE_H

#include <array>
#include <vector>

namespace Garfield {

class Sensor;

/// Super-particle representing a group of identical charge carriers.
struct SuperParticle {
  std::array<double, 3> x;  // Position
  std::array<double, 3> v;  // Velocity
  double t = 0;             // Time
  int w = 1;  // Weight (number of physical particles in the superparticle)
  int neighbours = 0;  // Number of neighbours within a certain distance
  int splits = 0;      // Make sure there isn't too many splits
};

/// Rule for assigning position and velocity to a merged particle.
enum class MergeScheme { ConserveMomentum, ConserveEnergy, Random };

/// Coalesce a set of particles into super-particles (and split up
/// overweight ones), aiming at the requested number of neighbours
/// within the local search radius, following the adaptive particle
/// management scheme of J. Teunissen and U. Ebert,
/// J. Comput. Phys. 259 (2014), 318-330,
/// https://doi.org/10.1016/j.jcp.2013.12.005
/// The search radius sets the scale of the density control: the
/// target weight of a particle is the number of carriers within this
/// radius divided by desiredNeighbours. Merge partners are paired
/// nearest-first in a combined position-velocity metric.
/// If radius is negative (default), it is derived from the swarm
/// itself (the median distance to the (10 x desiredNeighbours)-th
/// nearest particle, targeting roughly a tenfold reduction of the
/// particle count per call), capped by the local step-size hint of
/// the sensor (if one is provided and a hint is available).
/// The total weight is conserved.
void CreateSuperParticles(std::vector<SuperParticle>& p,
                          const int desiredNeighbours, const MergeScheme scheme,
                          Sensor* sensor, const double radius = -1.,
                          const bool debug = false);

}  // namespace Garfield

#endif
