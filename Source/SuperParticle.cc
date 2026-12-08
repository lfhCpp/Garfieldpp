#include "Garfield/SuperParticle.hh"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>

#include "Garfield/KDTree.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"

namespace {

void PrintParticle(const Garfield::SuperParticle& p) {
  std::cout << "\tPosition: (" << p.x[0] << ", " << p.x[1] << ", " << p.x[2]
            << ")\tVelocity: (" << p.v[0] << ", " << p.v[1] << ", " << p.v[2]
            << ")\tWeight: " << p.w << "\n";
}

double SearchRadius(Garfield::Sensor* sensor, const std::array<double, 3>& x,
                    const double userRadius, const double rDefault) {
  // An explicit user-requested radius overrides everything.
  if (userRadius > 0.) return userRadius;
  // Otherwise use the radius derived from the swarm, capped by the
  // local resolution of the field calculation (where available).
  const double hint = sensor ? sensor->StepSizeHint(x[0], x[1], x[2]) : -1.;
  if (hint > 0.) return std::min(rDefault, hint);
  return rDefault;
}

/// Median distance to the k-th nearest particle, estimated from a
/// subset of at most 512 particles.
double TypicalDistance(const Garfield::KDTree& tree, const std::size_t n,
                       const std::size_t k) {
  if (n < 2 || k < 1) return -1.;
  const std::size_t nn = std::min(k, n - 1);
  const std::size_t stride = n <= 512 ? 1 : n / 512;
  std::vector<double> distances;
  for (std::size_t i = 0; i < n; i += stride) {
    std::vector<Garfield::KDTreeResult> result;
    tree.n_nearest_around_point(i, 0, nn, result);
    if (result.empty()) continue;
    double d2max = 0.;
    for (const auto& r : result) d2max = std::max(d2max, r.dis);
    distances.push_back(d2max);
  }
  if (distances.empty()) return -1.;
  std::nth_element(distances.begin(),
                   distances.begin() + distances.size() / 2, distances.end());
  return std::sqrt(distances[distances.size() / 2]);
}

}  // namespace

namespace Garfield {

namespace {

/// One merge/split sweep over the particle list. Sets status to true
/// if the list was modified, false if a fixed point has been reached.
void ComputeSuperParticle(int desiredNeighbours, std::vector<SuperParticle>& p,
                          std::array<double, 3>& xRef,
                          const MergeScheme scheme, const bool debug,
                          bool& status) {
  // Step 1: Divide the particles into 'merge' and 'split' groups
  std::vector<SuperParticle> merge;
  std::vector<SuperParticle> split;
  std::vector<SuperParticle> noChange;

  std::vector<double> typicalLengthArr;
  std::vector<double> typicalVelocityArr;

  for (std::size_t i = 0; i < p.size(); ++i) {
    double optWeight =
        std::max(1., (double)p[i].neighbours / desiredNeighbours);
    if (p[i].w < 2. / 3. * optWeight && p[i].splits < 3) {
      merge.push_back(p[i]);

      std::array<double, 3> x = {p[i].x[0] - xRef[0], p[i].x[1] - xRef[1],
                                 p[i].x[2] - xRef[2]};
      typicalLengthArr.push_back(
          std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]));
      typicalVelocityArr.push_back(std::sqrt(p[i].v[0] * p[i].v[0] +
                                             p[i].v[1] * p[i].v[1] +
                                             p[i].v[2] * p[i].v[2]));
    } else if (p[i].w > 3. / 2. * optWeight && p[i].splits < 3)
      split.push_back(p[i]);
    else
      noChange.push_back(p[i]);
  }

  if (noChange.size() == p.size()) {
    status = false;
    return;
  }

  std::vector<SuperParticle> super;
  if (merge.size() > 0) {
    auto sortMerge = [desiredNeighbours](SuperParticle& a, SuperParticle& b) {
      double aOptWeight =
          std::max(1., (double)a.neighbours / desiredNeighbours);
      double bOptWeight =
          std::max(1., (double)b.neighbours / desiredNeighbours);
      return a.w / aOptWeight < b.w / bOptWeight;
    };
    std::sort(merge.begin(), merge.end(), sortMerge);
    std::sort(typicalLengthArr.begin(), typicalLengthArr.end());
    std::sort(typicalVelocityArr.begin(), typicalVelocityArr.end());
    const double lengthMedian =
        typicalLengthArr[std::floor(typicalLengthArr.size() / 2.)];
    const double velocityMedian =
        typicalVelocityArr[std::floor(typicalVelocityArr.size() / 2.)];

    // Step 2a: Build a kD tree for the 'merge' group
    const double lambdaV = lengthMedian / velocityMedian;
    KDTreeArray data(merge.size());
    for (std::size_t i = 0; i < merge.size(); i++) {
      data[i] = {merge[i].x[0] - xRef[0], merge[i].x[1] - xRef[1],
                 merge[i].x[2] - xRef[2], lambdaV * merge[i].v[0],
                 lambdaV * merge[i].v[1], lambdaV * merge[i].v[2]};
    }
    KDTree tree(data);

    // Step 2b: Merge the particles in the 'merge' group.
    // Each particle is paired with its nearest still-active partner
    // in the 6-D (position + scaled velocity) metric, without a
    // distance cutoff; the search radius only enters the density
    // estimate (the optimal weights). Cf. Teunissen & Ebert,
    // J. Comput. Phys. 259 (2014), 318.
    std::vector<bool> inactiveIdx(merge.size());
    std::fill(inactiveIdx.begin(), inactiveIdx.end(), false);

    for (std::size_t i = 0; i < merge.size(); i++) {
      if (inactiveIdx[i]) continue;
      if (merge.size() < 2) break;
      // Expand the neighbour query until an active partner is found
      // (results are not sorted; scan for the closest one).
      std::size_t idx = merge.size();
      for (std::size_t nn = 2;; nn *= 2) {
        const std::size_t nQuery = std::min(nn, merge.size() - 1);
        std::vector<KDTreeResult> result;
        tree.n_nearest_around_point(i, 1, nQuery, result);
        double d2min = -1.;
        for (const auto& r : result) {
          if (r.idx == i || inactiveIdx[r.idx]) continue;
          if (d2min < 0. || r.dis < d2min) {
            d2min = r.dis;
            idx = r.idx;
          }
        }
        if (idx < merge.size() || nQuery >= merge.size() - 1) break;
      }
      if (idx >= merge.size()) {
        // No active partner left; keep the particle as it is.
        continue;
      }
      {
        inactiveIdx[i] = true;
        inactiveIdx[idx] = true;

        if (debug) {
          std::cout << "\nMerging the particles to superparticle:\n";
          std::cout << "Particle 1:";
          PrintParticle(merge[i]);
          std::cout << "Particle 2:";
          PrintParticle(merge[idx]);
        }

        int wNew = merge[i].w + merge[idx].w;
        double xNew[3];
        double vNew[3];
        double tNew;
        int splitsNew;
        bool skipMerge = false;

        switch (scheme) {
          case MergeScheme::ConserveMomentum:
            for (std::size_t k = 0; k < 3; k++) {
              xNew[k] = (merge[i].w * merge[i].x[k] +
                         merge[idx].w * merge[idx].x[k]) /
                        wNew;
              vNew[k] = (merge[i].w * merge[i].v[k] +
                         merge[idx].w * merge[idx].v[k]) /
                        wNew;
            }
            tNew = std::max(merge[i].t, merge[idx].t);
            splitsNew = std::max(merge[i].splits, merge[idx].splits);

            break;
          case MergeScheme::ConserveEnergy: {
            double vAvg[3], vAvgHat[3];

            for (std::size_t k = 0; k < 3; k++)
              vAvg[k] = (merge[i].w * merge[i].v[k] +
                         merge[idx].w * merge[idx].v[k]) /
                        wNew;
            double vAvgNorm = std::sqrt(vAvg[0] * vAvg[0] + vAvg[1] * vAvg[1] +
                                        vAvg[2] * vAvg[2]);
            for (std::size_t k = 0; k < 3; k++) vAvgHat[k] = vAvg[k] / vAvgNorm;
            double vAvgLength =
                std::sqrt((merge[i].w * (merge[i].v[0] * merge[i].v[0] +
                                         merge[i].v[1] * merge[i].v[1] +
                                         merge[i].v[2] * merge[i].v[2]) +
                           merge[idx].w * (merge[idx].v[0] * merge[idx].v[0] +
                                           merge[idx].v[1] * merge[idx].v[1] +
                                           merge[idx].v[2] * merge[idx].v[2])) /
                          wNew);

            for (std::size_t k = 0; k < 3; k++) {
              xNew[k] = (merge[i].w * merge[i].x[k] +
                         merge[idx].w * merge[idx].x[k]) /
                        wNew;
              vNew[k] = vAvgLength * vAvgHat[k];
            }
            tNew = std::max(merge[i].t, merge[idx].t);
            splitsNew = std::max(merge[i].splits, merge[idx].splits);

            break;
          }
          case MergeScheme::Random: {
            int ranIdx = (RndmUniform() < (double)merge[i].w / wNew) ? i : idx;

            for (std::size_t k = 0; k < 3; k++) {
              xNew[k] = merge[ranIdx].x[k];
              vNew[k] = merge[ranIdx].v[k];
            }
            tNew = merge[ranIdx].t;
            splitsNew = merge[ranIdx].splits;

            break;
          }
          default:
            std::cerr << "The scheme is invalid. Choose any of "
                         "these:\n\tConserveMomentum\tConserveEnergy\tRandom\n";
            // Skip the merge; keep both particles unchanged
            // (they are collected as unmerged at the end).
            inactiveIdx[i] = false;
            inactiveIdx[idx] = false;
            skipMerge = true;
            break;
        }
        if (skipMerge) continue;

        SuperParticle sp;
        for (std::size_t k = 0; k < 3; k++) {
          sp.x[k] = xNew[k];
          sp.v[k] = vNew[k];
        }
        sp.t = tNew;
        sp.w = wNew;
        sp.splits = splitsNew;
        super.push_back(sp);

        if (debug) {
          std::cout << "Merged:";
          PrintParticle(sp);
        }
      }
    }
    for (std::size_t i = 0; i < merge.size(); i++) {
      if (!inactiveIdx[i]) noChange.push_back(merge[i]);
    }

    if (noChange.size() == p.size()) {
      status = false;
      return;
    }
  }

  // Step 3: Split the particles in the 'split' group
  std::vector<SuperParticle> splitNew(split.size());
  if (split.size() > 0) {
    for (std::size_t i = 0; i < split.size(); i++) {
      if (debug) {
        std::cout << "\nSplitting the superpaticle to particles\n";
        std::cout << "Superparticle:";
        PrintParticle(split[i]);
      }

      for (std::size_t j = 0; j < 3; j++) {
        splitNew[i].x[j] = split[i].x[j];
        splitNew[i].v[j] = split[i].v[j];
      }
      splitNew[i].t = split[i].t;
      splitNew[i].w = std::floor(split[i].w / 2.);
      split[i].w = std::floor((split[i].w + 1) / 2.);
      split[i].splits += 1;
      splitNew[i].splits = split[i].splits;

      if (debug) {
        std::cout << "Split 1:";
        PrintParticle(split[i]);
        std::cout << "Split 2:";
        PrintParticle(splitNew[i]);
      }
    }
  }

  p.clear();
  std::copy(noChange.begin(), noChange.end(), std::back_inserter(p));
  std::copy(super.begin(), super.end(), std::back_inserter(p));
  std::copy(split.begin(), split.end(), std::back_inserter(p));
  std::copy(splitNew.begin(), splitNew.end(), std::back_inserter(p));
  status = true;
}

}  // namespace

void CreateSuperParticles(std::vector<SuperParticle>& p,
                          const int desiredNeighbours, const MergeScheme scheme,
                          Sensor* sensor, const double radius,
                          const bool debug) {
  if (p.empty()) {
    return;
  }

  if (debug) {
    std::cout << "The old particles are:\n";
    for (std::size_t i = 0; i < p.size(); i++) PrintParticle(p[i]);
  }

  std::array<double, 3> xAvg = {0, 0, 0};
  int xTotal = 0;
  for (std::size_t i = 0; i < p.size(); i++) {
    xAvg[0] += p[i].x[0] * p[i].w;
    xAvg[1] += p[i].x[1] * p[i].w;
    xAvg[2] += p[i].x[2] * p[i].w;
    xTotal += p[i].w;
  }
  xAvg[0] /= xTotal;
  xAvg[1] /= xTotal;
  xAvg[2] /= xTotal;

  bool changeStatus = true;
  int iter = 0;
  // Default search radius (used if the user did not request an
  // explicit one), derived from the initial swarm on the first
  // iteration and then kept fixed.
  double rDefault = -1.;

  while (changeStatus && iter < 100) {
    if (debug) std::cout << "\nIteration " << iter + 1 << ":\n";

    std::map<std::array<double, 3>, int> count;
    KDTreeArray neigbourData(p.size());
    for (std::size_t i = 0; i < p.size(); i++) {
      count[p[i].x]++;
      if (count[p[i].x] > 12) {
        std::cerr
            << "CreateSuperParticles: "
            << "Same position can't exceed KD tree bucketsize, adding small "
               "fluctuation to position\n";

        count[p[i].x]--;
        p[i].x[0] += RndmUniform() * 1.e-10;
        p[i].x[1] += RndmUniform() * 1.e-10;
        p[i].x[2] += RndmUniform() * 1.e-10;
        count[p[i].x]++;
      }
      neigbourData[i] = {p[i].x[0] - xAvg[0], p[i].x[1] - xAvg[1],
                         p[i].x[2] - xAvg[2]};
    }
    count.clear();

    KDTree neighbourTree(neigbourData);
    if (radius <= 0. && rDefault < 0.) {
      // Estimate the radius at which a typical particle sees ten
      // times the desired number of neighbours in the initial swarm,
      // such that each call reduces the number of particles by
      // roughly an order of magnitude. At the radius where a particle
      // sees exactly desiredNeighbours carriers the swarm would
      // already satisfy the density target and nothing would merge.
      rDefault =
          TypicalDistance(neighbourTree, p.size(), 10 * desiredNeighbours);
      // Last resort (single particle): the value is immaterial since
      // there are no pairs to merge.
      if (rDefault < 0.) rDefault = 50.e-4;
      if (debug) {
        std::cout << "CreateSuperParticles: Search radius " << rDefault
                  << " cm.\n";
      }
    }
    for (std::size_t i = 0; i < p.size(); i++) {
      std::vector<KDTreeResult> result;
      const double dmax = SearchRadius(sensor, p[i].x, radius, rDefault);
      neighbourTree.r_nearest_around_point(i, 0, dmax * dmax, result);
      int neighbourSum = 0;
      for (std::size_t j = 0; j < result.size(); j++) {
        if (i == result[j].idx) continue;
        neighbourSum += p[result[j].idx].w;
      }
      p[i].neighbours = neighbourSum;
    }

    ComputeSuperParticle(desiredNeighbours, p, xAvg, scheme, debug,
                         changeStatus);
    iter++;
  }
  if (debug) {
    if (iter < 100)
      std::cout << "Done due to no new changes\n";
    else
      std::cout << "Done due to maximal iteration reached\n";

    std::cout << "\nThe new particles are:\n";
    for (std::size_t i = 0; i < p.size(); i++) PrintParticle(p[i]);
  }
}

}  // namespace Garfield
