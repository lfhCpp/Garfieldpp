#pragma once
#include <cmath>
namespace Garfield {
namespace PenningTransfer {
#ifdef __CUDACC__
#define GF_PT __host__ __device__
#else
#define GF_PT
#endif
// Simplified Magboltz transfer. Excitation energy includes the recoil factor.
GF_PT inline double Energy(double excitation, double threshold,
                           double probability, double uniform) {
  return threshold > 0. && excitation > threshold && uniform < probability
             ? excitation - threshold
             : 0.;
}
GF_PT inline double Radius(double lambda, double positiveUniform) {
  return lambda > 1.e-20 ? lambda * cbrt(positiveUniform) : 0.;
}
#undef GF_PT
}  // namespace PenningTransfer
}  // namespace Garfield
