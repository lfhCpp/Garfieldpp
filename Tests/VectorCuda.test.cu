#include <cuda.h>
#include <cuda_runtime.h>
#include <stdio.h>

#include "Assert.hh"
#include "Garfield/Vector.hh"

/// Fill an array on the device from a Vec3D constructed there.
__global__ void FillOnDevice(double* out) {
  Garfield::Vec3D vec{1.0, 1.2, 1.3};
  out[0] = vec.x();
  out[1] = vec.y();
  out[2] = vec.z();
}

int main() {
  // A vector constructed on the device must come back with the values it
  // was given (Vector.hh is compiled as device code here).
  constexpr size_t nBytes = 3 * sizeof(double);
  double* device = nullptr;
  if (EXPECT_EQUAL(cudaMalloc(&device, nBytes), cudaSuccess)) {
    FillOnDevice<<<1, 1>>>(device);
    EXPECT_EQUAL(cudaDeviceSynchronize(), cudaSuccess);
    EXPECT_EQUAL(cudaGetLastError(), cudaSuccess);
    double host[3] = {0., 0., 0.};
    EXPECT_EQUAL(cudaMemcpy(host, device, nBytes, cudaMemcpyDeviceToHost),
                 cudaSuccess);
    cudaFree(device);
    EXPECT_NEAR(host[0], 1.0, 1.e-12);
    EXPECT_NEAR(host[1], 1.2, 1.e-12);
    EXPECT_NEAR(host[2], 1.3, 1.e-12);
  }

  // The same class on the host side.
  Garfield::Vec3D vec{3.14, 3.15, 3.16};
  EXPECT_NEAR(vec.x(), 3.14, 1.e-12);
  EXPECT_NEAR(vec.y(), 3.15, 1.e-12);
  EXPECT_NEAR(vec.z(), 3.16, 1.e-12);
  return TEST_SUMMARY("VectorCuda.test");
}
