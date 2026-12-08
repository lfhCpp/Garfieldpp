cmake_minimum_required(VERSION 3.12 FATAL_ERROR)
project(Poisson3d)
if(NOT TARGET Garfield::Garfield)
  find_package(Garfield REQUIRED)
endif()

# ---Build executable------------------------------------------------------------
add_executable(ionCloud ionCloud.C)
target_link_libraries(ionCloud Garfield::Garfield)

if(GARFIELD_WITH_CUDA)
  add_executable(poisson3dCudaPair cudaPair.C)
  target_link_libraries(poisson3dCudaPair Garfield::Garfield)
endif()
