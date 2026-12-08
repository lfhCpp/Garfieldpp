cmake_minimum_required(VERSION 3.12 FATAL_ERROR)
project(Poisson2d)
if(NOT TARGET Garfield::Garfield)
  find_package(Garfield REQUIRED)
endif()

# ---Build executable------------------------------------------------------------
add_executable(stripPoisson2d strip.C)
target_link_libraries(stripPoisson2d Garfield::Garfield)

if(GARFIELD_WITH_CUDA)
  add_executable(poisson2dCudaPair cudaPair.C)
  target_link_libraries(poisson2dCudaPair Garfield::Garfield)
endif()
