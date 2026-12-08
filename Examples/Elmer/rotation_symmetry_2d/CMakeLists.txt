cmake_minimum_required(VERSION 3.12 FATAL_ERROR)
project(RotationSymmetry2D)
if(NOT TARGET Garfield::Garfield)
  find_package(Garfield REQUIRED)
endif()

# ---Build executable------------------------------------------------------------
add_executable(rotation_symmetry_2d_example rotation_symmetry_2d.cc)
target_link_libraries(rotation_symmetry_2d_example Garfield::Garfield ROOT::Core
                      ROOT::Gpad ROOT::Graf)

# ---Copy all files locally to the build directory-------------------------------
foreach(_file counter_cylinder/counter_cylinder.result
              counter_cylinder/dielectrics.dat
              counter_cylinder/entities.sif
              counter_cylinder/mesh.boundary
              counter_cylinder/mesh.elements
              counter_cylinder/mesh.header
              counter_cylinder/mesh.names
              counter_cylinder/mesh.nodes
              counter_cylinder.msh
              counter_cylinder.sif)
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/${_file} ${_file} COPYONLY)
endforeach()
