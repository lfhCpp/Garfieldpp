cmake_minimum_required(VERSION 3.12 FATAL_ERROR)
project(GemComsol)
if(NOT TARGET Garfield::Garfield)
  find_package(Garfield REQUIRED)
endif()

# ---Build executable------------------------------------------------------------
add_executable(gem_comsol gem.C)
target_link_libraries(gem_comsol Garfield::Garfield)

add_executable(comsol_space_charge spaceCharge.C)
target_link_libraries(comsol_space_charge Garfield::Garfield)

# ---Copy all files locally to the build directory-------------------------------
foreach(_file dielectrics.dat potential.txt mesh.mphtxt)
  configure_file(${_file} ${_file} COPYONLY)
endforeach()
