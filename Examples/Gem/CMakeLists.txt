# Use the code in this section for standalone projects
cmake_minimum_required(VERSION 3.12 FATAL_ERROR)
project(Gem)
if(NOT TARGET Garfield::Garfield)
  find_package(Garfield REQUIRED)
endif()

# ---Build executable------------------------------------------------------------
add_executable(gem gem.C)
target_link_libraries(gem Garfield::Garfield)

add_executable(gem_mt gem_mt.C)
target_link_libraries(gem_mt Garfield::Garfield)

add_executable(Fieldlines fieldlines.C)
target_link_libraries(Fieldlines Garfield::Garfield)

add_executable(gem-superposition-test gem-superposition-test.C)
target_link_libraries(gem-superposition-test Garfield::Garfield)

add_executable(gem-hvscan gem-hvscan.C)
target_link_libraries(gem-hvscan Garfield::Garfield)

# ---Copy all files locally to the build directory-------------------------------
foreach(_file ELIST.lis MPLIST.lis NLIST.lis PRNSOL.lis)
  configure_file(${_file} ${CMAKE_CURRENT_BINARY_DIR}/${_file} COPYONLY)
endforeach()
