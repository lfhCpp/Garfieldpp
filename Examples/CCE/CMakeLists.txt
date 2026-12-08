cmake_minimum_required(VERSION 3.12 FATAL_ERROR)
project(CCE)
if(NOT TARGET Garfield::Garfield)
  find_package(Garfield REQUIRED)
endif()

# ---Build executable------------------------------------------------------------
add_executable(cce cce.C)
target_link_libraries(cce Garfield::Garfield)

# ---Copy the field maps and the run script to the build directory---------------
file(GLOB _data RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}
     ${CMAKE_CURRENT_SOURCE_DIR}/*_des.grd ${CMAKE_CURRENT_SOURCE_DIR}/*_des.dat
     ${CMAKE_CURRENT_SOURCE_DIR}/wfield_*.txt)
foreach(_file ${_data})
  configure_file(${_file} ${_file} COPYONLY)
endforeach()
configure_file(runs.sh runs.sh COPYONLY)
