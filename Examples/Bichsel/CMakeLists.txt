cmake_minimum_required(VERSION 3.12 FATAL_ERROR)
project(Bichsel)
if(NOT TARGET Garfield::Garfield)
  find_package(Garfield REQUIRED)
endif()

# ---Build executable------------------------------------------------------------
add_executable(edep_bichsel edep_bichsel.C)
target_link_libraries(edep_bichsel Garfield::Garfield)
