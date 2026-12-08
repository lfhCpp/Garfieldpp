cmake_minimum_required(VERSION 3.12 FATAL_ERROR)
project(IonizationChamber)

# --- Find Garfield++ --------------------------------------------------------
if(NOT TARGET Garfield::Garfield)
  find_package(Garfield REQUIRED)
endif()

# --- Include headers  -------------------------------------------------------
include_directories(${CMAKE_SOURCE_DIR})
include_directories($ENV{GARFIELD_HOME}/include)

# --- Define executable ------------------------------------------------------
add_executable(IonizationChamber IonizationChamber.cc)
target_link_libraries(IonizationChamber Garfield::Garfield)