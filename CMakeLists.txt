# Build Garfield++ library and examples
# Authors: Klaus Zenker, Pere Mato, Stefano Caiazza
cmake_minimum_required(VERSION 3.12 FATAL_ERROR)

project(Garfield VERSION 0.3
                 DESCRIPTION "Toolkit for the detailed simulation of particle detectors based on ionization measurement in gases and semiconductors"
                 HOMEPAGE_URL "https://garfieldpp.web.cern.ch/garfieldpp/"
                 LANGUAGES Fortran CXX)

option(GARFIELD_WITH_CUDA "Build CUDA code if possible" ON)
option(GARFIELD_CUDA_USE_FLOAT "Use float with CUDA code (for some performances issues on some hardware) default:double" FALSE)
option(GARFIELD_WITH_DEGRADE "Build Degrade." ON)
option(GARFIELD_WITH_EXAMPLES "Build Garfield++ examples" ON)
option(GARFIELD_WITH_DOC "Whether or not to create doxygen doc target." OFF)
option(GARFIELD_WITH_TESTS "Build Garfield++ tests" ON)
option(GARFIELD_WITH_GSL "Build Garfield++ with GSL (useless if C++>=17)" OFF)
option(GARFIELD_WITH_EIGEN "Use Eigen for linear algebra if available" ON)
option(GARFIELD_NATIVE_ARCH "Tune the build for the host CPU (-march=native)" OFF)


# Setting the default build type to be Release.
# Otherwise the default mode is Debug.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
  # Set the possible values of build type for cmake-gui
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
endif()

if(GARFIELD_WITH_CUDA)
  cmake_policy(PUSH)
  include(CheckLanguage)
  check_language(CUDA)
  if(CMAKE_CUDA_COMPILER)
    enable_language(CUDA)
    cmake_policy(SET CMP0104 NEW)
    if(CMAKE_CUDA_ARCHITECTURES STREQUAL "")
      set(CMAKE_CUDA_ARCHITECTURES "native")
    endif()
    add_subdirectory(GPU)
  else()
    message(WARNING "No CUDA support !")
    unset(GARFIELD_WITH_CUDA)
    unset(GARFIELD_WITH_CUDA CACHE)
    option(GARFIELD_WITH_CUDA "Build CUDA code if possible" OFF)
  endif()
  cmake_policy(POP)
endif()

#--- Set default installation prefix ------------------------------------------
if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
  if(DEFINED ENV{GARFIELD_INSTALL} )
    set(CMAKE_INSTALL_PREFIX
        $ENV{GARFIELD_INSTALL}
        CACHE PATH "Install path prefix, prepended onto install directories." FORCE)
  elseif(DEFINED ENV{GARFIELD_HOME} )
    set(CMAKE_INSTALL_PREFIX
        $ENV{GARFIELD_HOME}/install
        CACHE PATH "Install path prefix, prepended onto install directories." FORCE)
  else()
    set(CMAKE_INSTALL_PREFIX
        ${PROJECT_SOURCE_DIR}/install
        CACHE PATH "Install path prefix, prepended onto install directories." FORCE)
  endif()
else()
  message(
    STATUS "The installation folder is set to its default value ${CMAKE_INSTALL_PREFIX}")
endif()
message(STATUS "Install path: ${CMAKE_INSTALL_PREFIX}")
message(
  STATUS
    "If you want to change this path call cmake -DCMAKE_INSTALL_PREFIX=my_install_path ..."
)

# Adding the CMake folder to the search path for modules
list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/CMake)

#--- Use GNU-style hierarchy for installing build products --------------------
include(GNUInstallDirs)

#--- Dependencies -------------------------------------------------------------
if(DEFINED ENV{ROOTSYS})
  list(APPEND CMAKE_PREFIX_PATH $ENV{ROOTSYS})
elseif(DEFINED ROOTSYS)
  list(APPEND CMAKE_PREFIX_PATH ${ROOTSYS})
elseif(DEFINED ROOT_CMAKE_DIR)
  list(APPEND CMAKE_PREFIX_PATH ${ROOT_CMAKE_DIR})
# else()
#   message(
#     STATUS
#       "Please consider to set ROOTSYS or use -DROOTSYS=..."
#       "If still there is a problem, point to the directory which includes FindROOT.cmake using -DROOT_CMAKE_DIR=..."
# )
endif()

find_package(ROOT 6.0 REQUIRED COMPONENTS Geom Gdml MathCore)
# The CUDA target was created before ROOT was found. Pass its headers
# after discovery (no changes to the physical models).
if(TARGET GarfieldGPU)
  target_include_directories(GarfieldGPU PRIVATE ${ROOT_INCLUDE_DIRS})
endif()
#--- Define useful ROOT functions and macros (e.g. ROOT_GENERATE_DICTIONARY) --
if(${ROOT_VERSION} VERSION_LESS "6.20.0")
  # It only makes sense for ROOT < 6.20.
  # Afterwards it is loaded automatically by the find_package
  get_filename_component(Root_Use_File_Dir ${ROOT_USE_FILE} DIRECTORY)
  include("${Root_Use_File_Dir}/modules/RootNewMacros.cmake")
endif()

#--- Set the C++ standard (depending on the ROOT version) ---------------------
if(NOT DEFINED CMAKE_CXX_STANDARD)
  if(DEFINED ROOT_CXX_STANDARD)
    set(GARFIELD_CXX_STANDARD ${ROOT_CXX_STANDARD})
  elseif(${ROOT_CXX_FLAGS} MATCHES ".*-std=c\\+\\+([0-9][0-9])")
    set(GARFIELD_CXX_STANDARD ${CMAKE_MATCH_1})
  elseif(${ROOT_CXX_FLAGS} MATCHES ".*-std=c\\+\\+1z")
    set(GARFIELD_CXX_STANDARD 17)
  endif()
else()
  set(GARFIELD_CXX_STANDARD ${CMAKE_CXX_STANDARD})
endif()

# Garfield only parallelises C++ code, so only look for the C++ component.
# Searching the C component as well would fail on toolchains where OpenMP_C
# flags are unavailable and needlessly leave OpenMP disabled.
find_package(OpenMP COMPONENTS CXX)

# Capture the OpenMP settings discovered here so that the exported package
# configuration (GarfieldConfig.cmake) can reproduce them for consumers. On
# some toolchains (notably Apple Clang with a Homebrew/MacPorts libomp) CMake's
# FindOpenMP cannot locate the runtime without these hints, which would
# otherwise make find_package(Garfield) fail for downstream projects.
set(GARFIELD_OPENMP_HINTS "")
if(OpenMP_CXX_FOUND)
  string(APPEND GARFIELD_OPENMP_HINTS
    "  if(NOT DEFINED OpenMP_CXX_FLAGS)\n"
    "    set(OpenMP_CXX_FLAGS \"${OpenMP_CXX_FLAGS}\")\n"
    "  endif()\n"
    "  if(NOT DEFINED OpenMP_CXX_LIB_NAMES)\n"
    "    set(OpenMP_CXX_LIB_NAMES \"${OpenMP_CXX_LIB_NAMES}\")\n"
    "  endif()\n")
  foreach(_omp_lib IN LISTS OpenMP_CXX_LIB_NAMES)
    string(APPEND GARFIELD_OPENMP_HINTS
      "  if(NOT DEFINED OpenMP_${_omp_lib}_LIBRARY)\n"
      "    set(OpenMP_${_omp_lib}_LIBRARY \"${OpenMP_${_omp_lib}_LIBRARY}\")\n"
      "  endif()\n")
  endforeach()
endif()

#--- Optional Eigen backend for the linear-algebra routines -------------------
if(GARFIELD_WITH_EIGEN)
  # Eigen's ConfigVersion file interprets a requested version 3.4 as
  # "3.4.x only" (and version ranges require CMake >= 3.19), so find any
  # version and check the minimum requirement explicitly.
  find_package(Eigen3 QUIET)
  if(Eigen3_FOUND AND Eigen3_VERSION VERSION_LESS 3.4)
    message(STATUS "Found Eigen ${Eigen3_VERSION} but at least 3.4 is required.")
    set(Eigen3_FOUND FALSE)
  endif()
  if(Eigen3_FOUND)
    message(STATUS "Using Eigen ${Eigen3_VERSION} for linear algebra.")
  else()
    message(STATUS "Eigen not found. Using the built-in linear-algebra routines.")
  endif()
else()
  message(STATUS "Using the built-in linear-algebra routines (GARFIELD_WITH_EIGEN is OFF).")
endif()

# Add Magboltz
add_subdirectory(Magboltz)

# Add Degrade
if(GARFIELD_WITH_DEGRADE)
  add_subdirectory(Degrade)
endif()

# Create GarfieldRandom library
add_library(GarfieldRandom SHARED
  Source/Random.cc
  Source/RandomEngineRoot.cc
  Source/RandomEngineSTL.cc
)
target_include_directories(GarfieldRandom PUBLIC $<INSTALL_INTERFACE:include> $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/Include>)
target_link_libraries(GarfieldRandom PRIVATE ROOT::MathCore)
set_property(TARGET GarfieldRandom PROPERTY CXX_STANDARD_REQUIRED ON)
set_property(TARGET GarfieldRandom PROPERTY CXX_EXTENSIONS OFF)
set_property(TARGET GarfieldRandom PROPERTY CXX_STANDARD ${GARFIELD_CXX_STANDARD})

# Creating the main Garfield library
add_library(Garfield SHARED
            Source/AvalancheGrid.cc
            Source/AvalancheGridSpaceCharge.cc
            Source/AvalancheMC.cc
            Source/AvalancheMicroscopic.cc
            Source/Component.cc
            Source/ComponentAnalyticField.cc
            Source/ComponentAnsys121.cc
            Source/ComponentAnsys123.cc
            Source/ComponentCST.cc
            Source/ComponentChargedRing.cc
            Source/ComponentComsol.cc
            Source/ComponentConstant.cc
            Source/ComponentElmer.cc
            Source/ComponentElmer2d.cc
            Source/ComponentFieldMap.cc
            Source/InterfacePanels.cc
            Source/ComponentGrid.cc
            Source/ComponentNeBem2d.cc
            Source/ComponentNeBem3d.cc
            Source/ComponentNeBem3dMap.cc
            Source/ComponentParallelPlate.cc
            Source/ComponentPoisson2d.cc
            Source/ComponentPoisson3d.cc
            Source/ComponentPoissonComsol3d.cc
            Source/ComponentTcad2d.cc
            Source/ComponentTcad3d.cc
            Source/ComponentTcadBase.cc
            Source/ComponentUser.cc
            Source/ComponentVoxel.cc
            Source/DriftLineRKF.cc
            Source/GeometryRoot.cc
            Source/GeometrySimple.cc
            Source/KDTree.cc
            Source/Medium.cc
            Source/MediumCdTe.cc
            Source/MediumDiamond.cc
            Source/MediumGaAs.cc
            Source/MediumGaN.cc
            Source/MediumGas.cc
            Source/MediumMagboltz.cc
            Source/MediumSilicon.cc
            Source/NeBemInterface.cpp
            Source/Numerics.cc
            Source/MicroscopicBatch.cc
            Source/MicroscopicDrift.cc
            Source/SharedCellDrift.cc
            Source/MicroscopicCascade.cc
            Source/OpticalData.cc
            Source/Polygon.cc
            Source/QuadTree.cc
            Source/Sensor.cc
            Source/Shaper.cc
            Source/Solid.cc
            Source/SolidBox.cc
            Source/SolidExtrusion.cc
            Source/SolidHole.cc
            Source/SolidRidge.cc
            Source/SolidSphere.cc
            Source/SolidTube.cc
            Source/SolidWire.cc
            Source/SuperParticle.cc
            Source/TetrahedralTree.cc
            Source/TGeoTet.cc
            Source/Track.cc
            Source/TrackBichsel.cc
            Source/TrackElectron.cc
            Source/TrackHeed.cc
            Source/TrackPAI.cc
            Source/TrackSimple.cc
            Source/TrackSrim.cc
            Source/TrackTrim.cc
            Source/ViewBase.cc
            Source/ViewCell.cc
            Source/ViewDrift.cc
            Source/ViewFEMesh.cc
            Source/ViewField.cc
            Source/ViewGeometry.cc
            Source/ViewIsochrons.cc
            Source/ViewMedium.cc
            Source/ViewSignal.cc
            $<$<BOOL:${GARFIELD_WITH_DEGRADE}>:Source/TrackDegrade.cc>
)

if(GARFIELD_CUDA_USE_FLOAT)
  target_compile_definitions(Garfield PRIVATE GARFIELD_CUDA_USE_FLOAT)
endif()
target_compile_options(Garfield PRIVATE
  $<$<OR:$<CXX_COMPILER_ID:Clang>,$<CXX_COMPILER_ID:AppleClang>,$<CXX_COMPILER_ID:GNU>>:
      $<$<BOOL:${GARFIELD_NATIVE_ARCH}>:-march=native>
      -Wall
      -Wextra
      -pedantic
      -Wfatal-errors
      -Wno-missing-braces
      -Wshadow>
      $<$<CXX_COMPILER_ID:MSVC>:/W3>)
target_link_libraries(Garfield PUBLIC GarfieldRandom)
set_property(TARGET Garfield PROPERTY CXX_STANDARD_REQUIRED ON)
set_property(TARGET Garfield PROPERTY CXX_EXTENSIONS OFF)
set_property(TARGET Garfield PROPERTY CXX_STANDARD ${GARFIELD_CXX_STANDARD})
add_library(Garfield::Garfield ALIAS Garfield)

# Creating the main Garfield library
set(GARFIELD_HEADERS
Garfield/AvalancheGrid.hh
Garfield/ComponentFieldMap.hh
Garfield/MediumDiamond.hh
Garfield/Random.hh
Garfield/SolidWire.hh
Garfield/Vector.hh
Garfield/AvalancheGridSpaceCharge.hh
Garfield/ComponentGrid.hh
Garfield/FundamentalConstants.hh
Garfield/MediumGaAs.hh
Garfield/RandomEngine.hh
Garfield/TGeoTet.hh
Garfield/ViewBase.hh
Garfield/AvalancheMC.hh
Garfield/ComponentNeBem2d.hh
Garfield/GarfieldConstants.hh
Garfield/MediumGaN.hh
Garfield/Symmetry.hh
Garfield/RandomEngineRoot.hh
Garfield/TetrahedralTree.hh
Garfield/ViewCell.hh
Garfield/AvalancheMicroscopic.hh
Garfield/ComponentNeBem3d.hh
Garfield/Geometry.hh
Garfield/MediumGas.hh
Garfield/RandomEngineSTL.hh
Garfield/Track.hh
Garfield/ViewDrift.hh
Garfield/Component.hh
Garfield/ComponentNeBem3dMap.hh
Garfield/GeometryRoot.hh
Garfield/MediumMagboltz.hh
Garfield/Sensor.hh
Garfield/TrackBichsel.hh
Garfield/ViewFEMesh.hh
Garfield/ComponentAnalyticField.hh
Garfield/ComponentParallelPlate.hh
Garfield/ComponentPoisson2d.hh
Garfield/ComponentPoisson3d.hh
Garfield/ComponentPoissonComsol3d.hh
Garfield/GeometrySimple.hh
Garfield/MediumPlastic.hh
Garfield/Shaper.hh
Garfield/SuperParticle.hh
Garfield/TrackDegrade.hh
Garfield/ViewField.hh
Garfield/ComponentAnsys121.hh
Garfield/ComponentTcad2d.hh
Garfield/MediumSilicon.hh
Garfield/Solid.hh
Garfield/TrackElectron.hh
Garfield/ViewGeometry.hh
Garfield/ComponentAnsys123.hh
Garfield/ComponentTcad3d.hh
Garfield/KDTree.hh
Garfield/MultiProcessInterface.hh
Garfield/SolidBox.hh
Garfield/TrackHeed.hh
Garfield/ViewIsochrons.hh
Garfield/ComponentCST.hh
Garfield/ComponentTcadBase.hh
Garfield/Numerics.hh
Garfield/SolidExtrusion.hh
Garfield/TrackPAI.hh
Garfield/ViewMedium.hh
Garfield/ComponentComsol.hh
Garfield/ComponentUser.hh
Garfield/MagboltzInterface.hh
Garfield/OpticalData.hh
Garfield/SolidHole.hh
Garfield/TrackSimple.hh
Garfield/ViewSignal.hh
Garfield/ComponentConstant.hh
Garfield/ComponentVoxel.hh
Garfield/Medium.hh
Garfield/SolidRidge.hh
Garfield/TrackSrim.hh
Garfield/ComponentElmer.hh
Garfield/DegradeInterface.hh
Garfield/MediumCdTe.hh
Garfield/Polygon.hh
Garfield/SolidSphere.hh
Garfield/TrackTrim.hh
Garfield/ComponentElmer2d.hh
Garfield/DriftLineRKF.hh
Garfield/MediumConductor.hh
Garfield/QuadTree.hh
Garfield/SolidTube.hh
Garfield/Utilities.hh
Garfield/ParticleTypes.hh
Garfield/AvalancheMicroscopicTypes.hh
Garfield/ComponentChargedRing.hh
Garfield/Exceptions.hh
Garfield/InterfacePanels.hh
)
foreach(HEADER ${GARFIELD_HEADERS})
  set(GARFIELD_PUBLIC_HEADERS ${GARFIELD_PUBLIC_HEADERS} "Include/${HEADER}")
endforeach()
set_target_properties(Garfield PROPERTIES PUBLIC_HEADER "${GARFIELD_PUBLIC_HEADERS}")
target_link_libraries(Garfield PUBLIC ROOT::Tree ROOT::RIO)

target_link_libraries(Garfield PUBLIC ROOT::Geom
                                      ROOT::Gdml
                                      ROOT::Graf3d
                                      Garfield::Heed
                                      Magboltz::Magboltz
                                      neBEM::neBEM
                                      $<$<BOOL:${GARFIELD_WITH_DEGRADE}>:Degrade::Degrade>
                                      $<$<BOOL:${OpenMP_CXX_FOUND}>:OpenMP::OpenMP_CXX>)
# GPU implementation is already linked into the shared library. It must
# not leak an uninstalled -lGarfieldGPU into downstream CMake projects.
if(GARFIELD_WITH_CUDA)
  target_link_libraries(Garfield PRIVATE GarfieldGPU)
endif()
target_compile_definitions(Garfield PRIVATE $<$<BOOL:${GARFIELD_WITH_CUDA}>:USEGPU>)
if(GARFIELD_WITH_EIGEN AND Eigen3_FOUND)
  target_compile_definitions(Garfield PRIVATE GARFIELD_USE_EIGEN)
  target_link_libraries(Garfield PRIVATE Eigen3::Eigen)
endif()
target_include_directories(Garfield INTERFACE $<INSTALL_INTERFACE:include>
                                    PRIVATE $<$<BOOL:${GARFIELD_WITH_CUDA}>:$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/GPU>> $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/NeBem>
                                    PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/Include>)

#--- Create ROOT dictionary ---------------------------------------------------
root_generate_dictionary(GarfieldDict "${GARFIELD_HEADERS}" LINKDEF "${CMAKE_CURRENT_SOURCE_DIR}/Include/Garfield/LinkDef.h" MODULE Garfield)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/libGarfield_rdict.pcm DESTINATION ${CMAKE_INSTALL_LIBDIR} OPTIONAL)

#--- If you cannot create symbolic links turn FALSE the library version -------
option(BUILD_WITH_VERSION_NUMBER
       "If you cannot create symbolic links turn FALSE the library version" TRUE)
if(BUILD_WITH_VERSION_NUMBER)
  set_target_properties(Garfield PROPERTIES SOVERSION ${Garfield_VERSION})
endif()
mark_as_advanced(BUILD_WITH_VERSION_NUMBER)

add_subdirectory(NeBem)

# Add Heed
add_subdirectory(Heed)

#--- Install the header files -------------------------------------------------
install(TARGETS Garfield GarfieldRandom EXPORT "${PROJECT_NAME}Targets"
        LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
        PUBLIC_HEADER DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/Garfield")

install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Data
        DESTINATION ${CMAKE_INSTALL_DATAROOTDIR}/Garfield/)

#--- Target for Doxygen documentation -----------------------------------------
if(GARFIELD_WITH_DOC)
  add_subdirectory(Doc)
endif()

#--- Build the examples -------------------------------------------------------
if(GARFIELD_WITH_EXAMPLES)
  message(
    STATUS
      "Garfield++ examples will be built. In order disable this option use -DWITH_EXAMPLES=OFF"
  )
  add_subdirectory(Examples)
else()
  message(STATUS "Building of examples is switched off.")
endif()

add_subdirectory(CMake)

if(GARFIELD_WITH_TESTS)
  include(CTest)
  add_subdirectory(Tests)
endif()

install(FILES Include/Garfield/MicroscopicBatch.hh Include/Garfield/MicroscopicBatch.cuh
              Include/Garfield/MicroscopicDrift.hh
              Include/Garfield/SharedCellDrift.hh Include/Garfield/DeviceMemory.hh
              Include/Garfield/MicroscopicCascade.hh Include/Garfield/MicroscopicCascade.cuh
              Include/Garfield/PenningTransfer.hh DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/Garfield)
