# Build a test program and register it with CTest.
#
#   garfield_add_test(<name> SOURCE <file> LABELS <label>...
#                     [TIMEOUT <sec>] [ENVIRONMENT <var>=<value>...])
#
# Every test carries a tier label and a category label:
#  - tier:     "quick" (run on every push) or "nightly" (scheduled pipeline).
#  - category: "unit" (no physics input) or "physics".
#
# The timeout is meant to catch a test that hangs, not to police its run time.
# The default (60 s) is about an order of magnitude above what the tests need
# on a development machine, which leaves room for a slower CI runner. Give a
# test an explicit TIMEOUT if it does not fit in that budget.
# See README.md for the conventions tests are expected to follow.
function(garfield_add_test name)
  cmake_parse_arguments(ARG "" "SOURCE;TIMEOUT" "LABELS;ENVIRONMENT" ${ARGN})
  if(NOT ARG_TIMEOUT)
    set(ARG_TIMEOUT 60)
  endif()
  add_executable(${name} ${ARG_SOURCE})
  target_link_libraries(${name} PRIVATE Garfield::Garfield)
  target_include_directories(${name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  add_test(NAME ${name} COMMAND ${name})
  set_tests_properties(${name} PROPERTIES
    LABELS "${ARG_LABELS}"
    TIMEOUT ${ARG_TIMEOUT}
    # Results should be reproducible; run single-threaded unless a test
    # explicitly asks for more threads.
    ENVIRONMENT "OMP_NUM_THREADS=1;${ARG_ENVIRONMENT}")
endfunction()

# Some classes read their input tables from
# $GARFIELD_INSTALL/share/Garfield/Data (TrackBichsel, and MediumMagboltz for
# the de-excitation data). Stage a directory with that layout in the build
# tree, pointing at the copy in the source tree, so that those tests also work
# in a build that has not been installed (as in CI).
set(_datadir "${CMAKE_CURRENT_BINARY_DIR}/datadir")
file(MAKE_DIRECTORY "${_datadir}/share/Garfield")
file(CREATE_LINK "${PROJECT_SOURCE_DIR}/Data"
     "${_datadir}/share/Garfield/Data" SYMBOLIC COPY_ON_ERROR)

garfield_add_test(CollisionTypes.test SOURCE CollisionTypes.test.cpp
                  LABELS "quick;unit")
# What every component has to do, whichever component it is.
garfield_add_test(ComponentContract.test
                  SOURCE ComponentContract.test.cpp
                  LABELS "quick;physics"
                  ENVIRONMENT
                  "GARFIELD_MAP_DIR=${PROJECT_SOURCE_DIR}/Examples")
garfield_add_test(Random.test SOURCE Random.test.cpp LABELS "quick;unit")
garfield_add_test(Multithreading.test SOURCE Multithreading.test.cpp
                  LABELS "quick;physics")
garfield_add_test(SemiconductorMedia.test SOURCE SemiconductorMedia.test.cpp
                  LABELS "quick;physics")
garfield_add_test(Vector.test SOURCE Vector.test.cpp LABELS "quick;unit")
garfield_add_test(Symmetry.test SOURCE Symmetry.test.cpp LABELS "quick;unit")
garfield_add_test(Exceptions.test SOURCE Exceptions.test.cpp
                  LABELS "quick;unit")
garfield_add_test(Numerics.test SOURCE Numerics.test.cpp LABELS "quick;unit")
garfield_add_test(SharedCells.test SOURCE SharedCells.test.cpp LABELS "quick;unit")
garfield_add_test(SharedDrift.test SOURCE SharedDrift.test.cpp LABELS "quick;unit")
garfield_add_test(MirrorLayout.test SOURCE MirrorLayout.test.cpp LABELS "quick;unit")
target_include_directories(MirrorLayout.test PRIVATE ${PROJECT_SOURCE_DIR}/Source)
garfield_add_test(MicroscopicBatch.test SOURCE MicroscopicBatch.test.cpp LABELS "quick;physics")
garfield_add_test(MicroscopicCascade.test SOURCE MicroscopicCascade.test.cpp LABELS "quick;physics"
                  ENVIRONMENT "GARFIELD_INSTALL=${_datadir};OMP_NUM_THREADS=4")
garfield_add_test(BridgeHitting.test SOURCE BridgeHitting.test.cpp LABELS "quick;unit")
garfield_add_test(StepSizeHint.test SOURCE StepSizeHint.test.cpp LABELS "quick;unit"
                  ENVIRONMENT "GARFIELD_MAP_DIR=${PROJECT_SOURCE_DIR}/Examples")
garfield_add_test(LinAlg.test SOURCE LinAlg.test.cpp LABELS "quick;unit")

garfield_add_test(AnalyticField.test SOURCE AnalyticField.test.cpp
                  LABELS "quick;physics")
garfield_add_test(Deexcitation.test SOURCE Deexcitation.test.cpp
                  LABELS "quick;physics"
                  ENVIRONMENT "GARFIELD_INSTALL=${_datadir}")
garfield_add_test(AvalancheMC.test SOURCE AvalancheMC.test.cpp
                  LABELS "quick;physics")
# Pins the mean gain and excess noise factor of a multiplication layer to
# the analytic values at a coarse and at a fine step, and the gain and
# noise of a strongly diffusing gas (about 20 s).
garfield_add_test(AvalancheMCGain.test SOURCE AvalancheMCGain.test.cpp
                  LABELS "quick;physics" TIMEOUT 300)
# The swarm parameters the microscopic tracking is compared with are the
# ones tabulated in the gas files that come with the examples.
garfield_add_test(AvalancheMicroscopic.test
                  SOURCE AvalancheMicroscopic.test.cpp
                  LABELS "quick;physics"
                  ENVIRONMENT
                  "GARFIELD_GASFILE_DIR=${PROJECT_SOURCE_DIR}/Examples/GasFile")
# The same comparison with the statistics it deserves: minutes, not seconds.
garfield_add_test(MicroscopicSwarm.test SOURCE MicroscopicSwarm.test.cpp
                  LABELS "nightly;physics" TIMEOUT 900
                  ENVIRONMENT
                  "GARFIELD_GASFILE_DIR=${PROJECT_SOURCE_DIR}/Examples/GasFile")
garfield_add_test(DriftLineRKF.test SOURCE DriftLineRKF.test.cpp
                  LABELS "quick;physics")
garfield_add_test(AvalancheGrid.test SOURCE AvalancheGrid.test.cpp
                  LABELS "quick;physics")
garfield_add_test(AvalancheGridSpaceCharge.test
                  SOURCE AvalancheGridSpaceCharge.test.cpp
                  LABELS "quick;physics")
garfield_add_test(FieldMap.test SOURCE FieldMap.test.cpp
                  LABELS "quick;physics")
# The importers are exercised on the field maps that come with the examples.
# The Elmer meshes among them are tens of megabytes; the extra timeout is for
# a CI runner with slow storage, not because the test is slow here.
garfield_add_test(FieldMapFormats.test SOURCE FieldMapFormats.test.cpp
                  LABELS "quick;physics" TIMEOUT 300
                  ENVIRONMENT
                  "GARFIELD_MAP_DIR=${PROJECT_SOURCE_DIR}/Examples")
garfield_add_test(Tcad.test SOURCE Tcad.test.cpp
                  LABELS "quick;physics"
                  ENVIRONMENT
                  "GARFIELD_MAP_DIR=${PROJECT_SOURCE_DIR}/Examples")
# The Elmer meshes of the examples are tens of megabytes; reading them is
# too slow for the per-push suite.
garfield_add_test(GasFile.test SOURCE GasFile.test.cpp
                  LABELS "quick;physics"
                  ENVIRONMENT
                  "GARFIELD_GASFILE_DIR=${PROJECT_SOURCE_DIR}/Examples/GasFile")
garfield_add_test(Penning.test SOURCE Penning.test.cpp
                  LABELS "quick;physics"
                  ENVIRONMENT
                  "GARFIELD_GASFILE_DIR=${PROJECT_SOURCE_DIR}/Examples/GasFile")
garfield_add_test(Magboltz.test SOURCE Magboltz.test.cpp
                  LABELS "quick;physics")
garfield_add_test(Geometry.test SOURCE Geometry.test.cpp
                  LABELS "quick;unit")
garfield_add_test(Grid.test SOURCE Grid.test.cpp LABELS "quick;unit")
garfield_add_test(InterfacePanels.test SOURCE InterfacePanels.test.cpp
                  LABELS "quick;unit")
garfield_add_test(NeBem2d.test SOURCE NeBem2d.test.cpp LABELS "quick;physics")
garfield_add_test(NeBem3d.test SOURCE NeBem3d.test.cpp
                  LABELS "quick;physics")
garfield_add_test(Poisson2d.test SOURCE Poisson2d.test.cpp
                  LABELS "quick;physics")
garfield_add_test(Poisson3d.test SOURCE Poisson3d.test.cpp
                  LABELS "quick;physics" TIMEOUT 180)
garfield_add_test(InducedCharge.test SOURCE InducedCharge.test.cpp
                  LABELS "quick;physics")
garfield_add_test(Noise.test SOURCE Noise.test.cpp LABELS "quick;unit"
                  TIMEOUT 120)
garfield_add_test(SignalProcessing.test SOURCE SignalProcessing.test.cpp
                  LABELS "quick;unit")
# Heed reads its cross-section tables at run time. Point it at the copy in
# the source tree, so that the test also works in a build that has not been
# installed (as in CI).
garfield_add_test(TrackHeed.test SOURCE TrackHeed.test.cpp
                  LABELS "quick;physics"
                  ENVIRONMENT
                  "HEED_DATABASE=${PROJECT_SOURCE_DIR}/Heed/heed++/database")
garfield_add_test(TrackSrim.test SOURCE TrackSrim.test.cpp
                  LABELS "quick;physics"
                  ENVIRONMENT
                  "GARFIELD_SRIM_DIR=${PROJECT_SOURCE_DIR}/Examples/Srim")
garfield_add_test(TrackTrim.test SOURCE TrackTrim.test.cpp
                  LABELS "quick;physics"
                  ENVIRONMENT
                  "GARFIELD_SRIM_DIR=${PROJECT_SOURCE_DIR}/Examples/Srim")
garfield_add_test(TrackBichsel.test SOURCE TrackBichsel.test.cpp
                  LABELS "quick;physics"
                  ENVIRONMENT "GARFIELD_INSTALL=${_datadir}")
garfield_add_test(SuperParticle.test SOURCE SuperParticle.test.cpp
                  LABELS "quick;physics")

# Not a compiled test: a scan of the headers for methods of a base class
# that a derived class has made unreachable. The two cases that prompted it
# were found by a user's code failing to compile, which is why the check is
# run rather than remembered. See check_overloads.py.
find_package(Python COMPONENTS Interpreter QUIET)
if(Python_Interpreter_FOUND)
  add_test(NAME Overloads.test
           COMMAND ${Python_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/check_overloads.py
                   ${PROJECT_SOURCE_DIR}/Include/Garfield)
  set_tests_properties(Overloads.test PROPERTIES LABELS "quick;unit"
                       TIMEOUT 60)
else()
  message(STATUS "Python not found; the overload check will not be run.")
endif()

if(GARFIELD_WITH_CUDA)
  add_test(NAME SharedDriftCuda.test COMMAND SharedDrift.test --cuda)
  set_tests_properties(SharedDriftCuda.test PROPERTIES LABELS "cuda;unit" TIMEOUT 60)
  garfield_add_test(MirrorPcg.test SOURCE MirrorPcg.test.cpp LABELS "cuda;unit"
                    ENVIRONMENT "GARFIELD_TILE_PCG=1" "GARFIELD_TILE_MG=1")
  target_include_directories(MirrorPcg.test PRIVATE ${PROJECT_SOURCE_DIR}/Source)
  # Not labelled "quick": needs a GPU, which the CI test job does not have.
  garfield_add_test(VectorCuda.test SOURCE VectorCuda.test.cu
                    LABELS "cuda;unit")
endif()
