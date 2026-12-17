# Copyright (C) 2023 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

# The bundled pybind11 and ADDITIONAL_CLEAN_FILES require CMake 3.15.
cmake_minimum_required(VERSION 3.15)

# CMake >= 3.19 gives warnings when these policies are not 'NEW'.
if(${CMAKE_VERSION} VERSION_GREATER_EQUAL "3.19")
  cmake_policy(SET CMP0074 NEW)
  cmake_policy(SET CMP0110 NEW)
endif()

# Set version number and project name.
set(DP3_VERSION 6.6.0) # Please keep in sync with the version in setup.py.
if(DP3_VERSION MATCHES "^([0-9]+)\\.([0-9]+)\\.([0-9]+)")
  set(DP3_VERSION_MAJOR "${CMAKE_MATCH_1}")
  set(DP3_VERSION_MINOR "${CMAKE_MATCH_2}")
  set(DP3_VERSION_PATCH "${CMAKE_MATCH_3}")
else()
  message(FATAL_ERROR "Failed to parse DP3_VERSION='${DP3_VERSION}'")
endif()

include(ExternalProject)
if(CMAKE_VERSION VERSION_GREATER_EQUAL "3.24")
  cmake_policy(SET CMP0135 "NEW")
endif()

# Get the latest abbreviated commit hash of the working branch
execute_process(
  COMMAND git describe --tags
  WORKING_DIRECTORY ${CMAKE_CURRENT_LIST_DIR}
  OUTPUT_VARIABLE DP3_GIT_HASH
  OUTPUT_STRIP_TRAILING_WHITESPACE)

option(METADATA_COMPRESSION_DEFAULT "Let Dp3 compress meta-data by default"
       TRUE)
if(METADATA_COMPRESSION_DEFAULT)
  add_definitions("-DMETADATA_COMPRESSION_DEFAULT=true")
else()
  add_definitions("-DMETADATA_COMPRESSION_DEFAULT=false")
endif()

option(BUILD_WITH_CUDA "Build with CUDA support" OFF)
if(BUILD_WITH_CUDA)
  project(
    DP3
    VERSION ${DP3_VERSION}
    LANGUAGES CUDA CXX)
  set(CUDA_PROPAGATE_HOST_FLAGS FALSE)
  add_definitions(-DHAVE_GPU_SUPPORT)
  find_package(CUDAToolkit REQUIRED COMPONENTS cupti)

  # Necessary to find the cuda.h file in iterativediagonalsolver as a result of resolving SolverFactory
  include_directories(${CUDAToolkit_INCLUDE_DIRS})
  include(CMake/FindCudawrappers.cmake)

else()
  project(
    DP3
    VERSION ${DP3_VERSION}
    LANGUAGES CXX)
endif()

include(CheckCXXCompilerFlag)
include(FetchContent)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release")
endif()

if(CMAKE_BUILD_TYPE STREQUAL "Debug")
  message(STATUS "Debug build selected: setting linking flag --no-undefined")
  string(APPEND CMAKE_SHARED_LINKER_FLAGS " -Wl,--no-undefined")
endif()

option(BUILD_TESTING "Include tests in the build" OFF)

set(CMAKE_MODULE_PATH ${CMAKE_SOURCE_DIR}/CMake)

# An investigation was done to determine if the --ffast-math
# compiler option was possible in DP3. The conclusion was that
# it was not advisable because there was a considerable
# difference in the handling of NaN. Learn the details at
# https://jira.skatelescope.org/browse/AST-1502.
add_compile_options(
  -Wall
  -Wnon-virtual-dtor
  -Wzero-as-null-pointer-constant
  -Wduplicated-branches
  -Wundef
  -Wvla
  -Wpointer-arith
  -Wextra
  -Wno-unused-parameter
  $<$<CXX_COMPILER_ID:GNU>:-Wno-psabi>)
if("${CMAKE_CXX_FLAGS}" MATCHES "-fsanitize=undefined")
  message(
    STATUS "Wduplicated-branches and undefined behavior sanitizer conflict.")
  add_compile_options(-Wno-duplicated-branches)
endif()

if(NOT CMAKE_BUILD_TYPE STREQUAL "Release")
  add_compile_options(-O3)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED YES)
set(CMAKE_CXX_EXTENSIONS OFF)
if("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
  # GCC 8.x requires linking with stdc++fs for the filesystem library
  # https://gcc.gnu.org/onlinedocs/gcc-9.1.0/libstdc++/manual/manual/status.html#status.iso.2017
  if(CMAKE_CXX_COMPILER_VERSION VERSION_LESS 8.0)
    message(
      FATAL_ERROR "The GCC version is too old, upgrade to GCC 8.0 or newer")
  elseif(CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9.0)
    link_libraries(stdc++fs)
  endif()
endif()
include_directories("${CMAKE_SOURCE_DIR}")

# Add CPack directory if user want to generate Debian packages
option(BUILD_PACKAGES "Build Debian packages" OFF)
if(BUILD_PACKAGES)
  add_subdirectory(CPack)
endif()

list(APPEND ExternalSubmoduleDirectories aocommon pybind11 schaapcommon predict)
foreach(ExternalSubmodule IN LISTS ExternalSubmoduleDirectories)
  if(NOT EXISTS ${CMAKE_SOURCE_DIR}/external/${ExternalSubmodule})
    message(
      FATAL_ERROR
        "The external submodule '${ExternalSubmodule}' is missing in the external/ subdirectory. "
        "This is likely the result of downloading a git tarball without submodules. "
        "This is not supported: git tarballs do not provide the required versioning "
        "information for the submodules. Please perform a git clone of this repository."
    )
  endif()
endforeach()

# === Load external packages ===

# DDECal dependencies.
# The screen fiter is unmaintained and hasn't been tested or used so far,
# so only enable it if the user explicitly tells it.
option(ENABLE_EXPERIMENTAL_SCREENFITTER
       "Enable the experimental screenfitter inside DDECal" OFF)
if(ENABLE_EXPERIMENTAL_SCREENFITTER)
  find_package(Armadillo QUIET)
  if(${ARMADILLO_FOUND})
    add_definitions(-DENABLE_SCREENFITTER)
    include_directories(${ARMADILLO_INCLUDE_DIRS})
    set(DDE_ARMADILLO_FILES
        ddecal/constraints/KLFitter.cc ddecal/constraints/PiercePoint.cc
        ddecal/constraints/ScreenConstraint.cc)
    message(STATUS "Armadillo found: including screenfitter inside DDECal")
  endif()
endif()

find_package(
  Casacore 3.9.0
  COMPONENTS casa ms tables
  REQUIRED)
include_directories(SYSTEM ${CASACORE_INCLUDE_DIR})

find_package(
  HDF5
  COMPONENTS CXX
  REQUIRED)
add_definitions(${HDF5_DEFINITIONS})
include_directories(${HDF5_INCLUDE_DIRS})

find_package(GSL 2.2 REQUIRED)
include_directories(SYSTEM ${GSL_INCLUDE_DIRS})

find_package(CFITSIO REQUIRED)
include_directories(${CFITSIO_INCLUDE_DIRS})

find_package(
  Python3
  COMPONENTS Interpreter Development
  REQUIRED)
find_package(Python3 COMPONENTS NumPy)

message(STATUS "Using python version ${Python3_VERSION}")
include_directories(${Python3_INCLUDE_DIRS})

if(BUILD_PACKAGES)
  set(PYTHON_INSTALL_DIR
      lib/python${Python3_VERSION_MAJOR}.${Python3_VERSION_MINOR}/dist-packages)
else()
  set(PYTHON_INSTALL_DIR
      lib/python${Python3_VERSION_MAJOR}.${Python3_VERSION_MINOR}/site-packages)
endif()

# Prevent accidentally finding old BoostConfig.cmake file from casapy
set(Boost_NO_BOOST_CMAKE ON)
set(BOOST_COMPONENTS "filesystem;program_options")
if(BUILD_TESTING)
  list(APPEND BOOST_COMPONENTS "unit_test_framework")
endif()
# The minimum Boost version is 1.73 since DP3 uses the Boost 'date_time'
# component, which has been header-only since Boost 1.73.
# Using "COMPONENTS date_time" should not be used anymore since it no longer
# works since Boost 1.89.
if(POLICY CMP0167) # Use BoostConfig.cmake instead of FindBoost.cmake.
  cmake_policy(SET CMP0167 NEW) # Using this policy avoids a warning.
endif()
find_package(Boost 1.73 REQUIRED COMPONENTS ${BOOST_COMPONENTS})
include_directories(SYSTEM ${Boost_INCLUDE_DIRS})

find_package(Threads REQUIRED)

# === Load astron packages ===

find_package(AOFlagger 3.1 REQUIRED)
include_directories(${AOFLAGGER_INCLUDE_DIR})

# We could use find_package(EveryBeam <version> REQUIRED), however conditions below
# make it somewhat more explicit
find_package(EveryBeam NO_MODULE)
if(${EVERYBEAM_FOUND})
  # When raising the required EveryBeam version, update EVERYBEAM_VERSION in
  # docker/ubuntu_*_base and docker/py_wheel_docker as well!
  if(${EVERYBEAM_VERSION} VERSION_LESS "0.9.2"
     OR ${EVERYBEAM_VERSION} VERSION_GREATER_EQUAL "0.10.0")
    message(
      FATAL_ERROR
        "DP3 needs EveryBeam version >= 0.9.2 and < 0.10.0 - but found version ${EVERYBEAM_VERSION}"
    )
  endif()
  include_directories(${EVERYBEAM_INCLUDE_DIR})
else(${EVERYBEAM_FOUND})
  message(
    FATAL_ERROR
      "DP3 requires EveryBeam, but EveryBeam was not found. "
      "Please install https://git.astron.nl/RD/EveryBeam and make sure that "
      "EveryBeam is added to the CMAKE_PREFIX_PATH")
endif(${EVERYBEAM_FOUND})

find_package(IDGAPI NO_MODULE QUIET)
if(IDGAPI_FOUND)
  # Throw error if IDG version < 0.8 or version not provided at all
  if((IDGAPI_VERSION VERSION_LESS "0.8") OR (NOT DEFINED IDGAPI_VERSION))
    message(
      FATAL_ERROR
        "IDGAPI was found, but DP3 requires IDGAPI to have version >= 0.8. "
        "Please compile IDG repository at a version >= 0.8")
  endif()
endif()
if(IDGAPI_LIBRARIES AND IDGAPI_INCLUDE_DIRS)
  include_directories(${IDGAPI_INCLUDE_DIRS})
  set(HAVE_IDG TRUE)
  add_definitions(-DHAVE_IDG)
  message(STATUS "Image domain gridder API libraries found.")
else(IDGAPI_LIBRARIES AND IDGAPI_INCLUDE_DIRS)
  set(IDGAPI_LIBRARIES "")
  message(
    WARNING
      "Image domain gridder API libraries NOT found. IDG prediction will not be available."
  )
endif(IDGAPI_LIBRARIES AND IDGAPI_INCLUDE_DIRS)

#Find libdirac using pkg-config.
set(LIBDIRAC_PREFIX
    ""
    CACHE FILEPATH "Path to libdirac install root")
if(NOT "${LIBDIRAC_PREFIX}" STREQUAL "")
  # Set pkg-config search path to install directory of libdirac.
  set(ENV{PKG_CONFIG_PATH} "${LIBDIRAC_PREFIX}/lib/pkgconfig")
endif()
find_package(PkgConfig)
if(PkgConfig_FOUND)
  pkg_search_module(LIBDIRAC libdirac 0.8.4...<0.8.6)
endif()

# If libdirac is found, use it.
if(LIBDIRAC_FOUND)
  message(STATUS "Found libdirac ${LIBDIRAC_VERSION} in ${LIBDIRAC_PREFIX}")
  include_directories(${LIBDIRAC_INCLUDE_DIRS})
  if(BUILD_WITH_CUDA)
    find_package(CUDA QUIET REQUIRED)
    find_package(NVML REQUIRED)
    message(STATUS "CUDA_LIBRARIES ............ = ${CUDA_LIBRARIES}")
    include_directories(${CUDA_INCLUDE_DIRS})
    # When using libdirac with CUDA support, enable a different preprocessor
    # def so as not to conflict with CPU only version of libdirac.
    add_definitions(-DHAVE_LIBDIRAC_CUDA)
    add_definitions(-DHAVE_CUDA)
    set(LIBDIRAC_LIBRARIES
        ${LIBDIRAC_LINK_LIBRARIES}
        ${CUDA_LIBRARIES}
        ${CUDA_CUBLAS_LIBRARIES}
        ${CUDA_CUFFT_LIBRARIES}
        ${CUDA_cusolver_LIBRARY}
        ${CUDA_cudadevrt_LIBRARY}
        ${NVML_LIB_PATH})
  else()
    add_definitions(-DHAVE_LIBDIRAC)
    set(LIBDIRAC_LIBRARIES ${LIBDIRAC_LINK_LIBRARIES})
  endif()
else()
  message(
    STATUS
      "Libdirac NOT found; LBFGS solve algorithm not available. Set LIBDIRAC_PREFIX to enable."
  )
  set(LIBDIRAC_LIBRARIES "")
endif()

# Find the WSClean library and include directory
find_library(WSCLEAN_LIBRARIES NAMES wsclean)
if(WSCLEAN_LIBRARIES)
  find_path(WSCLEAN_INCLUDE_DIRS NAMES wsclean/wsclean.h)
  if(NOT WSCLEAN_INCLUDE_DIRS)
    message(
      WARNING "Found WSClean library, but could NOT find the include directory."
    )
  endif()
else()
  message(
    WARNING
      "WSClean libary NOT found. The ImageStep step will not be available.")

  set(WSCLEAN_LIBRARIES "")
endif()
if(WSCLEAN_LIBRARIES AND WSCLEAN_INCLUDE_DIRS)
  # TODO: display and verify version info. Ideally ensure that WSClean is findable through pkg-config.
  message(STATUS "Found WSClean.")
  message(STATUS "  WSClean include dir: ${WSCLEAN_INCLUDE_DIRS}")
  message(STATUS "  WSClean lib: ${WSCLEAN_LIBRARIES}")

  include_directories(${WSCLEAN_INCLUDE_DIRS})

  set(HAVE_WSCLEAN TRUE)
  add_definitions(-DHAVE_WSCLEAN)
endif()

# === Load internal submodule packages. ===

# Update submodules as needed
find_package(Git QUIET)
if(GIT_FOUND AND EXISTS "${PROJECT_SOURCE_DIR}/.git")
  option(GIT_SUBMODULE "Update submodules during build" ON)
  if(GIT_SUBMODULE)
    message(STATUS "Syncing submodules")
    # Account for potential changes in git repo URL's
    execute_process(
      COMMAND ${GIT_EXECUTABLE} submodule sync --recursive
      WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
      RESULT_VARIABLE GIT_SUBMOD_RESULT)
    if(NOT GIT_SUBMOD_RESULT EQUAL "0")
      message(
        FATAL_ERROR
          "Syncing submodules did not succeed"
          "command '${GIT_EXECUTABLE} submodule sync --recursive' failed with exit code ${GIT_SUBMOD_RESULT}"
      )
    endif()
    message(STATUS "Updating submodules")
    execute_process(
      COMMAND ${GIT_EXECUTABLE} submodule update --init --recursive --checkout
              --depth 1
      WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
      RESULT_VARIABLE GIT_SUBMOD_RESULT)
    if(NOT GIT_SUBMOD_RESULT EQUAL "0")
      message(
        FATAL_ERROR
          "git submodule update --init failed with ${GIT_SUBMOD_RESULT}, please checkout submodules"
      )
    endif()
  endif()
endif()

# User may optionally set `TARGET_CPU` if `PORTABLE=OFF`
option(PORTABLE "Build portable binaries (with slightly decreased performance)"
       OFF)
include(external/aocommon/CMake/SetTargetCPU.cmake)

# Include XTensor libraries. DP3 must include FetchXTensor directly (not
# indirectly, e.g., via schaapcommon) since it uses 'add_compile_definitions'.
set(XTENSOR_LIBRARIES xtl xsimd xtensor xtensor-blas)
include(${CMAKE_SOURCE_DIR}/external/aocommon/CMake/FetchXTensor.cmake)

# Include aocommon.
include_directories(${CMAKE_SOURCE_DIR}/external/aocommon/include/)

# Include schaapcommon, which should happen after including XTensor.
set(SCHAAPCOMMON_MODULES facets h5parm ducc0 reordering threading)
add_subdirectory(${CMAKE_SOURCE_DIR}/external/schaapcommon)
include_directories(${CMAKE_SOURCE_DIR}/external/schaapcommon/include)
include_directories(${CMAKE_SOURCE_DIR}/external/schaapcommon/external)

option(USE_FAST_PREDICT "Use the FastPredict implementation" ON)

# Memory-reducing calibration aggregation for DDECal.
#
# This does NOT enable the feature; it only makes the code available in the
# binary. The feature itself is controlled per run by the `ddecal.aggregate`
# parset parameter, which defaults to false.
#
option(USE_CALIBRATION_AGGREGATION
       "Build the memory-reducing DDECal calibration aggregation" OFF)
if(USE_CALIBRATION_AGGREGATION)
  include(SkaSdpFuncCalibration)
  add_definitions(-DHAVE_CALIBRATION_AGGREGATION)
endif()

# Include FastPredict
if(USE_FAST_PREDICT)
  add_definitions(-DUSE_FAST_PREDICT)

  set(PREDICT_PORTABLE ${PORTABLE})
  # Build FastPredict with GPU support when BUILD_WITH_CUDA is set.
  set(PREDICT_BUILD_GPU ${BUILD_WITH_CUDA})
  add_subdirectory(${CMAKE_SOURCE_DIR}/external/predict)
  include_directories(${CMAKE_SOURCE_DIR}/external/predict/include)
endif()

# Include pybind11
set(PYTHON_EXECUTABLE ${Python3_EXECUTABLE})
add_subdirectory(${CMAKE_SOURCE_DIR}/external/pybind11)
include_directories(${pybind11_INCLUDE_DIR})

# Add cmake information to headers
configure_file(base/Version.h.in base/Version.h)
include_directories(${CMAKE_CURRENT_BINARY_DIR})

# The following section will set the "rpath" correctly, so that
# LD_LIBRARY_PATH doesn't have to be set.

# Include GNUInstallDirs for CMAKE_INSTALL_FULL_LIBDIR
include(GNUInstallDirs)
# Use, i.e. don't skip the full RPATH for the build tree.
set(CMAKE_SKIP_BUILD_RPATH FALSE)
# When building, don't use the install RPATH already
# (but later on when installing).
set(CMAKE_BUILD_WITH_INSTALL_RPATH FALSE)
# Add the automatically determined parts of the RPATH
# which point to directories outside the build tree to the install RPATH.
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
# The RPATH to be used when installing, but only if it's not a system directory.
list(FIND CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES
     "${CMAKE_INSTALL_FULL_LIBDIR}" isSystemDir)
if("${isSystemDir}" STREQUAL "-1")
  set(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_FULL_LIBDIR}")
endif("${isSystemDir}" STREQUAL "-1")

# 'Common' files are included in all executables and libraries.
add_library(
  Common OBJECT
  common/ClusterDesc.cc
  common/DataConvert.cc
  common/Fields.cc
  common/Memory.cc
  common/NodeDesc.cc
  common/NpzWriter.cc
  common/ParameterRecord.cc
  common/ParameterSet.cc
  common/ParameterSetImpl.cc
  common/ParameterValue.cc
  common/PrettyUnits.cc
  common/ProximityClustering.cc
  common/SolutionTableCache.cc
  common/StringTools.cc
  common/TypeNames.cc
  common/VdsDesc.cc
  common/VdsMaker.cc
  common/VdsPartDesc.cc)
target_link_libraries(Common PRIVATE xtensor)

add_library(
  DDECal OBJECT
  steps/BdaDdeCal.cc
  steps/DdeCalBase.cc
  steps/DdeCal.cc
  ddecal/InitialSolutions.cc
  $<$<BOOL:${USE_CALIBRATION_AGGREGATION}>:ddecal/gain_solvers/AggregateSolveData.cc>
  ddecal/Settings.cc
  ddecal/SolutionResampler.cc
  ddecal/SolutionWriter.cc
  ddecal/SolverFactory.cc
  ddecal/constraints/AntennaIntervalConstraint.cc
  ddecal/constraints/Constraint.cc
  ddecal/constraints/FaradayConstraint.cc
  ddecal/constraints/PolarizationLeakageConstraint.cc
  ddecal/constraints/RotationAndDiagonalConstraint.cc
  ddecal/constraints/RotationConstraint.cc
  ddecal/constraints/SmoothnessConstraint.cc
  ddecal/constraints/TecConstraint.cc
  ddecal/constraints/TecOffsetDelayConstraint.cc
  ddecal/constraints/TecOffsetDelayFitting.cc
  ddecal/gain_solvers/BdaSolverBuffer.cc
  ddecal/gain_solvers/DiagonalAntennaSolver.cc
  ddecal/gain_solvers/DiagonalLowRankSolver.cc
  ddecal/gain_solvers/DiagonalSolver.cc
  ddecal/gain_solvers/FullJonesSolver.cc
  ddecal/gain_solvers/HybridSolver.cc
  ddecal/gain_solvers/IterativeDiagonalSolver.cc
  ddecal/gain_solvers/IterativeFullJonesSolver.cc
  ddecal/gain_solvers/IterativeScalarSolver.cc
  $<$<BOOL:${LIBDIRAC_FOUND}>:ddecal/gain_solvers/LBFGSSolver.cc>
  ddecal/gain_solvers/ScalarSolver.cc
  ddecal/gain_solvers/SolveData.cc
  ddecal/gain_solvers/SolverBase.cc
  ddecal/gain_solvers/SolverTools.cc
  ddecal/linear_solvers/LLSSolver.cc
  ${DDE_ARMADILLO_FILES})
target_link_libraries(DDECal xsimd xtensor xtensor-blas
                      $<$<BOOL:${USE_FAST_PREDICT}>:predict>)

if(USE_CALIBRATION_AGGREGATION)
  target_link_libraries(DDECal ska_sdp_func)
endif()

if(BUILD_WITH_CUDA)
  target_link_libraries(DDECal cudawrappers::cu)
  target_include_directories(DDECal PRIVATE ${CUDAToolkit_CUPTI_INCLUDE_DIR})
  target_link_libraries(DDECal CUDA::cupti)
  # The cudasolvers library is built as static for two reasons
  # 1) if built as an object the kernel simbol is not exported propery by
  # the cuda ecosystem
  # 2) if built as a shared library the dependencies of DDECal are missing
  # when DP3 is built in debug mode
  add_library(
    CudaSolvers STATIC ddecal/gain_solvers/IterativeDiagonalSolverCuda.cc
                       ddecal/gain_solvers/kernels/IterativeDiagonal.cu)

  target_compile_options(
    CudaSolvers
    PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:
            --use_fast_math
            -Xcompiler
            -fPIC
            -shared
            -dc
            >)

  target_link_libraries(CudaSolvers PUBLIC cudawrappers::cu cudawrappers::nvtx
                                           CUDA::cudart_static xsimd xtensor)
  set_target_properties(
    CudaSolvers
    PROPERTIES CUDA_RESOLVE_DEVICE_SYMBOLS ON
               CUDA_SEPARABLE_COMPILATION ON
               POSITION_INDEPENDENT_CODE ON
               RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}/build")

  install(TARGETS CudaSolvers)
endif()

# 'Base' files and steps are only included in DP3.
add_library(
  DP3_OBJ OBJECT
  antennaflagger/Flagger.cc
  base/Apply.cc
  base/BaselineSelection.cc
  base/BdaBuffer.cc
  base/CalType.cc
  base/DPBuffer.cc
  base/DPInfo.cc
  base/DP3.cc
  base/EstimateMixed.cc
  $<$<BOOL:${LIBDIRAC_FOUND}>:base/EstimateMixedLBFGS.cc>
  base/FlagCounter.cc
  base/GainCalAlgorithm.cc
  base/GaussianSource.cc
  base/MS.cc
  base/PhaseFitter.cc
  base/PointSource.cc
  base/ProgressMeter.cc
  base/Simulate.cc
  base/Simulator.cc
  base/SubtableWriter.cc
  base/ComponentInfo.cc
  base/Stokes.cc
  base/SubtractMixed.cc
  base/Telescope.cc
  base/UVWCalculator.cc
  sky_model/Patch.cc
  sky_model/PatchInfo.cc
  sky_model/ReadSkyModel.cc
  sky_model/SkyModel.cc
  sky_model/SkyModelFunctions.cc
  sky_model/SkyModelSelection.cc
  sky_model/Source.cc
  sky_model/SourceInfo.cc
  pythondp3/PyStep.cc
  steps/AartfaacReader.cc
  steps/AntennaFlagger.cc
  steps/AOFlaggerStep.cc
  steps/ApplyBeam.cc
  steps/ApplyCal.cc
  steps/Averager.cc
  steps/BDAAverager.cc
  steps/BdaExpander.cc
  steps/BdaGroupPredict.cc
  $<$<BOOL:${HAVE_WSCLEAN}>:steps/ImageStep.cc>
  steps/Clipper.cc
  steps/Combine.cc
  steps/Counter.cc
  steps/CrossHandPhaseCal.cc
  steps/Demixer.cc
  steps/DummyStep.cc
  steps/DynSpec.cc
  $<$<BOOL:${USE_FAST_PREDICT}>:steps/FastPredict.cc>
  $<$<AND:$<BOOL:${USE_FAST_PREDICT}>,$<BOOL:${BUILD_WITH_CUDA}>>:common/FastPredictBatcher.cc>
  steps/Filter.cc
  steps/FlagTransfer.cc
  steps/GainCal.cc
  steps/H5ParmPredict.cc
  steps/IDGImager.cc
  steps/IDGPredict.cc
  steps/InputStep.cc
  steps/Interpolate.cc
  steps/MadFlagger.cc
  steps/MSBDAReader.cc
  steps/MSBDAWriter.cc
  steps/MsColumnReader.cc
  steps/MsReader.cc
  steps/MSUpdater.cc
  steps/MSWriter.cc
  steps/WSCleanWriter.cc
  steps/MultiMsReader.cc
  steps/MultiResultStep.cc
  steps/NullStokes.cc
  steps/OneApplyCal.cc
  steps/OnePredict.cc
  steps/ParallacticAngleCorrection.cc
  steps/PhaseShift.cc
  steps/Predict.cc
  steps/PreFlagger.cc
  steps/ResultStep.cc
  $<$<BOOL:${LIBDIRAC_FOUND}>:steps/SagecalPredict.cc>
  steps/ScaleData.cc
  steps/SetBeam.cc
  steps/Split.cc
  steps/StationAdder.cc
  steps/Step.cc
  steps/SVPInput.cc
  steps/Transfer.cc
  steps/Upsample.cc
  steps/UVWFlagger.cc
  steps/WGridderPredict.cc)
target_link_libraries(DP3_OBJ PRIVATE xsimd xtensor xtensor-blas
                                      $<$<BOOL:${USE_FAST_PREDICT}>:predict>)

if(BUILD_WITH_CUDA)
  # base/DP3.cc includes steps/BdaDdeCal.h, which pulls in cudawrappers/cu.hpp
  # when HAVE_GPU_SUPPORT is set. When USE_FAST_PREDICT is OFF the predict
  # target that propagated cudawrappers is not linked, so add it directly.
  target_link_libraries(DP3_OBJ PRIVATE cudawrappers::cu)
endif()

add_library(
  ParmDB OBJECT
  parmdb/Axis.cc
  parmdb/AxisMapping.cc
  parmdb/Box.cc
  parmdb/Grid.cc
  parmdb/Parm.cc
  parmdb/ParmCache.cc
  parmdb/ParmDB.cc
  parmdb/ParmDBCasa.cc
  parmdb/ParmDBLocker.cc
  parmdb/ParmDBMeta.cc
  parmdb/ParmFacade.cc
  parmdb/ParmFacadeLocal.cc
  parmdb/ParmFacadeRep.cc
  parmdb/ParmSet.cc
  parmdb/ParmValue.cc)

# dp3_testdyndp3 requires using position independent code.
set_property(TARGET Common DDECal DP3_OBJ ParmDB
             PROPERTY POSITION_INDEPENDENT_CODE ON)

set(DP3_LIBRARIES
    ${AOFLAGGER_LIB}
    ${ARMADILLO_LIBRARIES}
    ${CASACORE_LIBRARIES}
    ${CFITSIO_LIBRARY}
    ${GSL_LIBRARY}
    ${EVERYBEAM_LIB}
    GSL::gsl
    GSL::gslcblas
    ${HDF5_LIBRARIES}
    ${IDGAPI_LIBRARIES}
    ${LIBDIRAC_LIBRARIES}
    ${WSCLEAN_LIBRARIES}
    ${Python3_LIBRARIES}
    schaapcommon
    schaapthreading
    Threads::Threads
    pybind11::pybind11
    ${Boost_LIBRARIES})

if(USE_CALIBRATION_AGGREGATION)
  list(APPEND DP3_LIBRARIES ska_sdp_func)
endif()

if(BUILD_WITH_CUDA)
  list(APPEND DP3_LIBRARIES CudaSolvers)
endif()

# Perform the BLAS check from aocommon
option(CHECK_BLAS "Perform validity checks on the BLAS library" On)
if(CHECK_BLAS)
  include("${CMAKE_SOURCE_DIR}/external/aocommon/CMake/CheckBLAS.cmake")
  check_blas(LIBRARIES ${DP3_LIBRARIES})
endif()

add_library(Aocommon INTERFACE)
target_include_directories(
  Aocommon INTERFACE "${CMAKE_SOURCE_DIR}/external/aocommon/include/")
add_library(Casacore INTERFACE)
target_include_directories(Casacore INTERFACE ${CASACORE_INCLUDE_DIR})
target_link_libraries(Casacore INTERFACE ${CASACORE_LIBRARIES})

add_library(LIBDP3 SHARED)
target_link_libraries(
  LIBDP3
  PUBLIC Common DDECal DP3_OBJ ParmDB
  # The public headers of LIBDP3 include casacore and aocommon headers
  # These targets should therefore be linked as INTERFACE
  INTERFACE Casacore Aocommon
  PRIVATE ${DP3_LIBRARIES})
set_target_properties(LIBDP3 PROPERTIES LIBRARY_OUTPUT_NAME "DP3")
install(TARGETS LIBDP3)

if(NOT CMAKE_SYSTEM_NAME STREQUAL "Darwin")
  add_subdirectory(pythondp3)
endif()

set(SOURCEDB_LIBRARIES Common ParmDB ${CASACORE_LIBRARIES} ${Boost_LIBRARIES})

add_executable(DP3 base/Main.cc)
target_link_libraries(
  DP3
  LIBDP3
  ${HDF5_LIBRARIES}
  ${Boost_LIBRARIES}
  ${AOFLAGGER_LIB}
  ${EVERYBEAM_LIB}
  ${IDGAPI_LIBRARIES}
  ${WSCLEAN_LIBRARIES})

add_executable(msoverview base/msoverview.cc base/MS.cc)
target_link_libraries(msoverview ${CASACORE_LIBRARIES} ${Boost_LIBRARIES})

install(TARGETS DP3 msoverview DESTINATION bin)

# Install a script that warns users that DP3 is the new name of the executable
install(
  PROGRAMS scripts/DPPP-deprecation.sh
  DESTINATION bin
  RENAME DPPP)

add_subdirectory(docs)

option(ENABLE_TRACY_PROFILING "Enables compilation with the Tracy profiler" OFF)
if(ENABLE_TRACY_PROFILING)

  option(TRACY_STATIC "" OFF)
  option(TRACY_ENABLE "" ON)
  option(TRACY_ON_DEMAND "" ON)

  FetchContent_Declare(
    tracy
    GIT_REPOSITORY https://github.com/wolfpld/tracy.git
    GIT_TAG v0.14.1
    GIT_SHALLOW TRUE
    GIT_PROGRESS TRUE)

  FetchContent_MakeAvailable(tracy)
  target_link_libraries(DP3_OBJ PUBLIC TracyClient)

  target_compile_definitions(DP3_OBJ PUBLIC ENABLE_TRACY_PROFILING)
  target_compile_definitions(DDECal PUBLIC ENABLE_TRACY_PROFILING)
  target_link_libraries(DDECal TracyClient)

  # BdaDdeCal.h includes tracy/TracyCUDA.hpp, which includes cupti.h
  if(BUILD_WITH_CUDA)
    target_include_directories(DP3_OBJ PRIVATE ${CUDAToolkit_CUPTI_INCLUDE_DIR})
  endif()
endif(ENABLE_TRACY_PROFILING)

if(BUILD_TESTING)
  include(CTest)

  set(TEST_FILENAMES
      aartfaac/test/unit/tAntennaConfig.cc
      aartfaac/test/unit/tFile.cc
      antennaflagger/test/unit/tFlagger.cc
      base/test/runtests.cc
      base/test/unit/tBaselineSelection.cc
      base/test/unit/tBdaBuffer.cc
      base/test/unit/tDP3.cc
      base/test/unit/tDPBuffer.cc
      base/test/unit/tDPInfo.cc
      base/test/unit/tMirror.cc
      base/test/unit/tMs.cc
      base/test/unit/tPredictModel.cc
      base/test/unit/tRcuMode.cc
      base/test/unit/tSimulate.cc
      base/test/unit/tSimulator.cc
      base/test/unit/tSubtableWriter.cc
      base/test/unit/tTelescope.cc
      base/test/unit/tUvwCalculator.cc
      common/test/unit/fixtures/fSkyModel.cc
      common/test/unit/tBaselineUtils.cc
      common/test/unit/tFields.cc
      common/test/unit/tMedian.cc
      common/test/unit/tMemory.cc
      common/test/unit/tNpzWriter.cc
      common/test/unit/tPhaseLineFitter.cc
      common/test/unit/tProximityClustering.cc
      common/test/unit/tStringTools.cc
      common/test/unit/tTimer.cc
      common/test/unit/tValuePerStationParsing.cc
      ddecal/test/unit/SolverTester.cc
      $<$<BOOL:${USE_CALIBRATION_AGGREGATION}>:ddecal/test/unit/tAggregateSolveData.cc>
      ddecal/test/unit/tAntennaConstraint.cc
      ddecal/test/unit/tAntennaIntervalConstraint.cc
      ddecal/test/unit/tBdaSolverBuffer.cc
      ddecal/test/unit/tDiagonalLowRankSolver.cc
      ddecal/test/unit/tFaradayConstraint.cc
      $<$<BOOL:${LIBDIRAC_FOUND}>:ddecal/test/unit/tLBFGSSolver.cc>
      ddecal/test/unit/tLinearSolvers.cc
      ddecal/test/unit/tLLSSolver.cc
      ddecal/test/unit/tPolarizationLeakageConstraint.cc
      ddecal/test/unit/tRotationConstraint.cc
      ddecal/test/unit/tRotationAndDiagonalConstraint.cc
      ddecal/test/unit/tSmoothnessConstraint.cc
      ddecal/test/unit/tSettings.cc
      ddecal/test/unit/tSolutionResampler.cc
      ddecal/test/unit/tSolveData.cc
      ddecal/test/unit/tSolverBaseMatrix.cc
      ddecal/test/unit/tSolverFactory.cc
      ddecal/test/unit/tSolvers.cc
      ddecal/test/unit/tSolverTools.cc
      ddecal/test/unit/tSolutionWriter.cc
      ddecal/test/unit/tTecConstraint.cc
      ddecal/test/unit/tTecOffsetDelayFitting.cc
      sky_model/test/unit/tReadSkyModel.cc
      sky_model/test/unit/tSkyModelSelection.cc
      sky_model/test/unit/tSkyModelFunctions.cc
      steps/test/unit/mock/MockInput.cc
      steps/test/unit/mock/MockStep.cc
      steps/test/unit/mock/MockTelescope.cc
      steps/test/unit/mock/ThrowStep.cc
      steps/test/unit/tAntennaFlagger.cc
      steps/test/unit/tAOFlaggerStep.cc
      steps/test/unit/tApplyBeam.cc
      steps/test/unit/tApplyCal.cc
      steps/test/unit/tApplyCalH5.cc
      steps/test/unit/tAverager.cc
      steps/test/unit/tBDAAverager.cc
      steps/test/unit/tBdaDdeCal.cc
      steps/test/unit/tBdaExpander.cc
      steps/test/unit/tBdaGroupPredict.cc
      steps/test/unit/tBDAResultStep.cc
      $<$<BOOL:${HAVE_WSCLEAN}>:steps/test/unit/tImageStep.cc>
      steps/test/unit/tClipper.cc
      steps/test/unit/tCounter.cc
      steps/test/unit/tDDECal.cc
      steps/test/unit/tDemixer.cc
      steps/test/unit/tDummyStep.cc
      steps/test/unit/tDynSpec.cc
      steps/test/unit/tFastPredict.cc
      steps/test/unit/tFilter.cc
      steps/test/unit/tFlagTransfer.cc
      steps/test/unit/tGainCal.cc
      steps/test/unit/tH5ParmPredict.cc
      steps/test/unit/tIDGImager.cc
      $<$<BOOL:${HAVE_IDG}>:steps/test/unit/tIDGPredict.cc>
      steps/test/unit/tInputStep.cc
      steps/test/unit/tInterpolate.cc
      steps/test/unit/tMadFlagger.cc
      steps/test/unit/tMSBDAReader.cc
      steps/test/unit/tMSBDAWriter.cc
      steps/test/unit/tMsColumnReader.cc
      steps/test/unit/tMSReader.cc
      steps/test/unit/tMSUpdater.cc
      steps/test/unit/tMSWriter.cc
      steps/test/unit/tNullStokes.cc
      steps/test/unit/tOneApplyCal.cc
      steps/test/unit/tOneApplyCalBDA.cc
      steps/test/unit/tOnePredict.cc
      steps/test/unit/tPhaseShift.cc
      steps/test/unit/tPreFlagger.cc
      steps/test/unit/tPredictComparison.cc
      steps/test/unit/tPSet.cc
      steps/test/unit/tScaleData.cc
      steps/test/unit/tScaleDataBDA.cc
      steps/test/unit/tSplit.cc
      steps/test/unit/tStationAdder.cc
      steps/test/unit/tStep.cc
      steps/test/unit/tStepCommon.cc
      steps/test/unit/tTransfer.cc
      steps/test/unit/tUpsample.cc
      steps/test/unit/tUVWFlagger.cc
      steps/test/unit/tWGridderPredict.cc)
  if(${Python3_NumPy_FOUND})
    list(APPEND TEST_FILENAMES "pythondp3/test/unit/tPyStep.cc")
  else(${Python3_NumPy_FOUND})
    message(
      WARNING "NumPy not found on machine, tPyStep test is excluded from tests."
    )
  endif()

  # Add boost dynamic link flag for all test files.
  # https://www.boost.org/doc/libs/1_66_0/libs/test/doc/html/boost_test/usage_variants.html
  # Without this flag, linking is incorrect and boost performs duplicate
  # delete() calls after running all tests, in the cleanup phase.
  set_source_files_properties(
    ${TEST_FILENAMES} PROPERTIES COMPILE_DEFINITIONS "BOOST_TEST_DYN_LINK")

  set(DP3_RESOURCE_DIR ${CMAKE_SOURCE_DIR}/resources)
  set(EXTRACT_CMD ${CMAKE_COMMAND} -E tar xzf)

  ExternalProject_Add(
    mwa_test_ms
    URL https://support.astron.nl/software/ci_data/EveryBeam/MWA-single-timeslot.tar.bz2
    URL_HASH
      SHA256=39cb9f656582c97f403883e1befe50745d8a86c4ce4dfee55d087f437a46e5dc
    SOURCE_DIR ${CMAKE_BINARY_DIR}/test_data/MWA-single-timeslot.ms
    CONFIGURE_COMMAND ""
    BUILD_COMMAND ""
    INSTALL_COMMAND "")

  add_custom_target(
    extract_test_resources
    COMMAND ${EXTRACT_CMD} ${DP3_RESOURCE_DIR}/tApplyCal_tmp.parmdb.tgz
    COMMAND ${EXTRACT_CMD} ${DP3_RESOURCE_DIR}/tDDECal.in_MS.tgz
    COMMAND ${EXTRACT_CMD} ${DP3_RESOURCE_DIR}/tIDGPredict.sources.tgz
    COMMAND ${EXTRACT_CMD} ${DP3_RESOURCE_DIR}/tNDPPP-generic.MS.tgz
    COMMAND ${EXTRACT_CMD} ${DP3_RESOURCE_DIR}/tNDPPP.in_MS.tgz
    COMMAND ${EXTRACT_CMD} ${DP3_RESOURCE_DIR}/tOSKAR.in_MS.tgz)

  # Removes the extracted resources. When a resource is updated the version
  # in the build directory is stale and needs updating. Adding the generated
  # resources to the clean target makes it possible to remove them with
  # `ninja clean`.
  # The command needs a ;-list so use a helper variable to improve readability.
  set(extract_test_resources_directories
      ${CMAKE_BINARY_DIR}/sources-model.fits
      ${CMAKE_BINARY_DIR}/sources.reg
      ${CMAKE_BINARY_DIR}/tApplyCal_tmp.parmdb
      ${CMAKE_BINARY_DIR}/tDDECal.MS
      ${CMAKE_BINARY_DIR}/tNDPPP-generic.MS
      ${CMAKE_BINARY_DIR}/tNDPPP_tmp.MS
      ${CMAKE_BINARY_DIR}/tOSKAR.in_MS)
  set_target_properties(
    extract_test_resources PROPERTIES ADDITIONAL_CLEAN_FILES
                                      "${extract_test_resources_directories}")

  add_test(NAME extract_resources
           COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target
                   extract_test_resources)
  set_tests_properties(extract_resources PROPERTIES FIXTURES_SETUP
                                                    extract_resources)

  configure_file(common/test/test_config.h.in common/test/test_config.h)

  add_executable(unittests ${TEST_FILENAMES})
  target_include_directories(
    unittests
    PRIVATE "${CMAKE_SOURCE_DIR};${CMAKE_CURRENT_BINARY_DIR}/common/test")
  if(BUILD_WITH_CUDA)
    set_target_properties(unittests PROPERTIES CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  endif()
  target_link_libraries(unittests LIBDP3 ${DP3_LIBRARIES} xtensor xtensor-blas)

  # Automatically (re)build the unit tests on every ctest run.
  add_test(buildunittests ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target
           unittests)
  set_tests_properties(buildunittests PROPERTIES FIXTURES_SETUP unittests)

  # unittests.sh adjusts the PYTHONPATH to make tPyStep working.
  configure_file(scripts/unittests.sh.in unittests.sh)
  add_test(NAME unittests COMMAND unittests.sh -t !@slow -f JUNIT -k
                                  unittests.xml --catch_system_error=yes)
  set_tests_properties(
    unittests PROPERTIES LABELS unit FIXTURES_REQUIRED
                         "unittests;extract_resources" COST 1)

  # Long running tests are labeled 'slow' and use a separate add_test call, so
  # ctest can run them in parallel. Unfortunately there is no easy means of
  # retreiving a list of all slow tests.
  set(SLOW_TESTS
      solvers/scalar
      solvers/scalar_normaleq
      solvers/diagonal
      solvers/diagonal_low_rank_solver
      solvers/diagonal_low_rank_full_step_solver
      solvers/full_jones
      solvers/iterative_scalar
      solvers/iterative_scalar_dd_intervals
      solvers/iterative_uni_scalar_dd_intervals
      solvers/iterative_duo_scalar_dd_intervals
      solvers/iterative_diagonal
      solvers/iterative_diagonal_dd_intervals
      solvers/iterative_duo_diagonal_dd_intervals
      solvers/iterative_full_jones
      solvers/iterative_full_jones_dd_intervals
      solvers/hybrid
      solvers/polarization_leakage
      solvers/min_iterations)

  if(HAVE_IDG)
    list(APPEND SLOW_TESTS idgpredict/process idgpredict/process_beam)
  endif()

  # The lbfgs tests are disabled for now, because they appear to give
  # unstable results
  #if(LIBDIRAC_FOUND AND NOT HAVE_CUDA)
  #  list(
  #    APPEND
  #    SLOW_TESTS
  #    lbfgs_solver/scalar
  #    lbfgs_solver/diagonal
  #    lbfgs_solver/full_jones
  #    lbfgs_solver/bounded_scalar
  #    lbfgs_solver/bounded_diagonal
  #    lbfgs_solver/bounded_full_jones)
  #endif()

  foreach(TEST ${SLOW_TESTS})
    string(REPLACE "/" "_" XMLNAME ${TEST})
    set(XMLNAME "unittest_${XMLNAME}.xml")
    add_test(NAME ${TEST} COMMAND unittests -t ${TEST} -f JUNIT -k ${XMLNAME}
                                  --catch_system_error=yes)
    set_tests_properties(
      ${TEST} PROPERTIES LABELS "unit;slow" FIXTURES_REQUIRED
                         "unittests;extract_resources")
    if(${TEST} MATCHES solvers)
      # The COST indicators are merely very rough indicators of the relative run
      # times, where one COST unit (originally) represents 10 seconds of run time.
      # On the gitlab runners on CI, these times may vary a lot between runs.
      # Using 4 PROCESSORS corresponds to the SolverTester constructor.
      set_tests_properties(${TEST} PROPERTIES COST 10 PROCESSORS 4)
    endif()
  endforeach()

  # Adds python tests using a separate ctest test for each python test.
  # The python tests should thus support parallel runs, e.g., each test function
  # should use its own directory.
  # Arguments:
  # ONE_CTEST_PER_SUBTEST:
  #   If enabled, collect a list of sub-tests for each python test file and
  #   create a ctest test for each sub-test. This settings allows running more
  #   tests in parallel at the cost of extra CMake processing time.
  #   If disabled (default), create a ctest test for each python test file, which
  #   runs all sub-tests in that file. This setting speeds up CMake processing.
  #
  # Notes:
  # - The collection of python-based integration tests can be invoked with
  #   ctest -L python -L integration
  # - The tPredict.py docstring describes how the tests can be invoked stand-alone.
  function(add_python_tests)
    cmake_parse_arguments(ARG "ONE_CTEST_PER_SUBTEST" "" "" ${ARGN})

    if(BUILD_WITH_CUDA AND USE_FAST_PREDICT)
      set(HAVE_GPU_PREDICTION True)
    else()
      set(HAVE_GPU_PREDICTION False)
    endif()
    configure_file(${CMAKE_SOURCE_DIR}/scripts/test/testconfig.py.in
                   testconfig.py)
    configure_file(${CMAKE_SOURCE_DIR}/scripts/test/utils.py utils.py COPYONLY)

    # The 'source' symbolic link simplifies running the tests manually inside
    # ${CMAKE_CURRENT_BINARY_DIR}: It allows using 'source/tApplyBeam.sh' instead
    # of '../../../../DP3/steps/test/integration/tApplyBeam.sh. (Using 'RESULT',
    # fatal errors won't occur on systems without symlink support.)
    file(
      CREATE_LINK ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR}/source
      RESULT DUMMY_RESULT
      SYMBOLIC)

    set(LABELS "python")
    if(${CMAKE_CURRENT_SOURCE_DIR} MATCHES "test/unit")
      string(APPEND LABELS ";unit")
    elseif(${CMAKE_CURRENT_SOURCE_DIR} MATCHES "test/integration")
      string(APPEND LABELS ";integration")
    endif()

    foreach(TEST ${ARG_UNPARSED_ARGUMENTS})
      if(ARG_ONE_CTEST_PER_SUBTEST)
        # Extract a list of sub-tests using "pytest --co -q".
        # The last two output lines are an empty line followed by
        # "no tests ran in 0.18s" -> Strip those using "head -n -2".
        execute_process(
          COMMAND python3 -m pytest --collect-only -q
                  ${CMAKE_CURRENT_SOURCE_DIR}/${TEST}.py
          COMMAND head -n -2
          WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR} RESULTS_VARIABLE
                            LIST_RESULTS
          OUTPUT_VARIABLE LIST_OUTPUT)
        foreach(LIST_RESULT ${LIST_RESULTS})
          if(LIST_RESULT)
            message(
              FATAL_ERROR
                "Could not determine pytest functions in ${TEST}. Result: ${LIST_RESULT} Output:\n${LIST_OUTPUT}"
            )
          endif()
        endforeach()

        # LIST_OUTPUT has one test name at each line.
        # Convert newlines into CMake list separators (";").
        string(REPLACE "\n" ";" PYTESTS ${LIST_OUTPUT})

        foreach(PYTEST ${PYTESTS})
          # PYTEST is of the form: tDDECal.py::test[1-0-complexgain]
          # Recent pytest versions also add the path before tDDECal.py.
          # Remove everything up to and including "::".
          string(REGEX REPLACE ".*${TEST}.py::" "" PYTEST ${PYTEST})
          add_test(
            NAME ${TEST}::${PYTEST}
            # Without the explicit --rootdir argument, pytest uses
            # ${CMAKE_SOURCE_DIR} as root directory. pytest >= 8.0 then tries
            # loading ${CMAKE_SOURCE_DIR}/pythondp3/__init__.py and fails,
            # since it only works in the the pseudo install directory created
            # by pythondp3/CMakeLists.txt.
            COMMAND
              python3 -m pytest --exitfirst -v -k ${PYTEST}
              --junitxml=${CMAKE_BINARY_DIR}/pytest_${TEST}_${PYTEST}.xml
              --rootdir=${CMAKE_CURRENT_SOURCE_DIR}
              ${CMAKE_CURRENT_SOURCE_DIR}/${TEST}.py)
          set_tests_properties(${TEST}::${PYTEST} PROPERTIES LABELS "${LABELS}")
        endforeach()
      else()
        # Create one ctest for all sub-tests in a python test file.
        add_test(
          NAME ${TEST}
          # The comment in add_test above explains why --rootdir is needed.
          COMMAND
            python3 -m pytest --exitfirst -v
            --junitxml=${CMAKE_BINARY_DIR}/pytest_${TEST}.xml
            --rootdir=${CMAKE_CURRENT_SOURCE_DIR}
            ${CMAKE_CURRENT_SOURCE_DIR}/${TEST}.py)
        set_tests_properties(${TEST} PROPERTIES LABELS "${LABELS}")
      endif()
    endforeach()
  endfunction()

  # Add python unit and integration tests.
  # The CMakeLists.txt files in these directories call add_python_tests.
  foreach(PYTHON_TEST_DIR ddecal/test/integration pythondp3/test/unit
                          pythondp3/test/integration steps/test/integration)
    add_subdirectory(${PYTHON_TEST_DIR})
  endforeach()
endif() # BUILD_TESTING
