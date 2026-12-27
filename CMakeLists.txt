cmake_minimum_required(VERSION 3.13...3.31)

project(MassCCS VERSION 2.0.0 LANGUAGES CXX)

# ---------------------------------------------------------------------------
# Options
# ---------------------------------------------------------------------------
option(USE_OPENMP "Enable OpenMP" ON)
option(USE_NATIVE "Build with -march=native (the program only runs on similar CPUs)" ON)
option(USE_FASTMATH "Enable fast-math optimizations in Release and RelWithDebInfo" ON)
option(RELWITHDEBINFO_FORCE_O3 "Force O3 with RelWithDebInfo" ON)
option(ENABLE_WARNINGS "Show the compiler warnings" ON)
option(VERBOSE_VECTORIZE "Show vectorization report" OFF)
option(BUILD_TESTING "Build the tests" ON)

find_package(Doxygen QUIET)
option(BUILD_DOCUMENTATION "Add the target docs, with the API documentation (requires Doxygen)" ${DOXYGEN_FOUND})

# Set a default build type if none was specified
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "Setting build type to 'Release' as none was specified.")
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the type of build." FORCE)
  # Set the possible values of build type for cmake-gui
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
endif()

# ---------------------------------------------------------------------------
# Compilation options, shared by all the targets
# ---------------------------------------------------------------------------
add_library(massccs_options INTERFACE)
target_compile_features(massccs_options INTERFACE cxx_std_17)

set(GNU_OR_CLANG FALSE)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  set(GNU_OR_CLANG TRUE)
endif()

# RelWithDebInfo uses the optimizations of Release, so that the profiles are representative
if(RELWITHDEBINFO_FORCE_O3)
  string(REPLACE "-O2" "-O3" CMAKE_CXX_FLAGS_RELWITHDEBINFO "${CMAKE_CXX_FLAGS_RELWITHDEBINFO}")
endif()

if(USE_FASTMATH)
  if(GNU_OR_CLANG)
    set(fastmath $<$<OR:$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>>:-ffast-math>)
    target_compile_options(massccs_options INTERFACE ${fastmath})
    target_link_options(massccs_options INTERFACE ${fastmath})
  else()
    message(WARNING "Not building with fast-math optimizations: compiler not supported.")
  endif()
endif()

if(USE_NATIVE)
  include(CheckCXXCompilerFlag)
  check_cxx_compiler_flag("-march=native" COMPILER_SUPPORTS_MARCH_NATIVE)
  if(COMPILER_SUPPORTS_MARCH_NATIVE)
    target_compile_options(massccs_options INTERFACE -march=native)
  else()
    message(WARNING "Not building with -march=native: not supported by compiler.")
  endif()
endif()

if(USE_OPENMP)
  find_package(OpenMP COMPONENTS CXX)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(massccs_options INTERFACE OpenMP::OpenMP_CXX)
  else()
    message(WARNING "OpenMP was not found: MassCCS will use a single thread.")
  endif()
endif()

if(ENABLE_WARNINGS AND GNU_OR_CLANG)
  target_compile_options(massccs_options INTERFACE -Wall -Wextra)
  if(NOT OpenMP_CXX_FOUND)
    target_compile_options(massccs_options INTERFACE -Wno-unknown-pragmas)
  endif()
endif()

if(VERBOSE_VECTORIZE)
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    target_compile_options(massccs_options INTERFACE
      -Rpass=loop-vectorize -Rpass-missed=loop-vectorize -Rpass-analysis=loop-vectorize)
  elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_compile_options(massccs_options INTERFACE -fopt-info-vec-optimized -fopt-info-vec-missed)
  else()
    message(WARNING "No vectorization report: unknown compiler ${CMAKE_CXX_COMPILER_ID}.")
  endif()
endif()

# ---------------------------------------------------------------------------
# Targets
# ---------------------------------------------------------------------------
add_library(massccs_core STATIC
  src/Equipotential.cpp
  src/Force.cpp
  src/GasBuffer.cpp
  src/Input.cpp
  src/LinkedCell.cpp
  src/MoleculeTarget.cpp
  src/RandomNumber.cpp
  src/System.cpp
)
target_include_directories(massccs_core PUBLIC src/headers)
target_include_directories(massccs_core SYSTEM PRIVATE src) # rapidjson
target_link_libraries(massccs_core PUBLIC massccs_options)

add_executable(massccs src/main.cpp)
target_link_libraries(massccs PRIVATE massccs_core)

include(GNUInstallDirs)
install(TARGETS massccs RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

if(BUILD_TESTING)
  enable_testing()
  add_subdirectory(tests)
endif()

# ---------------------------------------------------------------------------
# Development tools
# ---------------------------------------------------------------------------
if(BUILD_DOCUMENTATION)
  if(NOT DOXYGEN_FOUND)
    message(FATAL_ERROR "Doxygen is needed to build the documentation.")
  endif()

  # the options of the Doxyfile, with the source and output directories of this build
  set(doxyfile ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile)
  file(WRITE ${doxyfile}
    "@INCLUDE = \"${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile\"\n"
    "INPUT = \"${CMAKE_CURRENT_SOURCE_DIR}/src\" \"${CMAKE_CURRENT_SOURCE_DIR}/src/headers\"\n"
    "RECURSIVE = NO\n"
    "OUTPUT_DIRECTORY = \"${CMAKE_CURRENT_BINARY_DIR}/docs\"\n")
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/docs)

  add_custom_target(docs
    COMMAND Doxygen::doxygen ${doxyfile}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    COMMENT "Generating API documentation with Doxygen in ${CMAKE_CURRENT_BINARY_DIR}/docs"
    VERBATIM)
endif()

file(GLOB CHECK_SOURCE_FILES src/*.cpp src/headers/*.h tests/*.cpp)
include(cmake/ClangFormat.cmake)

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
message(STATUS "MassCCS: ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}, build type ${CMAKE_BUILD_TYPE}")
message(STATUS "  OpenMP: ${USE_OPENMP}, native: ${USE_NATIVE}, fast-math: ${USE_FASTMATH}, "
  "tests: ${BUILD_TESTING}, documentation: ${BUILD_DOCUMENTATION}")
