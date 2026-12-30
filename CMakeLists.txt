# Copyright (c) 2025-2026 Board of Trustees of the University of Illinois
#
# This file is part of Theseus.
#
# SPDX-License-Identifier: BSD-3-Clause
#
# Some configuration examples:
# An GPU-enabled axisymmetric LTE-ready build:
# cmake ../ -DAXISYMMETRIC=YES -DCMAKE_PREFIX_PATH=/tpl/install/path -DTHESEUS_WITH_PLATO=YES -DENABLE_CUDA=YES -DCMAKE_CUDA_ARCHITECTURES=75
cmake_minimum_required(VERSION 3.15)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(EXTRA_LINK_LIBRARIES "" CACHE STRING "Extra libraries to append to final executable link")

project(Theseus)

option(BUILD_TESTING "Build unit tests" ON)
option(THESEUS_WITH_FLUX "Enable installed Flux in the axisymmetric runtime" OFF)
option(THESEUS_TEST_FLUX_COUPLING "Build the optional installed-Flux shared-mesh harness" OFF)
option(THESEUS_BUILD_KERNEL_STRESS "Build optional numerical kernel stress tests" OFF)
if(THESEUS_BUILD_KERNEL_STRESS AND NOT BUILD_TESTING)
  message(FATAL_ERROR "THESEUS_BUILD_KERNEL_STRESS requires BUILD_TESTING=ON")
endif()
option(SUBCELL_FV_BLENDING "Enable subcell blending" ON)
option(AXISYMMETRIC "Enable Axisymmetric domain solver" OFF)
option(SUTHERLAND "Enable Sutherland transport model" OFF)
option(ENABLE_TIMERS "Enable performance timers." OFF)
option(ENABLE_TIMER_BARRIER "MPI_BARRIER in performance timers." OFF)
option(ENABLE_TIMER_OUTPUT_ALLRANKS "Output timers on all ranks." OFF)
option(ENABLE_TIMER_SYNC_DEVICE "Fence timers with device sync." OFF)
option(ENABLE_CUDA "Compile CUDA kernels" OFF)
option(THESEUS_WITH_PLATO "Enable PLATO API for thermo tables" OFF)
option(ENABLE_POINT_PARALLEL_INTERIOR_FACES "Use point-parallel interior face assembly" ON)
option(ENABLE_POINT_PARALLEL_VOLUME "Use point-parallel volume assembly" ON)
## NOTE: PLATO_DB_PATH can be specified at build-time to customize
##       the location of the database used by PLATO. Tries to default
##       to a reasonable location.

find_package(MFEM REQUIRED CONFIG) 
if (TARGET MFEM::mfem)
  set(THESEUS_MFEM_TARGET MFEM::mfem)
elseif (TARGET mfem)
  set(THESEUS_MFEM_TARGET mfem)
else()
  message(FATAL_ERROR "MFEM package found, but no MFEM target (MFEM::mfem or mfem) was provided.")
endif()
get_target_property(_mfem_inc ${THESEUS_MFEM_TARGET} INTERFACE_INCLUDE_DIRECTORIES)
get_target_property(_mfem_defs ${THESEUS_MFEM_TARGET} INTERFACE_COMPILE_DEFINITIONS)
get_target_property(_mfem_libs ${THESEUS_MFEM_TARGET} INTERFACE_LINK_LIBRARIES)
message(STATUS "THESEUS_MFEM_TARGET = ${THESEUS_MFEM_TARGET}")
message(STATUS "MFEM include dirs = ${_mfem_inc}")
message(STATUS "MFEM compile defs = ${_mfem_defs}")
message(STATUS "MFEM link libs = ${_mfem_libs}")

## Set up PLATO's default db path
# Pick first CMAKE_PREFIX_PATH entry if present.
set(_plato_db_default "${CMAKE_CURRENT_BINARY_DIR}/database")
if(CMAKE_PREFIX_PATH)
  list(GET CMAKE_PREFIX_PATH 0 _theseus_first_prefix)
  set(_plato_db_default "${_theseus_first_prefix}/database")
endif()

set(PLATO_DB_PATH "${_plato_db_default}" CACHE PATH
    "Default path to the Plato runtime database")

if (THESEUS_WITH_PLATO)
   enable_language(Fortran)
   message(STATUS "Build ${PROJECT_NAME} with PLATO API enabled.")
   find_library(PLATO_LIBRARY
     NAMES plato Plato
     REQUIRED
   )
   find_path(PLATO_INCLUDE_DIR
     NAMES plato_Cpp_library_interface.h
     REQUIRED
   )
   add_library(Plato::Plato UNKNOWN IMPORTED)
   set_target_properties(Plato::Plato PROPERTIES
      IMPORTED_LOCATION "${PLATO_LIBRARY}"
      INTERFACE_INCLUDE_DIRECTORIES "${PLATO_INCLUDE_DIR}"
   )
endif()

# Compile and link the entropy API before enabling Helmholtz table construction.
if(THESEUS_WITH_PLATO)
  include(CheckCXXSourceCompiles)
  include(CMakePushCheckState)
  cmake_push_check_state(RESET)
  set(CMAKE_REQUIRED_INCLUDES ${PLATO_INCLUDE_DIR})
  set(CMAKE_REQUIRED_LIBRARIES Plato::Plato ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
  foreach(directory IN LISTS CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES)
    list(APPEND CMAKE_REQUIRED_LINK_OPTIONS "-L${directory}")
  endforeach()
  check_cxx_source_compiles("#include <plato_Cpp_library_interface.h>
    int main() { double t=300, p=100000, s[64]; plato_get_species_entropy(&t,&p,s); }"
    THESEUS_PLATO_HAS_ENTROPY)
  cmake_pop_check_state()
  if(NOT THESEUS_PLATO_HAS_ENTROPY)
    message(STATUS "PLATO entropy API unavailable: legacy LTE remains enabled; Helmholtz table construction requires a newer PLATO")
  endif()
endif()


find_package(MPI REQUIRED COMPONENTS CXX)

add_executable(theseus src/main.cpp)
if(THESEUS_WITH_FLUX)
  if(NOT AXISYMMETRIC)
    message(FATAL_ERROR "THESEUS_WITH_FLUX requires AXISYMMETRIC=ON")
  endif()
  find_package(Flux REQUIRED CONFIG)
  target_link_libraries(theseus PRIVATE Flux::Axisymmetric)
  target_compile_definitions(theseus PRIVATE THESEUS_WITH_FLUX)
endif()

if (ENABLE_CUDA)
   message(STATUS "Building ${PROJECT_NAME} for CUDA platform.")
   set(CMAKE_CUDA_HOST_COMPILER ${MPI_CXX_COMPILER})
   enable_language(CUDA)
   MESSAGE(STATUS "CUDA COMPILER ID: ${CMAKE_CUDA_COMPILER_ID}")
   # I hope CMake will fail if this aint set
   MESSAGE(STATUS "CMAKE_CUDA_ARCHITECTURES: ${CMAKE_CUDA_ARCHITECTURES}")
   set_source_files_properties(
     src/Simulation.cpp
     src/SourceConfiguration.cpp
     PROPERTIES LANGUAGE CUDA
   )
   # set_property(TARGET theseus PROPERTY CUDA_ARCHITECTURES 80)
   target_include_directories(theseus PRIVATE
     $<$<COMPILE_LANGUAGE:CUDA>:${MPI_CXX_INCLUDE_DIRS}>
   )
   target_compile_options(theseus PRIVATE
     $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>
   )
endif()

# Ordinary C++ callers see declarations; this target owns the EM device kernels.
add_library(theseus_em_source STATIC src/ElectromagneticPower.cpp)
target_include_directories(theseus_em_source PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(theseus_em_source PUBLIC ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
if(ENABLE_CUDA)
  set_source_files_properties(src/ElectromagneticPower.cpp PROPERTIES LANGUAGE CUDA)
  set_target_properties(theseus_em_source PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
  target_include_directories(theseus_em_source PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(theseus_em_source PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
endif()
target_link_libraries(theseus PRIVATE theseus_em_source)

if(THESEUS_WITH_PLATO)
  target_compile_definitions(theseus PRIVATE USE_PLATO)
  if(THESEUS_PLATO_HAS_ENTROPY)
    target_compile_definitions(theseus PRIVATE THESEUS_PLATO_HAS_ENTROPY)
  endif()
  target_link_libraries(theseus PRIVATE Plato::Plato)

  # This bit is needed because PLATO does not properly
  # provide its required libraries. PLATO should be
  # updated to use pkg-config, or equiv; then this
  # Fortran stuff can go away.
  if(CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES)
    target_link_libraries(theseus PRIVATE
      ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES}
    )
  endif()
  if(CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES)
    target_link_directories(theseus PRIVATE
      ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES}
    )
  endif()
endif()

# --- Python Script for Compile Definitions ---
set(CONFIG_FILE "${CONFIG_FILE}" CACHE STRING "Path to config file")
if(IS_ABSOLUTE "${CONFIG_FILE}")
    set(FULL_CONFIG_PATH "${CONFIG_FILE}")
else()
    set(FULL_CONFIG_PATH "${CMAKE_CURRENT_SOURCE_DIR}/${CONFIG_FILE}")
endif()
message(STATUS "CONFIG_FILE = ${CONFIG_FILE}")
if(NOT "${CONFIG_FILE}" STREQUAL "")
    message(STATUS "Parsing configuration file: ${FULL_CONFIG_PATH}")
    execute_process(
        COMMAND python3 "${CMAKE_CURRENT_SOURCE_DIR}/parse_compile_config.py" "${FULL_CONFIG_PATH}"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
        OUTPUT_VARIABLE COMPILE_DEFINES
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )       
    string(REPLACE "\n" ";" COMPILE_DEFINES_LIST "${COMPILE_DEFINES}")
    message(STATUS "COMPILE_DEFINES_LIST = ${COMPILE_DEFINES_LIST}")

    target_compile_definitions(theseus
        PRIVATE ${COMPILE_DEFINES_LIST}
    )
else()
    message(STATUS "No configuration file given.")
endif()

if(ENABLE_TIMERS)
  message(STATUS "Enabling detailed performance timers.")
  target_compile_definitions(theseus PRIVATE ENABLE_TIMERS)
  if(ENABLE_TIMER_OUTPUT_ALLRANKS)
    message(STATUS " - Timing output on all ranks")
    target_compile_definitions(theseus PRIVATE TIMER_OUTPUT_ALLRANKS)
  endif()
else()
  message(STATUS "Detailed performance timers disabled.")
endif()
if(ENABLE_TIMER_SYNC_DEVICE)
  message(STATUS " - Timing device sync enabled")
  target_compile_definitions(theseus PRIVATE TIMER_SYNC_DEVICE)
endif()
if(ENABLE_TIMER_BARRIER)
  message(STATUS " - Timing barriers enabled")
  target_compile_definitions(theseus PRIVATE TIMER_BARRIER)
endif()

if(ENABLE_POINT_PARALLEL_INTERIOR_FACES)
  message(STATUS "Using point-parallel interior-face assembly")
  target_compile_definitions(theseus PRIVATE POINT_PARALLEL_INTERIOR_FACES)
endif()

if(ENABLE_POINT_PARALLEL_VOLUME)
  message(STATUS "Using point-parallel volume assembly where supported")
  target_compile_definitions(theseus PRIVATE POINT_PARALLEL_VOLUME)
endif()

if(SUBCELL_FV_BLENDING)
  message(STATUS "Building ${PROJECT_NAME} with: Subcell FV Blending enabled")
  target_compile_definitions(theseus PRIVATE SUBCELL_FV_BLENDING)
else()
  message(STATUS "Building ${PROJECT_NAME} with: Subcell FV Blending OFF")
endif()

if(SUTHERLAND)
  message(STATUS "Building ${PROJECT_NAME} with: Sutherland transport model enabled")
  target_compile_definitions(theseus PRIVATE SUTHERLAND)
endif()

if(AXISYMMETRIC)
  message(STATUS "Building ${PROJECT_NAME} with: Axisymmetric domain enabled")
  target_compile_definitions(theseus PRIVATE AXISYMMETRIC)
endif()

# -------------------------------------------------------------------------------
# Target-local sanitizers for a single executable (Clang/AppleClang/GNU)
# -------------------------------------------------------------------------------

option(ENABLE_ASAN_UBSAN "Enable ASan+UBSan for the main executable" OFF)
option(NO_OPT "Disable optimizations for testing" OFF)


target_compile_definitions(theseus PRIVATE
  "$<$<OR:$<CONFIG:Debug>,$<BOOL:${NO_OPT}>,$<BOOL:${ENABLE_ASAN_UBSAN}>>:MFEM_DEBUG>"
)

if (ENABLE_ASAN_UBSAN AND CMAKE_CXX_COMPILER_ID MATCHES "Clang|AppleClang|GNU")
  message(STATUS "Enabling ASan+UBSan on target: ${PROJECT_NAME}")

  # Compile flags
  target_compile_options(theseus PRIVATE
    -O1
    -g
    -fno-fast-math
    -ffp-contract=off
    -fno-unsafe-math-optimizations
    -fno-associative-math
    -fno-reciprocal-math
    -fno-omit-frame-pointer
    -fno-optimize-sibling-calls
    -fsanitize=address,undefined
  )

  # Link flags
  target_link_options(theseus PRIVATE
    -fsanitize=address,undefined
  )

  # Prefer hard-fail on first UB to get the cleanest stack trace
  if (CMAKE_CXX_COMPILER_ID MATCHES "Clang|AppleClang")
    target_compile_options(theseus PRIVATE -fno-sanitize-recover=all)
  endif()
endif()

if (NO_OPT AND CMAKE_CXX_COMPILER_ID MATCHES "Clang|AppleClang|GNU")
  message(STATUS "Disabling all optimizations on target: theseus")

  # Compile flags
  target_compile_options(theseus PRIVATE
    -O0
    -g
    -fno-fast-math
    -ffp-contract=off
    -fno-unsafe-math-optimizations
    -fno-associative-math
    -fno-reciprocal-math
    -fno-omit-frame-pointer
    -fno-optimize-sibling-calls
  )

endif()

target_sources(theseus
    PRIVATE src/ModalBasis.cpp
    PRIVATE src/Indicator.cpp
    PRIVATE src/PerssonPeraireIndicator.cpp
    PRIVATE src/Simulation.cpp
    PRIVATE src/SourceConfiguration.cpp
    PRIVATE src/OutputConfig.cpp
)

target_include_directories(theseus
    PUBLIC ${CMAKE_SOURCE_DIR}/include
)

target_link_libraries(theseus
    PRIVATE
    ${THESEUS_MFEM_TARGET}
    MPI::MPI_CXX
)
target_link_libraries(theseus PRIVATE ${EXTRA_LINK_LIBRARIES})

configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/cmake/TheseusConfig.hpp.in
  ${CMAKE_CURRENT_BINARY_DIR}/generated/TheseusConfig.hpp
  @ONLY
)

target_include_directories(theseus PRIVATE
  ${CMAKE_CURRENT_BINARY_DIR}/generated
)

if (BUILD_TESTING)
  include(CTest)
  if (EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/CMakeLists.txt")
    add_subdirectory(tests)
  endif()
endif()

# Serial geometry utility; shares the application's installed MFEM and JSON headers.
add_executable(px_coupling_mesh tools/px_coupling_mesh.cpp)
target_include_directories(px_coupling_mesh PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(px_coupling_mesh PRIVATE ${THESEUS_MFEM_TARGET})

# Startup-only point export for importing physical fields onto the fluid DG nodes.
add_executable(initial_state_nodes tools/initial_state_nodes.cpp)
target_include_directories(initial_state_nodes PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(initial_state_nodes PRIVATE ${THESEUS_MFEM_TARGET})
