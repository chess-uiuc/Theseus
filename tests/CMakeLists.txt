# Copyright (c) 2025-2026 Board of Trustees of the University of Illinois
#
# This file is part of the unit testing infrastructure for Theseus
#
# SPDX-License-Identifier: BSD-3-Clause
#
#################
# Example on how to add unit tests
# add_executable(suite_test_exe
#     unit_test_main.cpp
#     suite_tests.cpp
# )
#
# Run the whole suite of tests like this:
# add_test(NAME test_suite_name COMMAND suite_test_exe)
# Select a single test from the suite like this:
# add_test(NAME suite::test1 COMMAND suite_test_exe test1)
#

# Unit testing self-test suite
find_package(Python3 REQUIRED COMPONENTS Interpreter)

add_executable(local_characteristic_tests local_characteristic_tests.cpp)
target_include_directories(local_characteristic_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(local_characteristic_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
add_test(NAME LocalCharacteristic_CPU COMMAND local_characteristic_tests cpu)
if(ENABLE_CUDA)
  set_source_files_properties(local_characteristic_tests.cpp PROPERTIES LANGUAGE CUDA)
  target_include_directories(local_characteristic_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(local_characteristic_tests PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
  add_test(NAME LocalCharacteristic_CUDA COMMAND local_characteristic_tests cuda)
endif()


add_test(NAME NumericalFluxRegressionCheckerTests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/numflux_regression_checker_tests.py)

add_test(NAME DependencyInstallTests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/dependency_install_tests.py)

add_test(NAME TestRunnerTests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_runner_tests.py)

add_test(
    NAME RunTheseusHarnessTests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_theseus_harness_tests.py
)

add_test(
    NAME CompareVizTests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_viz_tests.py
)

add_test(
    NAME PerformanceTimerParserTests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/performance_timers_tests.py
)

add_test(
    NAME ComparePerformanceTests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_performance_tests.py
)

add_executable(unit_testing_stub
    unit_test_main.cpp
    test_stub.cpp
)

add_test(NAME UnitTestingInfrastructure COMMAND unit_testing_stub)
add_test(NAME SingleUnitTestInfrastructure COMMAND unit_testing_stub unit_testing_funcs)

# Gas Physics testing suite
add_executable(gas_tests
   unit_test_main.cpp
   eos_tests.cpp
   transport_tests.cpp
   gas_model_tests.cpp
)

target_include_directories(gas_tests
    PRIVATE ${PROJECT_SOURCE_DIR}/include
)

# Propagate SUTHERLAND compile definition to gas_tests if enabled
if(SUTHERLAND)
    target_compile_definitions(gas_tests PRIVATE SUTHERLAND)
endif()

target_link_libraries(gas_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)

add_test(NAME GasPhysicsTestingSuite COMMAND gas_tests)

# State unit testing suite
add_executable(state_tests
   unit_test_main.cpp
   state_tests.cpp
)

target_include_directories(state_tests
    PRIVATE ${PROJECT_SOURCE_DIR}/include
)

target_link_libraries(state_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)

add_test(NAME StateTestingSuite COMMAND state_tests)

# Visualization configuration tests
add_executable(progress_report_tests unit_test_main.cpp progress_report_tests.cpp)
target_include_directories(progress_report_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(progress_report_tests PRIVATE MPI::MPI_CXX)
add_test(NAME ProgressReportTests COMMAND progress_report_tests)

add_executable(output_intervals_tests
   unit_test_main.cpp
   output_intervals_tests.cpp
   output_config_tests.cpp
   ${PROJECT_SOURCE_DIR}/src/OutputConfig.cpp
)

target_include_directories(output_intervals_tests
    PRIVATE ${PROJECT_SOURCE_DIR}/include
)

add_test(NAME OutputIntervalsTests COMMAND output_intervals_tests)

add_executable(output_schedule_tests
   unit_test_main.cpp
   output_schedule_tests.cpp
)

target_include_directories(output_schedule_tests
    PRIVATE ${PROJECT_SOURCE_DIR}/include
)

add_test(NAME OutputScheduleTests COMMAND output_schedule_tests)

add_executable(visualization_config_tests
   unit_test_main.cpp
   visualization_config_tests.cpp
)

target_include_directories(visualization_config_tests
    PRIVATE ${PROJECT_SOURCE_DIR}/include
)

add_test(NAME VisualizationConfigTests COMMAND visualization_config_tests)

add_executable(visualization_mesh_tests
   unit_test_main.cpp
   visualization_mesh_tests.cpp
)

target_link_libraries(visualization_mesh_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)

add_test(NAME VisualizationMeshTests COMMAND visualization_mesh_tests)

add_executable(checkpoint_config_tests
   unit_test_main.cpp
   checkpoint_config_tests.cpp
)

target_include_directories(checkpoint_config_tests
    PRIVATE ${PROJECT_SOURCE_DIR}/include
)

add_test(NAME CheckpointConfigTests COMMAND checkpoint_config_tests)

add_executable(time_step_control_tests
   unit_test_main.cpp
   time_step_control_tests.cpp
)

target_include_directories(time_step_control_tests
    PRIVATE ${PROJECT_SOURCE_DIR}/include
)

target_link_libraries(time_step_control_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)

add_test(NAME TimeStepControlTests COMMAND time_step_control_tests)

# Axisymmetry configuration and mesh contract tests
add_executable(axisymmetry_config_tests
   unit_test_main.cpp
   axisymmetry_config_tests.cpp
)

target_include_directories(axisymmetry_config_tests
    PRIVATE ${PROJECT_SOURCE_DIR}/include
)

target_link_libraries(axisymmetry_config_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)

add_test(NAME AxisymmetryConfigTests COMMAND axisymmetry_config_tests)

add_executable(axisymmetric_geometry_tests
   unit_test_main.cpp
   axisymmetric_geometry_tests.cpp
)

target_include_directories(axisymmetric_geometry_tests
    PRIVATE ${PROJECT_SOURCE_DIR}/include
)
if(ENABLE_CUDA)
    set_source_files_properties(
        axisymmetric_geometry_tests.cpp
        PROPERTIES LANGUAGE CUDA
    )

    target_include_directories(axisymmetric_geometry_tests PRIVATE
        ${MPI_CXX_INCLUDE_DIRS}
    )

    target_compile_options(axisymmetric_geometry_tests PRIVATE
        $<$<COMPILE_LANGUAGE:CUDA>:
            --expt-extended-lambda
            --expt-relaxed-constexpr
        >
    )
endif()

target_link_libraries(axisymmetric_geometry_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)

add_test(NAME AxisymmetricGeometryTests COMMAND axisymmetric_geometry_tests)

# Riemann solvers tests
add_executable(rflux_tests
   unit_test_main.cpp
   test_riemann_fluxes.cpp
)

target_include_directories(rflux_tests
    PRIVATE ${PROJECT_SOURCE_DIR}/include
)

target_link_libraries(rflux_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)

add_test(NAME RiemannTestingSuite COMMAND rflux_tests)

if(THESEUS_WITH_PLATO)

   # Table lookup unit testing suite
   add_executable(table_lookup_tests
      unit_test_main.cpp
      table_lookup_test.cpp
   )

   if(ENABLE_CUDA)
	 set_source_files_properties(
		table_lookup_test.cpp
         	PROPERTIES LANGUAGE CUDA
    	 )

    	 target_include_directories(table_lookup_tests PRIVATE
              ${MPI_CXX_INCLUDE_DIRS}
    	 )

         target_compile_options(table_lookup_tests PRIVATE
              $<$<COMPILE_LANGUAGE:CUDA>:
                --expt-extended-lambda
                --expt-relaxed-constexpr
               >
         )
   endif()

   target_compile_definitions(table_lookup_tests PRIVATE USE_PLATO)
   if(SUTHERLAND)
     target_compile_definitions(table_lookup_tests PRIVATE SUTHERLAND)
   endif()

   target_include_directories(table_lookup_tests
         PRIVATE
         ${PROJECT_SOURCE_DIR}/include
         ${CMAKE_PREFIX_PATH}/include
         ${PROJECT_BINARY_DIR}/generated
   )

   target_link_directories(table_lookup_tests
         PUBLIC ${CMAKE_PREFIX_PATH}/lib
   )

   target_link_libraries(table_lookup_tests
          PRIVATE
          ${THESEUS_MFEM_TARGET}
          MPI::MPI_CXX
          plato
        )

   if(CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES)
          target_link_libraries(table_lookup_tests PRIVATE
            ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES}
          )
        endif()
        if(CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES)
          target_link_directories(table_lookup_tests PRIVATE
          ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES}
        )
  endif()

        add_test(NAME ThermoTableTestingSuite COMMAND table_lookup_tests)
endif()

add_executable(radial_profile_tests radial_profile_tests.cpp)
target_include_directories(radial_profile_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
add_test(NAME RadialProfileTests COMMAND radial_profile_tests
  ${PROJECT_SOURCE_DIR}/TestCases/Axisymmetric/NavierStokes/PXChamber/Tuvw_jet_inlet_profile.dat)

# Host conversion API uses an analytic LTE fixture; no PLATO dependency.
add_executable(physical_state_tests unit_test_main.cpp physical_state_tests.cpp)
target_include_directories(physical_state_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(physical_state_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
add_test(NAME PhysicalStateConversionTests COMMAND physical_state_tests)

if(THESEUS_WITH_PLATO)
  add_test(NAME PhysicalStatePLATOTests COMMAND table_lookup_tests plato_PhysicalState_conversion_test)
endif()

foreach(transport_variant IN ITEMS standard sutherland)
  set(property_test_target gas_property_tests_${transport_variant})
  add_executable(${property_test_target} unit_test_main.cpp gas_property_tests.cpp)
  target_include_directories(${property_test_target} PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(${property_test_target} PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
  if(transport_variant STREQUAL "sutherland")
    target_compile_definitions(${property_test_target} PRIVATE SUTHERLAND)
  endif()
  add_test(NAME GasPropertyTests_${transport_variant} COMMAND ${property_test_target})
endforeach()

add_executable(visualization_fields_tests visualization_fields_tests.cpp)
target_include_directories(visualization_fields_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(visualization_fields_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
add_test(NAME VisualizationFieldsTests COMMAND visualization_fields_tests)

add_executable(viscous_volume_tests viscous_volume_tests.cpp)
target_include_directories(viscous_volume_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(viscous_volume_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
if(ENABLE_CUDA)
  set_source_files_properties(viscous_volume_tests.cpp PROPERTIES LANGUAGE CUDA)
  target_include_directories(viscous_volume_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(viscous_volume_tests PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
endif()
add_test(NAME ViscousVolumeTests COMMAND viscous_volume_tests)

# Debugging guard contract: invalid metadata, NaN, and even tiny nonzero mass
# flux must terminate with an explanation, including in NDEBUG builds.
add_executable(viscous_invariant_probe viscous_invariant_probe.cpp)
target_include_directories(viscous_invariant_probe PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(viscous_invariant_probe PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
target_compile_definitions(viscous_invariant_probe PRIVATE NDEBUG)
add_test(NAME ViscousInvariantTests
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/viscous_invariant_tests.py
          $<TARGET_FILE:viscous_invariant_probe>)

# Analytic face-assembly oracle covering both face execution modes,
# LTE/CPG gradient conventions, output bounds, and axis regularization.
foreach(transport_variant IN ITEMS standard sutherland)
  set(normal_face_target normal_viscous_face_tests_${transport_variant})
  add_executable(${normal_face_target} normal_viscous_face_tests.cpp)
  target_include_directories(${normal_face_target} PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(${normal_face_target} PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
  if(transport_variant STREQUAL "sutherland")
    target_compile_definitions(${normal_face_target} PRIVATE SUTHERLAND)
  endif()
  if(ENABLE_CUDA)
    set_source_files_properties(normal_viscous_face_tests.cpp PROPERTIES LANGUAGE CUDA)
    target_include_directories(${normal_face_target} PRIVATE ${MPI_CXX_INCLUDE_DIRS})
    target_compile_options(${normal_face_target} PRIVATE
      $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
    add_test(NAME NormalViscousFaces_${transport_variant}_CUDA
      COMMAND ${normal_face_target} cuda)
  endif()
  add_test(NAME NormalViscousFaces_${transport_variant}_CPU
    COMMAND ${normal_face_target} cpu)
endforeach()

add_test(NAME LTETGVComparisonContractTests
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/lte_tgv_checker_tests.py)

# Bicubic Helmholtz polynomial/derivatives, independent analytic references.
add_executable(helmholtz_interpolation_tests helmholtz_interpolation_tests.cpp)
target_include_directories(helmholtz_interpolation_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(helmholtz_interpolation_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
if(ENABLE_CUDA)
  set_source_files_properties(helmholtz_interpolation_tests.cpp PROPERTIES LANGUAGE CUDA)
  target_include_directories(helmholtz_interpolation_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(helmholtz_interpolation_tests PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
  add_test(NAME HelmholtzInterpolation_CUDA COMMAND helmholtz_interpolation_tests cuda)
endif()
add_test(NAME HelmholtzInterpolation_CPU COMMAND helmholtz_interpolation_tests cpu)

add_executable(helmholtz_eos_tests helmholtz_eos_tests.cpp)
target_include_directories(helmholtz_eos_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(helmholtz_eos_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
if(ENABLE_CUDA)
  set_source_files_properties(helmholtz_eos_tests.cpp PROPERTIES LANGUAGE CUDA)
  target_include_directories(helmholtz_eos_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(helmholtz_eos_tests PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
  add_test(NAME HelmholtzEOS_CUDA COMMAND helmholtz_eos_tests cuda)
endif()
add_test(NAME HelmholtzEOS_CPU COMMAND helmholtz_eos_tests cpu)

foreach(variant IN ITEMS standard sutherland)
  set(target helmholtz_gas_tests_${variant})
  add_executable(${target} helmholtz_gas_tests.cpp)
  target_include_directories(${target} PRIVATE ${PROJECT_SOURCE_DIR}/include ${PROJECT_BINARY_DIR}/generated)
  target_link_libraries(${target} PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
  if(variant STREQUAL "sutherland")
    target_compile_definitions(${target} PRIVATE SUTHERLAND)
  endif()
  if(THESEUS_WITH_PLATO AND THESEUS_PLATO_HAS_ENTROPY)
    target_compile_definitions(${target} PRIVATE USE_PLATO THESEUS_PLATO_HAS_ENTROPY)
    target_link_libraries(${target} PRIVATE Plato::Plato ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
    target_link_directories(${target} PRIVATE ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES})
  endif()
  if(ENABLE_CUDA)
    set_source_files_properties(helmholtz_gas_tests.cpp PROPERTIES LANGUAGE CUDA)
    target_include_directories(${target} PRIVATE ${MPI_CXX_INCLUDE_DIRS})
    target_compile_options(${target} PRIVATE
      $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
    add_test(NAME HelmholtzGas_${variant}_CUDA COMMAND ${target} cuda)
  endif()
  add_test(NAME HelmholtzGas_${variant}_CPU COMMAND ${target} cpu)
endforeach()
if(THESEUS_WITH_PLATO AND THESEUS_PLATO_HAS_ENTROPY)
  add_test(NAME HelmholtzGas_AIR5 COMMAND helmholtz_gas_tests_standard plato)
endif()

foreach(variant IN ITEMS standard sutherland)
  set(target lteec_flux_tests_${variant})
  add_executable(${target} lteec_flux_tests.cpp)
  target_include_directories(${target} PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(${target} PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
  if(variant STREQUAL "sutherland")
    target_compile_definitions(${target} PRIVATE SUTHERLAND)
  endif()
  if(ENABLE_CUDA)
    set_source_files_properties(lteec_flux_tests.cpp PROPERTIES LANGUAGE CUDA)
    target_include_directories(${target} PRIVATE ${MPI_CXX_INCLUDE_DIRS})
    target_compile_options(${target} PRIVATE
      $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
    add_test(NAME LTEECFlux_${variant}_CUDA COMMAND ${target} cuda)
  endif()
  add_test(NAME LTEECFlux_${variant}_CPU COMMAND ${target} cpu)
endforeach()

# This factory fixture creates a 3D Cartesian periodic mesh/configuration.
# Kernel/EOS tests above remain registered in both geometry builds.
if(NOT AXISYMMETRIC)
  set(_helmholtz_available 0)
  set(_plato_available 0)
  if(THESEUS_WITH_PLATO)
    set(_plato_available 1)
    if(THESEUS_PLATO_HAS_ENTROPY)
      set(_helmholtz_available 1)
    endif()
  endif()
  add_test(NAME HelmholtzFactorySelection
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/helmholtz_selection_test.py
      --source ${PROJECT_SOURCE_DIR} --executable $<TARGET_FILE:theseus>
      --available ${_helmholtz_available} --plato ${_plato_available})
endif()

# Optional large-batch numerical/reference checks. No historical source required.
if(THESEUS_BUILD_KERNEL_STRESS)
  add_test(NAME KernelStressReference
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/helmholtz_stress_reference_tests.py)
  set_tests_properties(KernelStressReference PROPERTIES LABELS "kernel-stress;reference")

  foreach(kind IN ITEMS reference channel)
    set(target helmholtz_mean_stress_tests_${kind})
    add_executable(${target} helmholtz_mean_stress_tests.cpp)
    target_include_directories(${target} PRIVATE ${PROJECT_SOURCE_DIR}/include)
    target_link_libraries(${target} PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
    if(kind STREQUAL "channel")
      target_compile_definitions(${target} PRIVATE THESEUS_STRESS_CHANNEL_CASES)
    endif()
    if(ENABLE_CUDA)
      set_source_files_properties(helmholtz_mean_stress_tests.cpp PROPERTIES LANGUAGE CUDA)
      target_include_directories(${target} PRIVATE ${MPI_CXX_INCLUDE_DIRS})
      target_compile_options(${target} PRIVATE
        $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
      add_test(NAME HelmholtzMeanStress_${kind}_CUDA COMMAND ${target} cuda full)
      set_tests_properties(HelmholtzMeanStress_${kind}_CUDA PROPERTIES
        LABELS "kernel-stress;cuda" TIMEOUT 1800)
    endif()
    add_test(NAME HelmholtzMeanStress_${kind}_CPU COMMAND ${target} cpu full)
    set_tests_properties(HelmholtzMeanStress_${kind}_CPU PROPERTIES
      LABELS "kernel-stress;cpu" TIMEOUT 1800)
  endforeach()

  foreach(variant IN ITEMS standard sutherland)
    set(target lteec_flux_stress_tests_${variant})
    add_executable(${target} lteec_flux_stress_tests.cpp)
    target_include_directories(${target} PRIVATE ${PROJECT_SOURCE_DIR}/include)
    target_link_libraries(${target} PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
    if(variant STREQUAL "sutherland")
      target_compile_definitions(${target} PRIVATE SUTHERLAND)
    endif()
    if(ENABLE_CUDA)
      set_source_files_properties(lteec_flux_stress_tests.cpp PROPERTIES LANGUAGE CUDA)
      target_include_directories(${target} PRIVATE ${MPI_CXX_INCLUDE_DIRS})
      target_compile_options(${target} PRIVATE
        $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
      add_test(NAME LTEECFlux_stress_${variant}_CUDA COMMAND ${target} cuda full)
      set_tests_properties(LTEECFlux_stress_${variant}_CUDA PROPERTIES
        LABELS "kernel-stress;cuda" TIMEOUT 1800)
    endif()
    add_test(NAME LTEECFlux_stress_${variant}_CPU COMMAND ${target} cpu full)
    set_tests_properties(LTEECFlux_stress_${variant}_CPU PROPERTIES
      LABELS "kernel-stress;cpu" TIMEOUT 1800)
  endforeach()

  add_executable(em_exchange_stress_tests em_exchange_stress_tests.cpp)
  target_include_directories(em_exchange_stress_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(em_exchange_stress_tests PRIVATE theseus_em_source)
  foreach(backend IN ITEMS cpu debug)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/em-exchange-stress-${backend}")
    string(TOUPPER "${backend}" backend_label)
    add_test(NAME EMExchangeStress_${backend_label} COMMAND em_exchange_stress_tests ${backend} full)
    set_tests_properties(EMExchangeStress_${backend_label} PROPERTIES
      LABELS "kernel-stress;${backend}" TIMEOUT 1800
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/em-exchange-stress-${backend}")
  endforeach()
  if(ENABLE_CUDA)
    set_source_files_properties(em_exchange_stress_tests.cpp PROPERTIES LANGUAGE CUDA)
    set_target_properties(em_exchange_stress_tests PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
    target_include_directories(em_exchange_stress_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
    target_compile_options(em_exchange_stress_tests PRIVATE
      $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/em-exchange-stress-cuda")
    add_test(NAME EMExchangeStress_CUDA COMMAND em_exchange_stress_tests cuda full)
    set_tests_properties(EMExchangeStress_CUDA PROPERTIES
      LABELS "kernel-stress;cuda" TIMEOUT 1800
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/em-exchange-stress-cuda")
  endif()
endif()

# Channel initialization and regression-checker contracts are cheap default checks.
add_executable(channel_flow_case_tests channel_flow_case_tests.cpp)
target_include_directories(channel_flow_case_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(channel_flow_case_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
add_test(NAME ChannelFlowInitialCondition_CPU COMMAND channel_flow_case_tests)
add_test(NAME ChannelFlowCheckerTests
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/channel_flow_checker_tests.py)

# SourceKernelLanguageTests uses the following comment as its extraction start marker.
# Keep the marker paired with the source-kernel regression marker below.

# General physical-source evaluation.
add_executable(source_terms_tests source_terms_tests.cpp ${PROJECT_SOURCE_DIR}/src/SourceConfiguration.cpp)
target_include_directories(source_terms_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(source_terms_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
if(ENABLE_CUDA)
  set_source_files_properties(source_terms_tests.cpp
    ${PROJECT_SOURCE_DIR}/src/SourceConfiguration.cpp PROPERTIES LANGUAGE CUDA)
  target_include_directories(source_terms_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(source_terms_tests PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
  add_test(NAME SourceTerms_CUDA COMMAND source_terms_tests cuda)
endif()
add_test(NAME SourceTerms_CPU COMMAND source_terms_tests cpu)
add_test(NAME SourceTerms_MPI_CPU COMMAND ${MPIEXEC_EXECUTABLE}
  ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:source_terms_tests> ${MPIEXEC_POSTFLAGS} cpu)
if(ENABLE_CUDA)
  add_test(NAME SourceTerms_MPI_CUDA COMMAND ${MPIEXEC_EXECUTABLE}
    ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:source_terms_tests> ${MPIEXEC_POSTFLAGS} cuda)
endif()

# End marker for the source-target block inspected by SourceKernelLanguageTests.
# Source kernel language regression across CMake directory scopes.

add_test(NAME SourceKernelLanguageTests
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/source_kernel_language_tests.py)

# Fatal EOS reporting is checked in a child process, keeping test/device state isolated.
add_executable(lte_pressure_abort_probe lte_pressure_abort_probe.cpp)
target_include_directories(lte_pressure_abort_probe PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(lte_pressure_abort_probe PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
if(ENABLE_CUDA)
  set_source_files_properties(lte_pressure_abort_probe.cpp PROPERTIES LANGUAGE CUDA)
  target_include_directories(lte_pressure_abort_probe PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(lte_pressure_abort_probe PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
  add_test(NAME LTEPressureAbort_CUDA COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/lte_pressure_abort_tests.py
    --executable $<TARGET_FILE:lte_pressure_abort_probe> --backend cuda)
endif()
add_test(NAME LTEPressureAbort_CPU COMMAND ${Python3_EXECUTABLE}
  ${CMAKE_CURRENT_SOURCE_DIR}/lte_pressure_abort_tests.py
  --executable $<TARGET_FILE:lte_pressure_abort_probe> --backend cpu)

# SourceKernelLanguageTests extracts the MMS target definitions between the next
# marker and "End multidirectional MMS target definitions." Keep both markers.
# Multidirectional manufactured Euler source, including the actual device adapter.
add_executable(trigonometric_euler_tests mms/trigonometric_euler_tests.cpp
  ${PROJECT_SOURCE_DIR}/src/SourceConfiguration.cpp)
target_include_directories(trigonometric_euler_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(trigonometric_euler_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
if(ENABLE_CUDA)
  set_source_files_properties(mms/trigonometric_euler_tests.cpp
    ${PROJECT_SOURCE_DIR}/src/SourceConfiguration.cpp PROPERTIES LANGUAGE CUDA)
  target_include_directories(trigonometric_euler_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(trigonometric_euler_tests PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
  add_test(NAME TrigonometricEuler_CUDA COMMAND trigonometric_euler_tests cuda)
endif()
add_test(NAME TrigonometricEuler_CPU COMMAND trigonometric_euler_tests cpu)

add_test(NAME TrigonometricEulerStudyTests
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/mms/trigonometric_euler_study_tests.py)

add_test(NAME MMSErrorNormTests
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/mms/mms_error_norms_tests.py)

add_test(NAME EulerOrientationAnalysisTests
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/mms/euler_orientation_tests.py)

add_test(NAME EulerSurveyPreparationTests
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/mms/euler_survey_preparation_tests.py)

# Pure Cartesian DG operator diagnostic, independent of the solver's FV option.
if(NOT AXISYMMETRIC)
  add_executable(euler_rhs_probe mms/euler_rhs_probe.cpp ${PROJECT_SOURCE_DIR}/src/SourceConfiguration.cpp)
  target_include_directories(euler_rhs_probe PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(euler_rhs_probe PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
  if(ENABLE_POINT_PARALLEL_VOLUME)
    target_compile_definitions(euler_rhs_probe PRIVATE POINT_PARALLEL_VOLUME)
  endif()
  if(ENABLE_POINT_PARALLEL_INTERIOR_FACES)
    target_compile_definitions(euler_rhs_probe PRIVATE POINT_PARALLEL_INTERIOR_FACES)
  endif()
  if(ENABLE_CUDA)
    set_source_files_properties(mms/euler_rhs_probe.cpp PROPERTIES LANGUAGE CUDA)
    target_include_directories(euler_rhs_probe PRIVATE ${MPI_CXX_INCLUDE_DIRS})
    target_compile_options(euler_rhs_probe PRIVATE
      $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
  endif()
endif()

add_executable(trigonometric_cns_tests mms/trigonometric_cns_tests.cpp
  ${PROJECT_SOURCE_DIR}/src/SourceConfiguration.cpp)
target_include_directories(trigonometric_cns_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(trigonometric_cns_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
if(SUTHERLAND)
  target_compile_definitions(trigonometric_cns_tests PRIVATE SUTHERLAND)
endif()
if(ENABLE_CUDA)
  set_source_files_properties(mms/trigonometric_cns_tests.cpp
    ${PROJECT_SOURCE_DIR}/src/SourceConfiguration.cpp PROPERTIES LANGUAGE CUDA)
  target_include_directories(trigonometric_cns_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(trigonometric_cns_tests PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
endif()
if(NOT SUTHERLAND)
  add_test(NAME TrigonometricCNS_CPU COMMAND trigonometric_cns_tests cpu)
  if(ENABLE_CUDA)
    add_test(NAME TrigonometricCNS_CUDA COMMAND trigonometric_cns_tests cuda)
  endif()
endif()

if(NOT AXISYMMETRIC)
  add_executable(cns_gradient_tests mms/cns_gradient_tests.cpp)
  target_include_directories(cns_gradient_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(cns_gradient_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
  if(ENABLE_POINT_PARALLEL_VOLUME)
    target_compile_definitions(cns_gradient_tests PRIVATE POINT_PARALLEL_VOLUME)
  endif()
  if(ENABLE_POINT_PARALLEL_INTERIOR_FACES)
    target_compile_definitions(cns_gradient_tests PRIVATE POINT_PARALLEL_INTERIOR_FACES)
  endif()
  if(ENABLE_CUDA)
    set_source_files_properties(mms/cns_gradient_tests.cpp PROPERTIES LANGUAGE CUDA)
    target_include_directories(cns_gradient_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
    target_compile_options(cns_gradient_tests PRIVATE
      $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
    add_test(NAME CNSGradient_CUDA COMMAND cns_gradient_tests cuda)
  endif()
  add_test(NAME CNSGradient_CPU COMMAND cns_gradient_tests cpu)
endif()

# A constant-forcing configuration must reject a variable-transport build.
add_executable(cns_transport_mismatch_tests mms/trigonometric_cns_tests.cpp
  ${PROJECT_SOURCE_DIR}/src/SourceConfiguration.cpp)
target_compile_definitions(cns_transport_mismatch_tests PRIVATE SUTHERLAND)
target_include_directories(cns_transport_mismatch_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(cns_transport_mismatch_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
if(ENABLE_CUDA)
  target_include_directories(cns_transport_mismatch_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(cns_transport_mismatch_tests PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
endif()
add_test(NAME CNSTransportMismatch_CPU COMMAND cns_transport_mismatch_tests cpu)

add_test(NAME CNSMMSStudyTests
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/mms/cns_mms_study_tests.py)

# Exercise the variable-transport source and the reverse build-mismatch guard.
foreach(sutherland_variant IN ITEMS sutherland constant)
  set(sutherland_target trigonometric_sutherland_${sutherland_variant}_tests)
  add_executable(${sutherland_target} mms/trigonometric_sutherland_tests.cpp
    ${PROJECT_SOURCE_DIR}/src/SourceConfiguration.cpp)
  target_include_directories(${sutherland_target} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(${sutherland_target} PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
  if(sutherland_variant STREQUAL "sutherland")
    target_compile_definitions(${sutherland_target} PRIVATE SUTHERLAND)
    set(sutherland_test_name TrigonometricSutherland)
  else()
    set(sutherland_test_name SutherlandTransportMismatch)
  endif()
  if(ENABLE_CUDA)
    set_source_files_properties(mms/trigonometric_sutherland_tests.cpp PROPERTIES LANGUAGE CUDA)
    target_include_directories(${sutherland_target} PRIVATE ${MPI_CXX_INCLUDE_DIRS})
    target_compile_options(${sutherland_target} PRIVATE
      $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
    if(sutherland_variant STREQUAL "sutherland")
      add_test(NAME ${sutherland_test_name}_CUDA COMMAND ${sutherland_target} cuda)
    endif()
  endif()
  add_test(NAME ${sutherland_test_name}_CPU COMMAND ${sutherland_target} cpu)
endforeach()

add_test(NAME CNSMatrixStudyTests
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/mms/cns_matrix_study_tests.py)

add_test(NAME MMSDocumentationTests
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/mms/mms_documentation_tests.py)

# Real-mesh MMS geometry study; independent of full production executables.
if(NOT AXISYMMETRIC)
  foreach(transport_variant IN ITEMS constant sutherland)
    set(mesh_target mms_mesh_sensitivity_${transport_variant}_tests)
    add_executable(${mesh_target} mms/mesh_sensitivity_tests.cpp)
    target_include_directories(${mesh_target} PRIVATE ${PROJECT_SOURCE_DIR}/include)
    target_link_libraries(${mesh_target} PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
    if(transport_variant STREQUAL "sutherland")
      target_compile_definitions(${mesh_target} PRIVATE SUTHERLAND)
    endif()
    if(ENABLE_POINT_PARALLEL_VOLUME)
      target_compile_definitions(${mesh_target} PRIVATE POINT_PARALLEL_VOLUME)
    endif()
    if(ENABLE_POINT_PARALLEL_INTERIOR_FACES)
      target_compile_definitions(${mesh_target} PRIVATE POINT_PARALLEL_INTERIOR_FACES)
    endif()
    if(ENABLE_CUDA)
      set_source_files_properties(mms/mesh_sensitivity_tests.cpp PROPERTIES LANGUAGE CUDA)
      target_include_directories(${mesh_target} PRIVATE ${MPI_CXX_INCLUDE_DIRS})
      target_compile_options(${mesh_target} PRIVATE
        $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
      add_test(NAME MMSMeshSensitivity_${transport_variant}_CUDA
        COMMAND ${mesh_target} cuda ${CMAKE_CURRENT_BINARY_DIR}/mms-mesh-${transport_variant}-cuda.json)
    endif()
    add_test(NAME MMSMeshSensitivity_${transport_variant}_CPU
      COMMAND ${mesh_target} cpu ${CMAKE_CURRENT_BINARY_DIR}/mms-mesh-${transport_variant}-cpu.json)
    if(transport_variant STREQUAL "constant")
      add_test(NAME MMSFreestreamEvolution_CPU
        COMMAND ${mesh_target} cpu ${CMAKE_CURRENT_BINARY_DIR}/mms-freestream-evolution-cpu.json freestream-evolution)
      if(ENABLE_CUDA)
        add_test(NAME MMSFreestreamEvolution_CUDA
          COMMAND ${mesh_target} cuda ${CMAKE_CURRENT_BINARY_DIR}/mms-freestream-evolution-cuda.json freestream-evolution)
      endif()
    endif()
    add_test(NAME MMSFreestream_${transport_variant}_CPU
      COMMAND ${mesh_target} cpu ${CMAKE_CURRENT_BINARY_DIR}/mms-freestream-${transport_variant}-cpu.json freestream)
    if(ENABLE_CUDA)
      add_test(NAME MMSFreestream_${transport_variant}_CUDA
        COMMAND ${mesh_target} cuda ${CMAKE_CURRENT_BINARY_DIR}/mms-freestream-${transport_variant}-cuda.json freestream)
    endif()
  endforeach()
endif()

# End multidirectional MMS target definitions.

add_test(NAME AxisymmetricFreestreamCheckerTests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/axisymmetric_freestream_checker_tests.py)

add_executable(annular_couette_tests unit_test_main.cpp annular_couette_tests.cpp)
target_include_directories(annular_couette_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
add_test(NAME AnnularCouetteTests COMMAND annular_couette_tests)
add_test(NAME AnnularCouetteCheckerTests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/annular_couette_checker_tests.py)

add_executable(pipe_poiseuille_tests unit_test_main.cpp pipe_poiseuille_tests.cpp)
target_include_directories(pipe_poiseuille_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(pipe_poiseuille_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
if(ENABLE_CUDA)
  set_source_files_properties(pipe_poiseuille_tests.cpp PROPERTIES LANGUAGE CUDA)
  target_include_directories(pipe_poiseuille_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(pipe_poiseuille_tests PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
endif()
add_test(NAME PipePoiseuilleTests COMMAND pipe_poiseuille_tests)
add_test(NAME PipePoiseuilleCheckerTests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/pipe_poiseuille_checker_tests.py)

add_executable(ringleb_tests unit_test_main.cpp ringleb_tests.cpp)
target_include_directories(ringleb_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(ringleb_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
add_test(NAME RinglebTests COMMAND ringleb_tests)
add_test(NAME RinglebCheckerTests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/ringleb_checker_tests.py)

add_executable(axisymmetric_mms_probe axisymmetric_mms_probe.cpp)
target_include_directories(axisymmetric_mms_probe PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(axisymmetric_mms_probe PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
add_executable(axisymmetric_mms_tests unit_test_main.cpp axisymmetric_mms_tests.cpp)
target_include_directories(axisymmetric_mms_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(axisymmetric_mms_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
if(ENABLE_CUDA)
  set_source_files_properties(axisymmetric_mms_tests.cpp PROPERTIES LANGUAGE CUDA)
  target_include_directories(axisymmetric_mms_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(axisymmetric_mms_tests PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
endif()
add_test(NAME AxisymmetricMMSTests COMMAND axisymmetric_mms_tests)
add_test(NAME AxisymmetricMMSReferenceTests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/axisymmetric_mms_checker_tests.py
      --probe $<TARGET_FILE:axisymmetric_mms_probe>
      --audit-output ${CMAKE_CURRENT_BINARY_DIR}/axisymmetric-mms-forcing-audit.json)

add_executable(canonical_face_geometry_tests canonical_face_geometry_tests.cpp)
target_include_directories(canonical_face_geometry_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(canonical_face_geometry_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
add_test(NAME CanonicalFaceGeometryTests COMMAND canonical_face_geometry_tests)

if(NOT AXISYMMETRIC)
  add_executable(rank_invariance_probe rank_invariance_probe.cpp)
  target_include_directories(rank_invariance_probe PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(rank_invariance_probe PRIVATE theseus_em_source ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
  if(ENABLE_POINT_PARALLEL_VOLUME)
    target_compile_definitions(rank_invariance_probe PRIVATE POINT_PARALLEL_VOLUME)
  endif()
  if(ENABLE_POINT_PARALLEL_INTERIOR_FACES)
    target_compile_definitions(rank_invariance_probe PRIVATE POINT_PARALLEL_INTERIOR_FACES)
  endif()
  if(ENABLE_CUDA)
    set_source_files_properties(rank_invariance_probe.cpp PROPERTIES LANGUAGE CUDA)
    target_include_directories(rank_invariance_probe PRIVATE ${MPI_CXX_INCLUDE_DIRS})
    target_compile_options(rank_invariance_probe PRIVATE
      $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
  endif()
  set(rank_backends cpu)
  if(ENABLE_CUDA)
    list(APPEND rank_backends cuda)
  endif()
  foreach(backend IN LISTS rank_backends)
    add_test(NAME RankInvariance_${backend}
      COMMAND ${CMAKE_COMMAND}
        "-DPROBE=$<TARGET_FILE:rank_invariance_probe>"
        "-DMPIEXEC_EXECUTABLE=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DMPIEXEC_POSTFLAGS=${MPIEXEC_POSTFLAGS}"
        "-DBACKEND=${backend}"
        "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/rank-invariance-${backend}"
        -P ${CMAKE_CURRENT_SOURCE_DIR}/rank_invariance_test.cmake)
    set_tests_properties(RankInvariance_${backend} PROPERTIES PROCESSORS 4 TIMEOUT 600 LABELS "unit;mpi")
    add_test(NAME SourceRankInvariance_${backend}
      COMMAND ${CMAKE_COMMAND}
        "-DPROBE=$<TARGET_FILE:rank_invariance_probe>"
        "-DMPIEXEC_EXECUTABLE=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DMPIEXEC_POSTFLAGS=${MPIEXEC_POSTFLAGS}"
        "-DBACKEND=${backend}"
        "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/source-rank-invariance-${backend}"
        -P ${CMAKE_CURRENT_SOURCE_DIR}/source_rank_invariance_test.cmake)
    set_tests_properties(SourceRankInvariance_${backend} PROPERTIES
      PROCESSORS 4 TIMEOUT 600 LABELS "unit;mpi")
  endforeach()
endif()

# Electrical conductivity stays tabulated for both viscosity choices.
foreach(variant IN ITEMS standard sutherland)
  set(target electrical_conductivity_tests_${variant})
  add_executable(${target} electrical_conductivity_tests.cpp)
  target_include_directories(${target} PRIVATE ${PROJECT_SOURCE_DIR}/include ${PROJECT_BINARY_DIR}/generated)
  target_link_libraries(${target} PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
  if(variant STREQUAL "sutherland")
    target_compile_definitions(${target} PRIVATE SUTHERLAND)
  endif()
  if(THESEUS_WITH_PLATO)
    target_compile_definitions(${target} PRIVATE USE_PLATO)
    target_link_libraries(${target} PRIVATE Plato::Plato ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
    target_link_directories(${target} PRIVATE ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES})
    if(THESEUS_PLATO_HAS_ENTROPY)
      target_compile_definitions(${target} PRIVATE THESEUS_PLATO_HAS_ENTROPY)
    endif()
  endif()
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/electrical-${variant}")
  add_test(NAME ElectricalConductivity_${variant}_CPU COMMAND ${target} cpu)
  set_tests_properties(ElectricalConductivity_${variant}_CPU PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/electrical-${variant}")
  if(ENABLE_CUDA)
    set_source_files_properties(electrical_conductivity_tests.cpp PROPERTIES LANGUAGE CUDA)
    target_include_directories(${target} PRIVATE ${MPI_CXX_INCLUDE_DIRS})
    target_compile_options(${target} PRIVATE
      $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
    add_test(NAME ElectricalConductivity_${variant}_CUDA COMMAND ${target} cuda)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/electrical-${variant}-cuda")
    set_tests_properties(ElectricalConductivity_${variant}_CUDA PROPERTIES
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/electrical-${variant}-cuda")
  endif()
endforeach()
if(THESEUS_WITH_PLATO)
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/electrical-plato")
  add_test(NAME ElectricalConductivity_PLATO COMMAND electrical_conductivity_tests_standard plato)
  set_tests_properties(ElectricalConductivity_PLATO PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/electrical-plato")
endif()

# Installed dependency contract: absent when optional, required when enabled,
# and usable from an independent ordinary-C++ consumer.
if(THESEUS_WITH_FLUX OR THESEUS_TEST_FLUX_COUPLING)
  find_package(Flux REQUIRED CONFIG)
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-package-discovery")
  add_test(NAME FluxPackageDiscoveryTests COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/flux_package_discovery_tests.py"
    --prefix "${CMAKE_PREFIX_PATH}" --mfem-dir "${MFEM_DIR}" --flux-dir "${Flux_DIR}"
    --cc "${CMAKE_C_COMPILER}" --cxx "${CMAKE_CXX_COMPILER}")
  set_tests_properties(FluxPackageDiscoveryTests PROPERTIES TIMEOUT 300
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-package-discovery")
endif()

# Optional standalone library harness; does not link Flux into the Theseus runtime.
if(THESEUS_TEST_FLUX_COUPLING)
  find_package(Flux REQUIRED CONFIG)
  add_executable(flux_conductivity_transfer_tests flux_conductivity_transfer_tests.cpp)
  target_include_directories(flux_conductivity_transfer_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(flux_conductivity_transfer_tests PRIVATE Flux::Axisymmetric)
  foreach(ranks 1 2)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-conductivity-${ranks}rank")
    add_test(NAME FluxConductivityTransfer_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:flux_conductivity_transfer_tests> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(FluxConductivityTransfer_${ranks}Rank PROPERTIES TIMEOUT 180
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-conductivity-${ranks}rank"
      FIXTURES_SETUP FluxConductivity${ranks})
  endforeach()
  add_test(NAME FluxConductivityTransferReaderTests COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/compare_flux_conductivity_tests.py")
  add_test(NAME FluxConductivityTransferPartitionAgreement COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/compare_flux_conductivity.py"
    "${CMAKE_CURRENT_BINARY_DIR}/flux-conductivity-1rank"
    "${CMAKE_CURRENT_BINARY_DIR}/flux-conductivity-2rank")
  set_tests_properties(FluxConductivityTransferPartitionAgreement PROPERTIES TIMEOUT 30
    FIXTURES_REQUIRED "FluxConductivity1;FluxConductivity2")
endif()

# Fluid-side heat/force energy contract, using existing registered source kernels.
add_executable(fluid_source_energy_tests fluid_source_energy_tests.cpp)
target_include_directories(fluid_source_energy_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(fluid_source_energy_tests PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fluid-source-energy-cpu")
add_test(NAME FluidSourceEnergy_CPU COMMAND fluid_source_energy_tests cpu)
set_tests_properties(FluidSourceEnergy_CPU PROPERTIES
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fluid-source-energy-cpu")
if(ENABLE_CUDA)
  set_source_files_properties(fluid_source_energy_tests.cpp PROPERTIES LANGUAGE CUDA)
  target_include_directories(fluid_source_energy_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(fluid_source_energy_tests PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fluid-source-energy-cuda")
  add_test(NAME FluidSourceEnergy_CUDA COMMAND fluid_source_energy_tests cuda)
  set_tests_properties(FluidSourceEnergy_CUDA PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fluid-source-energy-cuda")
endif()

add_executable(electromagnetic_power_source_tests electromagnetic_power_source_tests.cpp)
target_include_directories(electromagnetic_power_source_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(electromagnetic_power_source_tests PRIVATE theseus_em_source ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/em-power-source-cpu")
add_test(NAME ElectromagneticPowerSource_CPU COMMAND electromagnetic_power_source_tests cpu)
set_tests_properties(ElectromagneticPowerSource_CPU PROPERTIES
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/em-power-source-cpu")
if(ENABLE_CUDA)
  set_source_files_properties(electromagnetic_power_source_tests.cpp PROPERTIES LANGUAGE CUDA)
  target_include_directories(electromagnetic_power_source_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
  target_compile_options(electromagnetic_power_source_tests PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/em-power-source-cuda")
  add_test(NAME ElectromagneticPowerSource_CUDA COMMAND electromagnetic_power_source_tests cuda)
  set_tests_properties(ElectromagneticPowerSource_CUDA PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/em-power-source-cuda")
endif()

if(THESEUS_TEST_FLUX_COUPLING)
  add_executable(flux_power_source_transfer_tests flux_power_source_transfer_tests.cpp)
  target_include_directories(flux_power_source_transfer_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(flux_power_source_transfer_tests PRIVATE theseus_em_source Flux::Axisymmetric)
  foreach(ranks 1 2)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-power-source-${ranks}rank")
    add_test(NAME FluxPowerSourceTransfer_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:flux_power_source_transfer_tests> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(FluxPowerSourceTransfer_${ranks}Rank PROPERTIES TIMEOUT 120
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-power-source-${ranks}rank")
  endforeach()
endif()

if(THESEUS_TEST_FLUX_COUPLING)
  add_executable(flux_exchange_timestep_tests flux_exchange_timestep_tests.cpp)
  target_include_directories(flux_exchange_timestep_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(flux_exchange_timestep_tests PRIVATE theseus_em_source Flux::Axisymmetric)
  foreach(ranks 1 2)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-exchange-timestep-${ranks}rank")
    add_test(NAME FluxExchangeTimestep_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:flux_exchange_timestep_tests> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(FluxExchangeTimestep_${ranks}Rank PROPERTIES TIMEOUT 120
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-exchange-timestep-${ranks}rank")
  endforeach()
endif()

if(THESEUS_TEST_FLUX_COUPLING)
  add_executable(flux_refresh_timestep_tests flux_refresh_timestep_tests.cpp)
  target_include_directories(flux_refresh_timestep_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(flux_refresh_timestep_tests PRIVATE theseus_em_source Flux::Axisymmetric)
  foreach(ranks 1 2)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-refresh-timestep-${ranks}rank")
    add_test(NAME FluxRefreshTimestep_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:flux_refresh_timestep_tests> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(FluxRefreshTimestep_${ranks}Rank PROPERTIES TIMEOUT 120
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-refresh-timestep-${ranks}rank")
  endforeach()
endif()

if(THESEUS_TEST_FLUX_COUPLING)
  add_executable(flux_lte_feedback_tests flux_lte_feedback_tests.cpp)
  target_include_directories(flux_lte_feedback_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(flux_lte_feedback_tests PRIVATE theseus_em_source Flux::Axisymmetric)
  foreach(ranks 1 2)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-lte-feedback-${ranks}rank")
    add_test(NAME FluxLTEFeedback_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:flux_lte_feedback_tests> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(FluxLTEFeedback_${ranks}Rank PROPERTIES TIMEOUT 180
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-lte-feedback-${ranks}rank")
  endforeach()
endif()

if(THESEUS_TEST_FLUX_COUPLING AND AXISYMMETRIC)
  add_executable(flux_dg_receiver_tests flux_dg_receiver_tests.cpp)
  target_include_directories(flux_dg_receiver_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(flux_dg_receiver_tests PRIVATE theseus_em_source Flux::Axisymmetric)
  target_compile_definitions(flux_dg_receiver_tests PRIVATE AXISYMMETRIC)
  if(ENABLE_POINT_PARALLEL_VOLUME)
    target_compile_definitions(flux_dg_receiver_tests PRIVATE POINT_PARALLEL_VOLUME)
  endif()
  if(ENABLE_POINT_PARALLEL_INTERIOR_FACES)
    target_compile_definitions(flux_dg_receiver_tests PRIVATE POINT_PARALLEL_INTERIOR_FACES)
  endif()
  foreach(ranks 1 2)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-dg-receiver-${ranks}rank")
    add_test(NAME FluxDGReceiver_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:flux_dg_receiver_tests> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(FluxDGReceiver_${ranks}Rank PROPERTIES TIMEOUT 240
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-dg-receiver-${ranks}rank")
  endforeach()
endif()

if(THESEUS_TEST_FLUX_COUPLING)
  add_executable(flux_exchange_controller_tests flux_exchange_controller_tests.cpp)
  target_include_directories(flux_exchange_controller_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(flux_exchange_controller_tests PRIVATE theseus_em_source Flux::Axisymmetric)
  foreach(ranks 1 2)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-exchange-controller-${ranks}rank")
    add_test(NAME FluxExchangeController_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:flux_exchange_controller_tests> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(FluxExchangeController_${ranks}Rank PROPERTIES TIMEOUT 180
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-exchange-controller-${ranks}rank")
  endforeach()
endif()

if(THESEUS_TEST_FLUX_COUPLING)
  add_executable(shared_fluid_mesh_tests shared_fluid_mesh_tests.cpp)
  target_include_directories(shared_fluid_mesh_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(shared_fluid_mesh_tests PRIVATE theseus_em_source Flux::Axisymmetric)
  foreach(ranks 1 2)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/shared-fluid-mesh-${ranks}rank")
    add_test(NAME SharedFluidMesh_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:shared_fluid_mesh_tests> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(SharedFluidMesh_${ranks}Rank PROPERTIES TIMEOUT 180
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/shared-fluid-mesh-${ranks}rank")
  endforeach()
  foreach(ranks 1 2 3)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/shared-sibling-${ranks}rank")
    add_test(NAME SharedSiblingMesh_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:shared_fluid_mesh_tests> --sibling ${MPIEXEC_POSTFLAGS})
    set_tests_properties(SharedSiblingMesh_${ranks}Rank PROPERTIES TIMEOUT 180
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/shared-sibling-${ranks}rank")
  endforeach()

endif()

if(THESEUS_TEST_FLUX_COUPLING AND AXISYMMETRIC)
  foreach(ranks 1 2)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-dg-shared-parent-${ranks}rank")
    add_test(NAME FluxDGSharedParent_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:flux_dg_receiver_tests> --exterior-parent ${MPIEXEC_POSTFLAGS})
    set_tests_properties(FluxDGSharedParent_${ranks}Rank PROPERTIES TIMEOUT 240
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-dg-shared-parent-${ranks}rank")
  endforeach()
endif()

if(THESEUS_TEST_FLUX_COUPLING AND AXISYMMETRIC)
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-dg-empty-fluid-2rank")
  add_test(NAME FluxDGEmptyFluid_2Rank COMMAND
    ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
    $<TARGET_FILE:flux_dg_receiver_tests> --empty-fluid-rank ${MPIEXEC_POSTFLAGS})
  set_tests_properties(FluxDGEmptyFluid_2Rank PROPERTIES TIMEOUT 120
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/flux-dg-empty-fluid-2rank")
endif()

add_executable(fluid_domain_config_tests unit_test_main.cpp fluid_domain_config_tests.cpp)
target_include_directories(fluid_domain_config_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
add_test(NAME FluidDomainConfigTests COMMAND fluid_domain_config_tests)

add_executable(flux_runtime_config_tests unit_test_main.cpp flux_runtime_config_tests.cpp)
target_include_directories(flux_runtime_config_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
add_test(NAME FluxRuntimeConfigTests COMMAND flux_runtime_config_tests)

if(THESEUS_TEST_FLUX_COUPLING)
  add_executable(physical_fluid_surfaces_tests physical_fluid_surfaces_tests.cpp)
  target_include_directories(physical_fluid_surfaces_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(physical_fluid_surfaces_tests PRIVATE Flux::Axisymmetric)
  foreach(ranks 1 2)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/physical-surfaces-${ranks}rank")
    add_test(NAME PhysicalFluidSurfaces_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:physical_fluid_surfaces_tests> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(PhysicalFluidSurfaces_${ranks}Rank PROPERTIES TIMEOUT 180
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/physical-surfaces-${ranks}rank")
  endforeach()
endif()

if(THESEUS_TEST_FLUX_COUPLING)
  add_executable(px_domain_verification px_domain_verification.cpp)
  target_include_directories(px_domain_verification PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(px_domain_verification PRIVATE theseus_em_source Flux::Axisymmetric)
endif()

if(THESEUS_TEST_FLUX_COUPLING)
  set(px_fluid_mesh "${PROJECT_SOURCE_DIR}/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/full-device-coarse-fluid-q3.mesh")
  set(px_generated "${CMAKE_CURRENT_BINARY_DIR}/px-domain")
  file(MAKE_DIRECTORY "${px_generated}")
  add_test(NAME PXDomainGeneration COMMAND "${Python3_EXECUTABLE}"
    "${PROJECT_SOURCE_DIR}/tools/build_px_coupling_domain.py"
    --fluid-mesh "${px_fluid_mesh}" --mesh-tool $<TARGET_FILE:px_coupling_mesh>
    --output "${px_generated}")
  set_tests_properties(PXDomainGeneration PROPERTIES TIMEOUT 180 FIXTURES_SETUP PXDomainMesh)
  foreach(ranks 1 2)
    add_test(NAME PXDomain_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:px_domain_verification> "${px_generated}/px-shared-root-q3.mesh"
      "${px_fluid_mesh}" "${PROJECT_SOURCE_DIR}/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/config-startup.json" "${px_generated}/audit-${ranks}rank.json" ${MPIEXEC_POSTFLAGS})
    set_tests_properties(PXDomain_${ranks}Rank PROPERTIES TIMEOUT 240 FIXTURES_REQUIRED PXDomainMesh)
  endforeach()
endif()

# Physical PX domain campaigns are explicit research runs, not regression tests.
# Build their tools here and test the reusable geometry/material/checker helpers.
if(THESEUS_TEST_FLUX_COUPLING)
  add_executable(px_em_study px_em_study.cpp)
  target_include_directories(px_em_study PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(px_em_study PRIVATE Flux::Axisymmetric)
  add_executable(px_snapshot_em ../tools/px_snapshot_em.cpp)
  target_include_directories(px_snapshot_em PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(px_snapshot_em PRIVATE Flux::Axisymmetric)
  add_test(NAME PXSnapshotEMMaterialTests COMMAND px_snapshot_em --self-test)
  foreach(helper
      "PXExteriorGeometryTests;px_exterior_geometry_tests.py"
      "PXEMStudyReaderTests;compare_px_em_study_tests.py"
      "PXSnapshotEMLocatorTests;px_snapshot_em_locator_tests.py"
      "PXSnapshotEMComparisonTests;px_snapshot_em_comparison_tests.py"
      "PXEMExteriorTests;px_em_exterior_tests.py"
      "PXSnapshotDomainComparisonTests;px_snapshot_domain_tests.py"
      "PXLinearResidualTests;px_linear_residual_tests.py"
      "PXSnapshotFarReferenceComparisonTests;px_far_reference_tests.py")
    list(GET helper 0 helper_name)
    list(GET helper 1 helper_script)
    add_test(NAME ${helper_name} COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/${helper_script}")
  endforeach()
endif()

if(THESEUS_WITH_PLATO)
  add_executable(px_snapshot_conductivity ../tools/px_snapshot_conductivity.cpp)
  target_include_directories(px_snapshot_conductivity PRIVATE
    ${PROJECT_SOURCE_DIR}/include ${PROJECT_BINARY_DIR}/generated)
  target_compile_definitions(px_snapshot_conductivity PRIVATE USE_PLATO)
  target_link_libraries(px_snapshot_conductivity PRIVATE ${THESEUS_MFEM_TARGET}
    MPI::MPI_CXX Plato::Plato ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
  target_link_directories(px_snapshot_conductivity PRIVATE ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES})
  add_test(NAME PXSnapshotPLATOTests COMMAND px_snapshot_conductivity --self-test)
  add_test(NAME PXSnapshotInterpolationTests COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/px_snapshot_tests.py")
endif()

if(THESEUS_TEST_FLUX_COUPLING)
  add_executable(compact_flux_exchange_tests compact_flux_exchange_tests.cpp)
  target_include_directories(compact_flux_exchange_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(compact_flux_exchange_tests PRIVATE theseus_em_source Flux::Axisymmetric)
  foreach(ranks 1 2 3)
    set(compact_output "${CMAKE_CURRENT_BINARY_DIR}/compact-exchange-${ranks}rank")
    file(MAKE_DIRECTORY "${compact_output}")
    add_test(NAME CompactFluxExchange_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:compact_flux_exchange_tests> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(CompactFluxExchange_${ranks}Rank PROPERTIES TIMEOUT 240
      WORKING_DIRECTORY "${compact_output}")
  endforeach()
  foreach(ranks 1 2)
    set(compact_output "${CMAKE_CURRENT_BINARY_DIR}/px-compact-exchange-${ranks}rank")
    file(MAKE_DIRECTORY "${compact_output}")
    add_test(NAME PXCompactFluxExchange_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:compact_flux_exchange_tests> "${px_generated}/px-shared-root-q3.mesh" ${MPIEXEC_POSTFLAGS})
    set_tests_properties(PXCompactFluxExchange_${ranks}Rank PROPERTIES TIMEOUT 600
      FIXTURES_REQUIRED PXDomainMesh WORKING_DIRECTORY "${compact_output}")
  endforeach()
endif()

if(THESEUS_TEST_FLUX_COUPLING)
  add_executable(compact_conductivity_sampler_tests compact_conductivity_sampler_tests.cpp)
  target_include_directories(compact_conductivity_sampler_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(compact_conductivity_sampler_tests PRIVATE Flux::Axisymmetric)
  foreach(ranks 1 2 3)
    set(sample_output "${CMAKE_CURRENT_BINARY_DIR}/compact-conductivity-${ranks}rank")
    file(MAKE_DIRECTORY "${sample_output}")
    add_test(NAME CompactConductivitySampler_${ranks}Rank COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:compact_conductivity_sampler_tests> cpu ${MPIEXEC_POSTFLAGS})
    set_tests_properties(CompactConductivitySampler_${ranks}Rank PROPERTIES TIMEOUT 180
      WORKING_DIRECTORY "${sample_output}")
  endforeach()
  if(ENABLE_CUDA)
    set_source_files_properties(compact_conductivity_sampler_tests.cpp PROPERTIES LANGUAGE CUDA)
    set_target_properties(compact_conductivity_sampler_tests PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
    target_include_directories(compact_conductivity_sampler_tests PRIVATE ${MPI_CXX_INCLUDE_DIRS})
    target_compile_options(compact_conductivity_sampler_tests PRIVATE
      $<$<COMPILE_LANGUAGE:CUDA>:--expt-extended-lambda --expt-relaxed-constexpr>)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/compact-conductivity-cuda")
    add_test(NAME CompactConductivitySampler_CUDA COMMAND compact_conductivity_sampler_tests cuda)
    set_tests_properties(CompactConductivitySampler_CUDA PROPERTIES TIMEOUT 180
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/compact-conductivity-cuda")
  endif()
endif()

add_executable(worker_timer_communicator_tests worker_timer_communicator_tests.cpp)
target_include_directories(worker_timer_communicator_tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_compile_definitions(worker_timer_communicator_tests PRIVATE ENABLE_TIMERS TIMER_BARRIER)
target_link_libraries(worker_timer_communicator_tests PRIVATE MPI::MPI_CXX)
add_test(NAME WorkerTimerCommunicators COMMAND
  ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
  $<TARGET_FILE:worker_timer_communicator_tests> ${MPIEXEC_POSTFLAGS})
set_tests_properties(WorkerTimerCommunicators PROPERTIES TIMEOUT 30 PROCESSORS 4)

if(Python3_EXECUTABLE)
  add_test(NAME FluxWorkerDeviceReaderTests COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/flux_worker_device_reader_tests.py")
endif()

if(Python3_EXECUTABLE)
  add_test(NAME HPCBuildEnvironmentTests COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/hpc_build_environment_tests.py")
endif()

add_executable(electromagnetic_power_host_caller_tests electromagnetic_power_host_caller_tests.cpp)
target_link_libraries(electromagnetic_power_host_caller_tests PRIVATE theseus_em_source)
add_test(NAME ElectromagneticPowerHostCaller_CPU COMMAND electromagnetic_power_host_caller_tests cpu)
if(ENABLE_CUDA)
  add_test(NAME ElectromagneticPowerHostCaller_CUDA COMMAND electromagnetic_power_host_caller_tests cuda)
endif()

if(Python3_EXECUTABLE)
  add_test(NAME FluxWorkflowEnvironmentTests COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/flux_workflow_environment_tests.py")
endif()

add_test(NAME PXCouplingExecutionTests COMMAND "${Python3_EXECUTABLE}"
  "${CMAKE_CURRENT_SOURCE_DIR}/px_coupling_execution_tests.py")

add_test(NAME HegelInterpolationTests COMMAND "${Python3_EXECUTABLE}"
  "${CMAKE_CURRENT_SOURCE_DIR}/hegel_interpolation_tests.py")
add_test(NAME SampledInitializationReaderTests COMMAND "${Python3_EXECUTABLE}"
  "${CMAKE_CURRENT_SOURCE_DIR}/sampled_initialization_reader_tests.py")
