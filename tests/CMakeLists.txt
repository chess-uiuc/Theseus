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
  target_link_libraries(rank_invariance_probe PRIVATE ${THESEUS_MFEM_TARGET} MPI::MPI_CXX)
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
  endforeach()
endif()
