cmake_minimum_required(VERSION 3.25)
set(VCPKG_MANIFEST_DIR "${CMAKE_CURRENT_SOURCE_DIR}/.." CACHE PATH "Pinned UVLAS dependencies")
set(VCPKG_MANIFEST_FEATURES tests CACHE STRING "Required vcpkg features")
option(UVLAS_OPERATOR_PYTHON "Build the CPython 3.12 entry point" OFF)
if(UVLAS_OPERATOR_PYTHON)
    list(APPEND VCPKG_MANIFEST_FEATURES python)
endif()
project(uvlas_core LANGUAGES CXX)
set(CMAKE_CXX_EXTENSIONS OFF)
find_package(boost_multiprecision 1.92 CONFIG REQUIRED)
find_package(Eigen3 5.0.1 EXACT CONFIG REQUIRED)
find_package(spectra 1.2.0 EXACT CONFIG REQUIRED)
find_package(boost_hash2 1.92 CONFIG REQUIRED)
find_package(nlohmann_json 3.12.0 EXACT CONFIG REQUIRED)
find_package(Catch2 3.16 CONFIG REQUIRED)
find_package(Python3 3.10 COMPONENTS Interpreter REQUIRED)
set(schema_directory "${CMAKE_CURRENT_SOURCE_DIR}/../docs/specs/foundation")
set(schema_table "${CMAKE_CURRENT_BINARY_DIR}/schema_table.inc")
add_custom_command(OUTPUT "${schema_table}"
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/io/compile_dictionary.py" "${schema_table}"
    DEPENDS io/compile_dictionary.py
        "${schema_directory}/case-schema-fields.md"
        "${schema_directory}/case-initial-physical-state-contract.md"
        "${schema_directory}/case-schema-contract.md"
    VERBATIM)
enable_testing()

add_library(uvlas_operators STATIC
    aero/contact.cpp
    aero/facet_intersection.cpp
    aero/kinematics.cpp
    aero/induction.cpp
    aero/p1_interval.cpp
    aero/p1_gauss.cpp
    aero/query.cpp
    aero/scatter.cpp
    aero/steady.cpp
    aero/wing.cpp
    aero/wing_tangent.cpp
    aero/wake.cpp
    aero/material_birth.cpp
    aero/wake_history.cpp
    aero/unsteady.cpp
    aero/unsteady_tangent.cpp
    aero/free_wake.cpp
    aero/packet.cpp
    aero/snapshot.cpp
    aero/topology.cpp
    "${schema_table}"
    io/nastran.cpp
    io/nastran_si.cpp
    io/nastran_material.cpp
    io/nastran_cards.cpp
    io/nastran_selection.cpp
    io/gmsh.cpp
    io/gmsh_selection.cpp
    io/checked_case.cpp
    io/gmsh_si.cpp
    io/external_json.cpp
    io/external_sidecar.cpp
    io/references.cpp
    io/reference_native.cpp
    io/schema.cpp
    io/schema_dimensions.cpp
    io/static_numerics.cpp
    app/flutter_archive.cpp
    app/prepare.cpp
    app/static_output.cpp
    app/build_info.cpp
    io/environment_chunk.cpp
    io/static_input.cpp
    io/static_policy.cpp
    coupled/static_criteria.cpp
    io/static_execution.cpp
    io/flutter_anchor.cpp
    io/flutter_directory.cpp
    io/flutter_fingerprints.cpp
    io/case_speeds.cpp
    io/flutter_search.cpp
    io/flutter_queue.cpp
    io/flutter_queue_chunk.cpp
    io/critical_intervals.cpp
    io/critical_chunk.cpp
    io/flutter_scan_chunk.cpp
    io/flutter_mode_chunk.cpp
    io/branch_metric.cpp
    io/branch_plane.cpp
    io/branch_corrector.cpp
    io/flutter_arnoldi.cpp
    io/flutter_extraction.cpp
    io/flutter_mode.cpp
    io/flutter_conjugates.cpp
    io/flutter_track.cpp
    io/flutter_refinement.cpp
    io/flutter_loads.cpp
    io/history_diagonal.cpp
    io/traction_execution.cpp
    io/static_plate.cpp
    io/plate_surface.cpp
    io/prepare_static_plate.cpp
    io/static_observations.cpp
    coupled/startup.cpp
    coupled/initial_mass.cpp
    coupled/initial_j1.cpp
    coupled/initial_history.cpp
    coupled/recovery_j1.cpp
    io/endpoint_chunks.cpp
    io/stencil_chunks.cpp
    coupled/static_j1.cpp
    coupled/free_age.cpp
    coupled/pg_motion.cpp
    coupled/transient_j1.cpp
    coupled/endpoint_history.cpp
    coupled/transient_newton.cpp
    coupled/history_vector.cpp
    coupled/history_comparison.cpp
    coupled/mapping_radii.cpp
    coupled/endpoint_radii.cpp
    coupled/scaled_history.cpp
    coupled/ritz_history.cpp
    coupled/advance_j1.cpp
    coupled/static_newton.cpp
    coupled/static_rank.cpp
    coupled/inherited_flow.cpp
    coupled/pg_transfer.cpp
    coupled/pg_wing.cpp
    io/document.cpp
    io/document_plan.cpp
    io/si_exact.cpp
    io/si_catalog.cpp
    io/checkpoint_fields.cpp
    io/j1_fingerprints.cpp
    io/checkpoint_manifest.cpp
    io/checkpoint_native.cpp
    io/checkpoint_directory.cpp
    io/initial_shell.cpp
    io/j1_checkpoint.cpp
    io/execution_chunk.cpp
    io/si_map.cpp
    io/si_value.cpp
    io/si_interval.cpp
    io/unit_recipe.cpp
    numeric/precision.cpp
    numeric/execution.cpp
    numeric/gmres.cpp
    numeric/known_spectrum.cpp
    numeric/multiplier_rates.cpp
    numeric/subspace_angle.cpp
    numeric/eigenpair.cpp
    numeric/verified_comparison.cpp
    numeric/branch_rank.cpp
    numeric/arnoldi.cpp
    structure/beam.cpp
    structure/pg_arrangement.cpp
    structure/pg_coefficients.cpp
    structure/pg_dictionary.cpp
    structure/pg_laminate.cpp
    structure/pg_material.cpp
    structure/pg_partition.cpp
    structure/pg_partition_identity.cpp
    structure/pg_quadrature.cpp
    structure/pg_plate.cpp
    structure/pg_plate_action.cpp
    structure/pg_dynamics.cpp
    structure/pg_history.cpp
    structure/pg_plate_integration.cpp
    structure/pg_equilibrium.cpp
    structure/pg_static_llt.cpp
    structure/pg_stiffness.cpp
    structure/pg_positive.cpp
    structure/pg_stiffness_prepare.cpp
    structure/pg_initial.cpp
    structure/pg_initial_points.cpp
    structure/pg_rank.cpp
    structure/pg_reference.cpp
    structure/pg_rank_activity.cpp
    structure/pg_rank_proof.cpp
    structure/pg_chart.cpp
    structure/pg_global_constraints.cpp
    structure/pg_trace.cpp
    structure/pg_trace_rows.cpp
    structure/pg_transform.cpp
    structure/pg_volume_gram.cpp
)
target_include_directories(uvlas_operators PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_include_directories(uvlas_operators PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
target_compile_definitions(uvlas_operators PUBLIC EIGEN_MPL2_ONLY EIGEN_DONT_PARALLELIZE)
target_link_libraries(uvlas_operators PUBLIC Boost::multiprecision Eigen3::Eigen
    PRIVATE Boost::hash2 nlohmann_json::nlohmann_json Spectra::Spectra)
target_compile_features(uvlas_operators PUBLIC cxx_std_23)
if(WIN32)
    target_link_libraries(uvlas_operators PRIVATE ntdll)
endif()
if(MSVC)
    target_compile_options(uvlas_operators PUBLIC /W4 /WX /permissive- /fp:strict /utf-8 /bigobj)
else()
    target_compile_options(uvlas_operators PUBLIC -Wall -Wextra -Wpedantic -Wshadow -Werror
        -Wconversion -Wsign-conversion -ffp-contract=off -fno-fast-math)
endif()

# Re-evaluate the revision and actual source contents on incremental builds too.
set(stamp_dir "${CMAKE_CURRENT_BINARY_DIR}/stamp/$<CONFIG>")
set(stamp_flags "${CMAKE_CXX_FLAGS}")
foreach(config Debug Release RelWithDebInfo MinSizeRel)
    string(TOUPPER "${config}" upper)
    string(APPEND stamp_flags " $<$<CONFIG:${config}>:${CMAKE_CXX_FLAGS_${upper}}>")
endforeach()
file(GENERATE OUTPUT "${stamp_dir}/settings.txt" CONTENT
    "${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION} $<CONFIG> ${stamp_flags} $<TARGET_PROPERTY:uvlas_operators,COMPILE_OPTIONS> $<TARGET_PROPERTY:uvlas_operators,COMPILE_DEFINITIONS>")
set(cxx_archive "")
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    execute_process(COMMAND "${CMAKE_CXX_COMPILER}" -print-file-name=libstdc++.a
        OUTPUT_VARIABLE cxx_archive OUTPUT_STRIP_TRAILING_WHITESPACE)
endif()
add_custom_target(core_build_stamp
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/app/build_stamp.py"
            "${stamp_dir}/build_stamp.inc" "${schema_table}" "${stamp_dir}/settings.txt" "${cxx_archive}"
    DEPENDS "${schema_table}"
    BYPRODUCTS "${stamp_dir}/build_stamp.inc"
    VERBATIM)
add_dependencies(uvlas_operators core_build_stamp)
set_property(SOURCE app/build_info.cpp APPEND PROPERTY INCLUDE_DIRECTORIES "${stamp_dir}")
set_property(SOURCE app/build_info.cpp APPEND PROPERTY COMPILE_DEFINITIONS
    "UVLAS_CONFIG=\"$<CONFIG>\"" "UVLAS_COMPILER=\"${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}\"")
if(WIN32)
    target_link_libraries(uvlas_operators PRIVATE version)
endif()

function(operator_test name source)
    add_executable(${name} ${source})
    target_link_libraries(${name} PRIVATE uvlas_operators Catch2::Catch2WithMain)
    add_test(NAME ${name} COMMAND ${name})
endfunction()
operator_test(environment_chunk io/test_environment_chunk.cpp)
operator_test(si_exact io/test_si_exact.cpp)
operator_test(pg_coefficients structure/test_pg_coefficients.cpp)
operator_test(precision numeric/test_precision.cpp)
operator_test(topology aero/test_topology.cpp)
operator_test(kinematics aero/test_kinematics.cpp)
operator_test(unit_recipe io/test_unit_recipe.cpp)
operator_test(contact aero/test_contact.cpp)
operator_test(pg_dictionary structure/test_pg_dictionary.cpp)
operator_test(startup coupled/test_startup.cpp)
operator_test(initial_mass coupled/test_initial_mass.cpp)
operator_test(initial_j1 coupled/test_initial_j1.cpp)
operator_test(initial_history coupled/test_initial_history.cpp)
operator_test(recovery_j1 coupled/test_recovery_j1.cpp)
operator_test(endpoint_chunks io/test_endpoint_chunks.cpp)
operator_test(endpoint_history coupled/test_endpoint_history.cpp)
operator_test(known_spectrum numeric/test_known_spectrum.cpp)
operator_test(multiplier_rates numeric/test_multiplier_rates.cpp)
operator_test(critical_intervals io/test_critical_intervals.cpp)
operator_test(group_critical_intervals io/test_group_critical_intervals.cpp)
operator_test(subspace_angle numeric/test_subspace_angle.cpp)
operator_test(eigenpair numeric/test_eigenpair.cpp)
operator_test(verified_comparison numeric/test_verified_comparison.cpp)
operator_test(branch_rank numeric/test_branch_rank.cpp)
operator_test(mapping_radii coupled/test_mapping_radii.cpp)
operator_test(arnoldi numeric/test_arnoldi.cpp)
operator_test(induction aero/test_induction.cpp)
operator_test(input_document io/test_document.cpp)
operator_test(pg_initial structure/test_pg_initial.cpp)
operator_test(pg_rank structure/test_pg_rank.cpp)
operator_test(beam structure/test_beam.cpp)
operator_test(pg_reference structure/test_pg_reference.cpp)
operator_test(pg_partition structure/test_pg_partition.cpp)
operator_test(pg_quadrature structure/test_pg_quadrature.cpp)
operator_test(si_map io/test_si_map.cpp)
operator_test(si_value io/test_si_value.cpp)
operator_test(schema io/test_schema.cpp)
set(schema_inputs "${CMAKE_CURRENT_BINARY_DIR}/schema-inputs")
add_custom_target(schema_fixtures
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/io/schema_fixtures.py" "${schema_inputs}"
    VERBATIM)
add_dependencies(schema schema_fixtures)
target_compile_definitions(schema PRIVATE UVLAS_SCHEMA_INPUTS="${schema_inputs}")
operator_test(checkpoint_fields io/test_checkpoint_fields.cpp)
operator_test(checkpoint_manifest io/test_checkpoint_manifest.cpp)
add_dependencies(checkpoint_fields schema_fixtures)
target_compile_definitions(checkpoint_fields PRIVATE UVLAS_SCHEMA_INPUTS="${schema_inputs}")
operator_test(si_catalog io/test_si_catalog.cpp)
add_dependencies(si_catalog schema_fixtures)
target_compile_definitions(si_catalog PRIVATE UVLAS_SCHEMA_INPUTS="${schema_inputs}")
operator_test(p1_gauss aero/test_gauss.cpp)
operator_test(p1_query aero/test_query.cpp)
operator_test(p1_scatter aero/test_scatter.cpp)
operator_test(geometry_packet aero/test_packet.cpp)
operator_test(steady aero/test_steady.cpp)
operator_test(mapped_wing aero/test_wing.cpp)
target_link_libraries(mapped_wing PRIVATE nlohmann_json::nlohmann_json)
target_compile_definitions(mapped_wing PRIVATE
    UVLAS_WING_REFERENCE="${CMAKE_CURRENT_SOURCE_DIR}/../docs/verification/G2/comparison/wing.json")
target_compile_definitions(mapped_wing PRIVATE
    UVLAS_SMALL_WING_REFERENCE="${CMAKE_CURRENT_SOURCE_DIR}/../tests/aero/fixtures/finite-wing-steady-v1.json")
operator_test(pg_transform structure/test_pg_transform.cpp)
operator_test(pg_plate structure/test_pg_plate.cpp)
operator_test(references io/test_references.cpp)
operator_test(case_restart io/test_case_restart.cpp)
add_dependencies(case_restart schema_fixtures)
target_link_libraries(case_restart PRIVATE nlohmann_json::nlohmann_json)
target_compile_definitions(case_restart PRIVATE UVLAS_SCHEMA_INPUTS="${schema_inputs}")
add_dependencies(references schema_fixtures)
target_compile_definitions(references PRIVATE UVLAS_SCHEMA_INPUTS="${schema_inputs}"
    UVLAS_REFERENCE_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/../tests/io/fixtures/r05-dead-traction-v1")
operator_test(external_json io/test_external_json.cpp)
set(external_inputs "${CMAKE_CURRENT_BINARY_DIR}/external-inputs")
add_custom_target(external_fixtures
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/io/external_fixtures.py" "${external_inputs}"
    VERBATIM)
add_dependencies(external_json external_fixtures)
target_compile_definitions(external_json PRIVATE UVLAS_EXTERNAL_INPUTS="${external_inputs}"
    UVLAS_OBSERVATION_DOCS="${CMAKE_CURRENT_SOURCE_DIR}/../docs/verification/IM-06"
    UVLAS_REFERENCE_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/../tests/io/fixtures/r05-dead-traction-v1")
operator_test(pg_trace structure/test_pg_trace.cpp)
operator_test(pg_chart structure/test_pg_chart.cpp)
operator_test(pg_volume_gram structure/test_pg_volume_gram.cpp)
operator_test(pg_laminate structure/test_pg_laminate.cpp)
operator_test(pg_material structure/test_pg_material.cpp)
operator_test(pg_transfer coupled/test_pg_transfer.cpp)
operator_test(pg_plate_action structure/test_pg_plate_action.cpp)
operator_test(pg_dynamics structure/test_pg_dynamics.cpp)
operator_test(pg_wing coupled/test_pg_wing.cpp)
operator_test(gmsh io/test_gmsh.cpp)
operator_test(gmsh_si io/test_gmsh_si.cpp)
set(gmsh_inputs "${CMAKE_CURRENT_BINARY_DIR}/gmsh-inputs")
add_custom_target(gmsh_fixtures
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/io/gmsh_fixtures.py" "${gmsh_inputs}"
    VERBATIM)
add_dependencies(gmsh gmsh_fixtures)
add_dependencies(gmsh_si gmsh_fixtures)
target_compile_definitions(gmsh_si PRIVATE UVLAS_GMSH_INPUTS="${gmsh_inputs}"
    UVLAS_REFERENCE_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/../tests/io/fixtures/r05-dead-traction-v1")
target_compile_definitions(gmsh PRIVATE UVLAS_GMSH_INPUTS="${gmsh_inputs}"
    UVLAS_REFERENCE_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/../tests/io/fixtures/r05-dead-traction-v1")
operator_test(static_j1 coupled/test_static_j1.cpp)
operator_test(pg_motion coupled/test_pg_motion.cpp)
operator_test(transient_j1 coupled/test_transient_j1.cpp)
operator_test(step_linearization coupled/test_step_linearization.cpp)
operator_test(advance_j1 coupled/test_advance_j1.cpp)
operator_test(parent_replay coupled/test_parent_replay.cpp)
operator_test(pg_equilibrium structure/test_pg_equilibrium.cpp)
operator_test(wing_tangent aero/test_wing_tangent.cpp)
operator_test(nastran io/test_nastran.cpp)
operator_test(nastran_material io/test_nastran_material.cpp)
set(nastran_inputs "${CMAKE_CURRENT_BINARY_DIR}/nastran-inputs")
add_custom_target(nastran_fixtures
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/io/nastran_fixtures.py" "${nastran_inputs}"
    VERBATIM)
add_dependencies(nastran nastran_fixtures)
add_dependencies(nastran_material nastran_fixtures)
target_compile_definitions(nastran_material PRIVATE UVLAS_DECK_INPUTS="${nastran_inputs}"
    UVLAS_REFERENCE_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/../tests/io/fixtures/r05-dead-traction-v1")
target_compile_definitions(nastran PRIVATE UVLAS_DECK_INPUTS="${nastran_inputs}"
    UVLAS_REFERENCE_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/../tests/io/fixtures/r05-dead-traction-v1")
operator_test(execution numeric/test_execution.cpp)
operator_test(gmres numeric/test_gmres.cpp)
operator_test(pg_stiffness structure/test_pg_stiffness.cpp)
operator_test(wake_growth aero/test_wake.cpp)
operator_test(material_birth aero/test_material_birth.cpp)
operator_test(static_plate io/test_static_plate.cpp)
set(static_plate_inputs "${CMAKE_CURRENT_BINARY_DIR}/plate-inputs")
add_custom_target(static_plate_fixtures
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/io/static_plate_fixtures.py" "${static_plate_inputs}"
    VERBATIM)
add_dependencies(static_plate static_plate_fixtures)
target_compile_definitions(static_plate PRIVATE UVLAS_PLATE_INPUTS="${static_plate_inputs}")
operator_test(flutter_loads io/test_flutter_loads.cpp)
operator_test(flutter_conjugates io/test_flutter_conjugates.cpp)
operator_test(flutter_scan_chunk io/test_flutter_scan_chunk.cpp)
add_dependencies(flutter_scan_chunk static_plate_fixtures)
target_compile_definitions(flutter_scan_chunk PRIVATE UVLAS_PLATE_INPUTS="${static_plate_inputs}")
operator_test(static_newton coupled/test_static_newton.cpp)
operator_test(static_policy io/test_static_policy.cpp)
operator_test(pg_positive structure/test_pg_positive.cpp)
operator_test(pg_plate_integration structure/test_pg_plate_integration.cpp)
operator_test(unsteady aero/test_unsteady.cpp)
operator_test(unsteady_tangent aero/test_unsteady_tangent.cpp)

operator_test(static_numerics io/test_static_numerics.cpp)
set(static_numerics_inputs "${CMAKE_CURRENT_BINARY_DIR}/numerics-inputs")
add_custom_target(static_numerics_fixtures
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/io/static_numerics_fixtures.py" "${static_plate_inputs}" "${static_numerics_inputs}"
    VERBATIM)
add_dependencies(static_numerics_fixtures static_plate_fixtures)
add_dependencies(static_numerics static_numerics_fixtures)
target_compile_definitions(static_numerics PRIVATE UVLAS_NUMERICS_INPUTS="${static_numerics_inputs}")
operator_test(static_input io/test_static_input.cpp)
add_dependencies(static_input static_numerics_fixtures)
target_compile_definitions(static_input PRIVATE UVLAS_PLATE_INPUTS="${static_plate_inputs}"
    UVLAS_NUMERICS_INPUTS="${static_numerics_inputs}"
    UVLAS_R05_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/../tests/io/fixtures/r05-dead-traction-v1")
operator_test(free_wake aero/test_free_wake.cpp)

add_executable(uvlas_cli app/cli.cpp)
target_link_libraries(uvlas_cli PRIVATE uvlas_operators)
set_target_properties(uvlas_cli PROPERTIES OUTPUT_NAME uvlas)

if(UVLAS_OPERATOR_PYTHON)
    find_package(Python3 3.12 EXACT REQUIRED COMPONENTS Interpreter Development.Module NumPy)
    if(Python3_NumPy_VERSION VERSION_LESS 2 OR NOT Python3_NumPy_VERSION VERSION_LESS 3)
        message(FATAL_ERROR "The Python binding requires NumPy 2.x")
    endif()
    set(PYBIND11_FINDPYTHON ON)
    find_package(pybind11 3.1.0 EXACT CONFIG REQUIRED)
    set_target_properties(uvlas_operators PROPERTIES POSITION_INDEPENDENT_CODE ON)
    pybind11_add_module(uvlas_python MODULE NO_EXTRAS app/python.cpp app/python_snapshot.cpp)
    target_link_libraries(uvlas_python PRIVATE uvlas_operators)
    set_target_properties(uvlas_python PROPERTIES OUTPUT_NAME uvlas)
    pybind11_add_module(_restart_probe MODULE NO_EXTRAS app/test_restart_probe.cpp)
    target_link_libraries(_restart_probe PRIVATE uvlas_operators)
    set_target_properties(_restart_probe PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-modules")
    add_dependencies(_restart_probe uvlas_python schema_fixtures)
    add_test(NAME python_case_restart COMMAND "${Python3_EXECUTABLE}" -I -B
        "${CMAKE_CURRENT_SOURCE_DIR}/app/test_case_restart.py" $<TARGET_FILE_DIR:uvlas_python>
        $<TARGET_FILE_DIR:_restart_probe> "${schema_inputs}/structural_static.json")
endif()
add_dependencies(uvlas_cli schema_fixtures)
add_dependencies(endpoint_history uvlas_cli)
add_test(NAME flutter_process COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/io/flutter_process.py" $<TARGET_FILE:critical_intervals>)
add_test(NAME flutter_group_process COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/io/flutter_group_process.py" $<TARGET_FILE:static_plate>
    "${static_plate_inputs}")
add_test(NAME endpoint_process COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/coupled/endpoint_process.py" $<TARGET_FILE:endpoint_history>
    $<TARGET_FILE:uvlas_cli> "${schema_inputs}/coupled_transient.json")
add_test(NAME flutter_mode_process COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/io/flutter_mode_process.py" $<TARGET_FILE:static_plate>)
add_test(NAME prescribed_process COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/io/prescribed_process.py" $<TARGET_FILE:static_plate>)
add_test(NAME material_endpoint_process COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/coupled/endpoint_process.py" $<TARGET_FILE:endpoint_history>
    $<TARGET_FILE:uvlas_cli> "${schema_inputs}/coupled_transient.json" material)
add_test(NAME catalog_cli COMMAND "${Python3_EXECUTABLE}" -I -B
    "${CMAKE_CURRENT_SOURCE_DIR}/app/test_catalog.py" $<TARGET_FILE:uvlas_cli> "${schema_inputs}")
if(UVLAS_OPERATOR_PYTHON)
    add_test(NAME catalog_parity COMMAND "${Python3_EXECUTABLE}" -I -B
        "${CMAKE_CURRENT_SOURCE_DIR}/app/test_catalog.py" $<TARGET_FILE:uvlas_cli>
        "${schema_inputs}" $<TARGET_FILE_DIR:uvlas_python>)
    add_test(NAME python_snapshot COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/app/test_python_snapshot.py")
    set_tests_properties(python_snapshot PROPERTIES ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:uvlas_python>")
endif()

add_dependencies(uvlas_cli static_plate_fixtures)
add_test(NAME prepare_cli COMMAND "${Python3_EXECUTABLE}" -I -B
    "${CMAKE_CURRENT_SOURCE_DIR}/app/test_prepare.py" $<TARGET_FILE:uvlas_cli> "${static_plate_inputs}")
if(UVLAS_OPERATOR_PYTHON)
    add_test(NAME prepare_parity COMMAND "${Python3_EXECUTABLE}" -I -B
        "${CMAKE_CURRENT_SOURCE_DIR}/app/test_prepare.py" $<TARGET_FILE:uvlas_cli>
        "${static_plate_inputs}" $<TARGET_FILE_DIR:uvlas_python>)
    add_test(NAME flutter_resume_process COMMAND "${Python3_EXECUTABLE}" -I -B
        "${CMAKE_CURRENT_SOURCE_DIR}/app/test_flutter_resume.py" $<TARGET_FILE:static_plate>
        $<TARGET_FILE:uvlas_cli> "${static_plate_inputs}" $<TARGET_FILE_DIR:uvlas_python>)
    add_test(NAME run_parity COMMAND "${Python3_EXECUTABLE}" -I -B
        "${CMAKE_CURRENT_SOURCE_DIR}/app/test_run.py" $<TARGET_FILE:uvlas_cli>
        "${static_plate_inputs}" $<TARGET_FILE_DIR:uvlas_python>)
else()
    add_test(NAME flutter_resume_process COMMAND "${Python3_EXECUTABLE}" -I -B
        "${CMAKE_CURRENT_SOURCE_DIR}/app/test_flutter_resume.py" $<TARGET_FILE:static_plate>
        $<TARGET_FILE:uvlas_cli> "${static_plate_inputs}")
    add_test(NAME run_cli COMMAND "${Python3_EXECUTABLE}" -I -B
        "${CMAKE_CURRENT_SOURCE_DIR}/app/test_run.py" $<TARGET_FILE:uvlas_cli> "${static_plate_inputs}")
endif()

operator_test(checked_case io/test_checked_case.cpp)
target_compile_definitions(checked_case PRIVATE
    UVLAS_REFERENCE_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/../tests/io/fixtures/r05-dead-traction-v1")

operator_test(traction_plate io/test_traction_plate.cpp)
target_sources(traction_plate PRIVATE io/test_traction_probes.cpp io/test_traction_mode.cpp)
target_compile_definitions(traction_plate PRIVATE UVLAS_SCHEMA_INPUTS="${schema_inputs}"
    UVLAS_REFERENCE_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/../tests/io/fixtures/r05-dead-traction-v1")
set(traction_inputs "${CMAKE_CURRENT_BINARY_DIR}/traction-inputs")
add_custom_target(traction_fixtures
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/io/traction_fixtures.py" "${schema_inputs}" "${traction_inputs}"
    VERBATIM)
add_dependencies(traction_fixtures schema_fixtures)
add_dependencies(traction_plate traction_fixtures)
target_compile_definitions(traction_plate PRIVATE UVLAS_TRACTION_INPUTS="${traction_inputs}")
