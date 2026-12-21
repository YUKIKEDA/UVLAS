find_package(Catch2 3 CONFIG REQUIRED)

# uvlas_add_test(<name> LABELS <label>... SOURCES <file>... [LIBS <target>...]
#                [TIMEOUT <s>] [TEST_SPEC <Catch2 filter>] [CONFIGURATIONS <configuration>...])
# A test normally runs its entire executable. Labels: unit | property | integration |
# verification | negative, plus the acceptance case it serves (for example V-PG).
function(uvlas_add_test name)
    cmake_parse_arguments(arg "" "TIMEOUT;TEST_SPEC" "LABELS;SOURCES;LIBS;CONFIGURATIONS" ${ARGN})
    if(NOT arg_LABELS OR NOT arg_SOURCES)
        message(FATAL_ERROR "uvlas_add_test(${name}) needs LABELS and SOURCES")
    endif()
    string(REPLACE "." "_" target "uvlas_test_${name}")
    add_executable(${target} ${arg_SOURCES})
    uvlas_configure_target(${target})
    target_link_libraries(${target} PRIVATE Catch2::Catch2WithMain ${arg_LIBS})
    set(configuration_args)
    if(arg_CONFIGURATIONS)
        if(CMAKE_CONFIGURATION_TYPES)
            list(APPEND configuration_args CONFIGURATIONS ${arg_CONFIGURATIONS})
        elseif(NOT CMAKE_BUILD_TYPE IN_LIST arg_CONFIGURATIONS)
            return()
        endif()
    endif()
    # Single-config CTest normally has no -C argument. CONFIGURATIONS there
    # would silently omit even the matching Release test; select at configure time.
    set(test_args)
    if(DEFINED arg_TEST_SPEC)
        list(APPEND test_args "${arg_TEST_SPEC}")
    endif()
    add_test(NAME ${name} COMMAND ${target} ${test_args} ${configuration_args})
    if(NOT arg_TIMEOUT)
        set(arg_TIMEOUT 60)
    endif()
    set_tests_properties(${name} PROPERTIES LABELS "${arg_LABELS}" TIMEOUT ${arg_TIMEOUT})
endfunction()

uvlas_add_test(io.result_documents
    LABELS unit integration negative verification
    SOURCES io/result_documents_test.cpp
    LIBS uvlas_io nlohmann_json::nlohmann_json Boost::hash2)
target_include_directories(uvlas_test_io_result_documents PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.resolved_case_document
    LABELS unit integration negative verification
    SOURCES io/resolved_case_document_test.cpp
    LIBS uvlas_io nlohmann_json::nlohmann_json Boost::hash2)
target_include_directories(uvlas_test_io_resolved_case_document PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.visualization_series
    LABELS unit integration negative verification
    SOURCES io/visualization_series_test.cpp
    LIBS uvlas_io)
target_include_directories(uvlas_test_io_visualization_series PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.observation_file
    LABELS FD-09 V-USE verification negative
    SOURCES io/observation_file_test.cpp
    LIBS uvlas_io nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_io_observation_file PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
target_compile_definitions(uvlas_test_io_observation_file PRIVATE
    UVLAS_STATIC_OBSERVATION_FILE="${PROJECT_SOURCE_DIR}/docs/verification/IM-06/parametric-observations.json"
    UVLAS_STATIC_OBSERVATION_CASE="${PROJECT_SOURCE_DIR}/docs/verification/IM-06/static-observation-case.json")

uvlas_add_test(io.input_scalar
    LABELS unit property negative verification
    SOURCES io/input_scalar_test.cpp
    LIBS uvlas_io Threads::Threads)
uvlas_add_test(io.input_scalar_allocations
    LABELS property negative
    SOURCES io/input_scalar_allocations_test.cpp support/allocation_audit.cpp
    LIBS uvlas_io_audit uvlas::eigen)
uvlas_enable_allocation_audit(uvlas_test_io_input_scalar_allocations)
uvlas_require_audited_dependencies(uvlas_test_io_input_scalar_allocations)

uvlas_add_test(io.input_document
    LABELS unit property negative verification
    SOURCES io/input_document_test.cpp
    LIBS uvlas_io Threads::Threads)
target_include_directories(uvlas_test_io_input_document PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
uvlas_add_test(io.input_document_resources
    LABELS property negative verification
    SOURCES io/input_document_resource_test.cpp
    LIBS uvlas_io_audit uvlas::eigen)
target_include_directories(uvlas_test_io_input_document_resources PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
uvlas_enable_allocation_audit(uvlas_test_io_input_document_resources)
uvlas_require_audited_dependencies(uvlas_test_io_input_document_resources)

uvlas_add_test(io.reference_path
    LABELS unit property negative verification
    SOURCES io/reference_path_test.cpp support/allocation_audit.cpp
    LIBS uvlas_io_audit uvlas::eigen nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_io_reference_path PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
target_compile_definitions(uvlas_test_io_reference_path PRIVATE
    UVLAS_REFERENCE_PATH_FIXTURE="${PROJECT_SOURCE_DIR}/docs/verification/IM-06/reference-snapshot-design-cases.json")
uvlas_enable_allocation_audit(uvlas_test_io_reference_path)
uvlas_require_audited_dependencies(uvlas_test_io_reference_path)

uvlas_add_test(io.reference_file_snapshot
    LABELS unit property negative verification
    SOURCES io/reference_file_snapshot_test.cpp support/allocation_audit.cpp
    LIBS uvlas_io_audit uvlas::eigen)
target_include_directories(uvlas_test_io_reference_file_snapshot PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
uvlas_enable_allocation_audit(uvlas_test_io_reference_file_snapshot)
uvlas_require_audited_dependencies(uvlas_test_io_reference_file_snapshot)

uvlas_add_test(io.nastran_bulk
    LABELS unit integration negative verification
    SOURCES io/nastran_bulk_test.cpp
    LIBS uvlas_io Boost::hash2)
target_include_directories(uvlas_test_io_nastran_bulk PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.nastran_coordinate_cards
    LABELS unit integration negative verification
    SOURCES io/nastran_coordinate_cards_test.cpp
    LIBS uvlas_io Boost::hash2)
target_include_directories(uvlas_test_io_nastran_coordinate_cards PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.nastran_shell_cards
    LABELS unit integration negative verification
    SOURCES io/nastran_shell_cards_test.cpp
    LIBS uvlas_io Boost::hash2)
target_include_directories(uvlas_test_io_nastran_shell_cards PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.nastran_isotropic_shell_cards
    LABELS unit integration negative verification
    SOURCES io/nastran_isotropic_shell_cards_test.cpp
    LIBS uvlas_io Boost::hash2)
target_include_directories(uvlas_test_io_nastran_isotropic_shell_cards PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.nastran_laminate_cards
    LABELS unit integration negative verification
    SOURCES io/nastran_laminate_cards_test.cpp
    LIBS uvlas_io Boost::hash2 nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_io_nastran_laminate_cards PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.nastran_beam_cards
    LABELS unit integration negative verification
    SOURCES io/nastran_beam_cards_test.cpp
    LIBS uvlas_io Boost::hash2)
target_include_directories(uvlas_test_io_nastran_beam_cards PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.nastran_pbeam_cards
    LABELS unit integration negative verification
    SOURCES io/nastran_pbeam_cards_test.cpp
    LIBS uvlas_io Boost::hash2)
target_include_directories(uvlas_test_io_nastran_pbeam_cards PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.gmsh_surface_topology
    LABELS unit integration negative verification
    SOURCES io/gmsh_surface_topology_test.cpp
    LIBS uvlas_io Boost::hash2)
target_include_directories(uvlas_test_io_gmsh_surface_topology PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.external_planar_pg
    LABELS unit integration negative verification
    SOURCES io/external_planar_pg_test.cpp
    LIBS uvlas_io Boost::hash2)
target_include_directories(uvlas_test_io_external_planar_pg PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.external_pg_regional_thickness
    LABELS integration
    SOURCES io/external_pg_regional_thickness_test.cpp
    LIBS uvlas_io Boost::hash2)
target_include_directories(uvlas_test_io_external_pg_regional_thickness PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.gmsh_mesh
    LABELS unit property negative verification
    SOURCES io/gmsh_mesh_test.cpp support/allocation_audit.cpp
    LIBS uvlas_io_audit uvlas::eigen)
target_include_directories(uvlas_test_io_gmsh_mesh PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
uvlas_enable_allocation_audit(uvlas_test_io_gmsh_mesh)
uvlas_require_audited_dependencies(uvlas_test_io_gmsh_mesh)

uvlas_add_test(io.checkpoint_chunk
    LABELS unit property negative verification
    SOURCES io/checkpoint_chunk_test.cpp
    LIBS uvlas_io)
target_include_directories(uvlas_test_io_checkpoint_chunk PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.checkpoint_manifest
    LABELS unit property negative verification
    SOURCES io/checkpoint_manifest_test.cpp io/checkpoint_fingerprints_test.cpp
    LIBS uvlas_io Boost::hash2)
target_include_directories(uvlas_test_io_checkpoint_manifest PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.observation_csv
    LABELS unit property negative verification
    SOURCES io/observation_csv_test.cpp
    LIBS uvlas_io)
target_include_directories(uvlas_test_io_observation_csv PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

if(WIN32 OR CMAKE_SYSTEM_NAME STREQUAL "Linux")
    uvlas_add_test(io.si_catalog_preview
        LABELS IO4-01 FD-10 integration negative verification
        SOURCES io/si_catalog_preview_test.cpp
        LIBS uvlas_app_io nlohmann_json::nlohmann_json)
    target_compile_definitions(uvlas_test_io_si_catalog_preview PRIVATE
        UVLAS_R05_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/io/fixtures/r05-dead-traction-v1")
    uvlas_add_test(io.saved_static_case
        LABELS IO4-01 IO4-05 QA-06 FD-11 integration negative verification
        SOURCES io/saved_static_case_test.cpp
        LIBS uvlas_app_recovery Boost::hash2 nlohmann_json::nlohmann_json)
    target_compile_definitions(uvlas_test_io_saved_static_case PRIVATE
        UVLAS_R05_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/io/fixtures/r05-dead-traction-v1"
        UVLAS_STATIC_OBSERVATION_FILE="${PROJECT_SOURCE_DIR}/docs/verification/IM-06/parametric-observations.json"
        UVLAS_STATIC_OBSERVATION_CASE="${PROJECT_SOURCE_DIR}/docs/verification/IM-06/static-observation-case.json")
    uvlas_add_test(io.checkpoint_publication
        LABELS integration negative verification
        SOURCES io/checkpoint_publication_test.cpp
        LIBS uvlas_io Threads::Threads)
    target_include_directories(uvlas_test_io_checkpoint_publication PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
    uvlas_add_test(io.checkpoint_directory
        LABELS integration negative verification
        SOURCES io/checkpoint_directory_test.cpp
        LIBS uvlas_app_io nlohmann_json::nlohmann_json)
    target_include_directories(uvlas_test_io_checkpoint_directory PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
    target_compile_definitions(uvlas_test_io_checkpoint_directory PRIVATE
        UVLAS_R05_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/io/fixtures/r05-dead-traction-v1")

    add_executable(uvlas_checkpoint_pg_gram_probe io/checkpoint_pg_gram_process.cpp)
    uvlas_configure_target(uvlas_checkpoint_pg_gram_probe)
    target_include_directories(uvlas_checkpoint_pg_gram_probe PRIVATE
        "${PROJECT_SOURCE_DIR}/src/io" "${PROJECT_SOURCE_DIR}/src/structure" "${PROJECT_SOURCE_DIR}/src")
    target_link_libraries(uvlas_checkpoint_pg_gram_probe PRIVATE
        uvlas_coupling Catch2::Catch2 Boost::headers Boost::hash2 Threads::Threads)
    add_test(NAME io.checkpoint_pg_gram_process COMMAND "${CMAKE_COMMAND}"
        "-DPROBE=$<TARGET_FILE:uvlas_checkpoint_pg_gram_probe>"
        "-DWORK_ROOT=${CMAKE_CURRENT_BINARY_DIR}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/io/check_checkpoint_pg_gram_process.cmake")
    set_tests_properties(io.checkpoint_pg_gram_process PROPERTIES
        LABELS "IO4-06;N4-06;QA-06;integration;negative;verification" TIMEOUT 600
        SKIP_REGULAR_EXPRESSION "Actual parallel Gram work is unavailable on this host")

    foreach(variant IN ITEMS A B)
        set(probe "uvlas_checkpoint_runtime_probe_${variant}")
        if(WIN32 AND MSVC)
            # Put the actual observer in the DLL so its UVLAS role is sourced from
            # the DLL under test, rather than from the importing executable.
            set(image "uvlas_checkpoint_runtime_image_${variant}")
            add_library(${image} SHARED io/checkpoint_runtime_process_probe.cpp)
            target_compile_definitions(${image} PRIVATE UVLAS_RUNTIME_PROCESS_DLL)
            add_executable(${probe} io/checkpoint_runtime_process_main.cpp)
            uvlas_configure_target(${probe})
            target_link_libraries(${probe} PRIVATE ${image})
        else()
            set(image ${probe})
            add_executable(${image} io/checkpoint_runtime_process_probe.cpp)
            if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
                if(variant STREQUAL "A")
                    target_compile_options(${image} PRIVATE -fno-pie)
                    target_link_options(${image} PRIVATE -no-pie)
                elseif(TARGET uvlas_python OR CMAKE_POSITION_INDEPENDENT_CODE)
                    # A PIE probe requires linkable PIC dependencies on a non-PIE toolchain.
                    target_compile_options(${image} PRIVATE -fPIE)
                    target_link_options(${image} PRIVATE -pie)
                endif()
            endif()
        endif()
        uvlas_configure_target(${image})
        target_include_directories(${image} PRIVATE "${PROJECT_SOURCE_DIR}/src/io" "${PROJECT_SOURCE_DIR}/src")
        target_link_libraries(${image} PRIVATE uvlas_coupling uvlas_numerics Boost::hash2 Threads::Threads)
        target_compile_definitions(${image} PRIVATE UVLAS_RUNTIME_PROCESS_MARKER="UVLAS runtime probe ${variant}")
    endforeach()
    add_test(NAME io.checkpoint_runtime_process COMMAND "${CMAKE_COMMAND}"
        "-DPROBE=$<TARGET_FILE:uvlas_checkpoint_runtime_probe_A>"
        "-DVARIANT=$<TARGET_FILE:uvlas_checkpoint_runtime_probe_B>"
        "-DWORK_ROOT=${CMAKE_CURRENT_BINARY_DIR}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/io/check_checkpoint_runtime_process.cmake")
    set_tests_properties(io.checkpoint_runtime_process PROPERTIES
        LABELS "IO4-06;N4-06;QA-06;integration;negative;verification" TIMEOUT 120
        SKIP_REGULAR_EXPRESSION "Runtime image process probe architecture is unsupported")
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        add_executable(uvlas_checkpoint_runtime_canonical_plt io/checkpoint_runtime_canonical_plt.cpp)
        uvlas_configure_target(uvlas_checkpoint_runtime_canonical_plt)
        target_compile_options(uvlas_checkpoint_runtime_canonical_plt PRIVATE -fno-pie)
        target_link_options(uvlas_checkpoint_runtime_canonical_plt PRIVATE -no-pie)
        target_include_directories(uvlas_checkpoint_runtime_canonical_plt PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
        target_link_libraries(uvlas_checkpoint_runtime_canonical_plt PRIVATE uvlas_io)
        add_test(NAME io.checkpoint_runtime_canonical_plt COMMAND uvlas_checkpoint_runtime_canonical_plt)
        set_tests_properties(io.checkpoint_runtime_canonical_plt PROPERTIES
            LABELS "IO4-06;QA-06;integration;negative;verification" SKIP_RETURN_CODE 77 TIMEOUT 20)
    endif()
endif()

if(WIN32 OR CMAKE_SYSTEM_NAME STREQUAL "Linux")
    uvlas_add_test(io.reference_input
        LABELS integration property negative verification
        SOURCES io/reference_input_test.cpp
        LIBS uvlas_coupling nlohmann_json::nlohmann_json)
    target_include_directories(uvlas_test_io_reference_input PRIVATE
        "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/src/io")

    uvlas_add_test(io.gmsh_shell_reference_set
        LABELS integration negative verification
        SOURCES io/gmsh_shell_reference_set_test.cpp
        LIBS uvlas_coupling nlohmann_json::nlohmann_json Boost::hash2)
    target_include_directories(uvlas_test_io_gmsh_shell_reference_set PRIVATE
        "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/src/io")

    uvlas_add_test(io.gmsh_case_support_boundary
        LABELS integration negative verification
        SOURCES io/gmsh_case_support_boundary_test.cpp
        LIBS uvlas_coupling nlohmann_json::nlohmann_json Boost::hash2)
    target_include_directories(uvlas_test_io_gmsh_case_support_boundary PRIVATE
        "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/src/io")

    set(external_shell_cross_format_timeout "$<IF:$<CONFIG:Debug>,300,60>")
    if(MSVC)
        # The cross-format, SPCADD and material recovery cases all prepare exact PG data.
        set(external_shell_cross_format_timeout "$<IF:$<CONFIG:Debug>,1200,300>")
    elseif(WIN32)
        set(external_shell_cross_format_timeout "$<IF:$<CONFIG:Debug>,450,60>")
    endif()
    uvlas_add_test(io.external_shell_cross_format
        LABELS integration negative verification V-USE
        TIMEOUT ${external_shell_cross_format_timeout}
        SOURCES io/external_shell_cross_format_test.cpp ../src/app/compare_static_observation.cpp
        LIBS uvlas_coupling nlohmann_json::nlohmann_json Boost::hash2 Boost::multiprecision)
    target_include_directories(uvlas_test_io_external_shell_cross_format PRIVATE
        "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/src/io")
    option(UVLAS_VERIFY_R05_DEAD_TRACTION
           "Run the full R-05 dead-traction equilibrium and recovery through all Case routes" OFF)
    if(UVLAS_VERIFY_R05_DEAD_TRACTION)
        target_link_libraries(uvlas_test_io_external_shell_cross_format PRIVATE uvlas_app_io)
        target_compile_definitions(uvlas_test_io_external_shell_cross_format PRIVATE
            UVLAS_R05_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/io/fixtures/r05-dead-traction-v1")
        add_test(NAME io.r05_dead_traction.fixture
            COMMAND uvlas_test_io_external_shell_cross_format "[.r05-fixture]")
        set_tests_properties(io.r05_dead_traction.fixture PROPERTIES
            LABELS "FD-10;IO4-04;R-05;V-USE;integration;verification"
            TIMEOUT 60)
        foreach(route IN ITEMS parametric gmsh nastran)
            add_test(NAME io.r05_dead_traction.${route}
                COMMAND uvlas_test_io_external_shell_cross_format "[.r05-${route}]")
            set_tests_properties(io.r05_dead_traction.${route} PROPERTIES
                LABELS "FD-10;IO4-04;R-05;V-USE;integration;verification"
                TIMEOUT 7200)
        endforeach()
    endif()
    add_test(NAME io.external_shell_cross_format.exact_sidecar
        COMMAND uvlas_test_io_external_shell_cross_format "[.exact-sidecar]")
    set_tests_properties(io.external_shell_cross_format.exact_sidecar PROPERTIES
        LABELS "V-USE;integration;negative;verification"
        TIMEOUT "$<IF:$<CONFIG:Debug>,300,60>")
    add_test(NAME io.external_case_chart
        COMMAND uvlas_test_io_external_shell_cross_format "[.external-case-chart]")
    set(external_case_chart_timeout "$<IF:$<CONFIG:Debug>,300,120>")
    if(MSVC)
        # Both authenticated chart routes exercise component or joint preparation.
        set(external_case_chart_timeout "$<IF:$<CONFIG:Debug>,1200,120>")
    endif()
    set_tests_properties(io.external_case_chart PROPERTIES
        LABELS "V-USE;V-PG;integration;negative;verification"
        TIMEOUT ${external_case_chart_timeout})
endif()

if(WIN32)
    uvlas_add_test(io.windows_reference_root
        LABELS unit property negative verification
        SOURCES io/windows_reference_root_test.cpp
        LIBS uvlas_io)
    target_include_directories(uvlas_test_io_windows_reference_root PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    uvlas_add_test(io.linux_reference_root
        LABELS unit property negative verification
        SOURCES io/linux_reference_root_test.cpp
        LIBS uvlas_io)
    target_include_directories(uvlas_test_io_linux_reference_root PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
endif()

foreach(case IN ITEMS version help missing-option unknown-option extra-option)
    add_test(NAME cli.${case}
        COMMAND "${CMAKE_COMMAND}"
            "-DUVLAS_EXECUTABLE=$<TARGET_FILE:uvlas_cli>"
            "-DCASE=${case}"
            "-DEXPECTED_VERSION=${UVLAS_VERSION}"
            "-DEXPECTED_CONFIGURATION=$<CONFIG>"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/check_cli.cmake")
    set_tests_properties(cli.${case} PROPERTIES TIMEOUT 10 LABELS "integration")
endforeach()

# IO4-01: CLI success requires both complete schema validation and reference closure.
add_test(NAME cli.validate
    COMMAND "${CMAKE_COMMAND}"
        "-DUVLAS_EXECUTABLE=$<TARGET_FILE:uvlas_cli>"
        "-DCASE_EXAMPLES=${PROJECT_SOURCE_DIR}/docs/specs/foundation/case-schema-examples.json"
        "-DCASE_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}/cli-validate-$<CONFIG>"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/check_cli_validate.cmake")
set_tests_properties(cli.validate PROPERTIES TIMEOUT 30 LABELS "integration")

add_test(NAME cli.inspect
    COMMAND "${CMAKE_COMMAND}"
        "-DUVLAS_EXECUTABLE=$<TARGET_FILE:uvlas_cli>"
        "-DCASE_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}/cli-inspect-$<CONFIG>"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/check_cli_inspect.cmake")
set_tests_properties(cli.inspect PROPERTIES TIMEOUT 30 LABELS "integration")

find_package(Python3 3.10 REQUIRED COMPONENTS Interpreter)
add_executable(uvlas_test_io_curved_visualization io/curved_visualization_test.cpp)
uvlas_configure_target(uvlas_test_io_curved_visualization)
target_include_directories(uvlas_test_io_curved_visualization PRIVATE
    "${PROJECT_SOURCE_DIR}/src/io" "${PROJECT_SOURCE_DIR}/src/structure")
target_link_libraries(uvlas_test_io_curved_visualization PRIVATE
    Catch2::Catch2WithMain uvlas_io uvlas_structure Boost::multiprecision)
add_test(NAME io.curved_visualization COMMAND "${Python3_EXECUTABLE}" -I
    "${CMAKE_CURRENT_SOURCE_DIR}/io/check_curved_visualization.py" "$<TARGET_FILE:uvlas_test_io_curved_visualization>")
set_tests_properties(io.curved_visualization PROPERTIES TIMEOUT 60
    LABELS "integration;verification;IO4-05;V-MAT;V-USE")

if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    add_test(NAME cli.read_interrupt
        COMMAND "${Python3_EXECUTABLE}" -I "${PROJECT_SOURCE_DIR}/tests/python/test_read_interrupt.py"
            "$<TARGET_FILE:uvlas_cli>" "${PROJECT_SOURCE_DIR}/docs/specs/foundation/case-schema-examples.json")
    set_tests_properties(cli.read_interrupt PROPERTIES TIMEOUT 90 LABELS "integration;negative;IO4-01")
endif()

add_test(NAME tools.trace
    COMMAND "${Python3_EXECUTABLE}" -m unittest tools.qa.trace_test)
set_tests_properties(tools.trace PROPERTIES TIMEOUT 30 LABELS "unit;verification"
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}" ENVIRONMENT "PYTHONUTF8=1")
add_test(NAME qa.numeric_canary
    COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tools/qa/results.py" check
        --case numeric-canary --run "$<TARGET_FILE:uvlas_numeric_canary>")
set_tests_properties(qa.numeric_canary PROPERTIES TIMEOUT 120 LABELS "verification")

add_test(NAME cli.build_info COMMAND uvlas_cli --build-info)
set_tests_properties(cli.build_info PROPERTIES TIMEOUT 10 LABELS "integration"
    PASS_REGULAR_EXPRESSION "\"schema\": \"uvlas.build-info/1\".*\"commit\": \"[0-9a-f]+\".*\"platform_key\": \"[a-z0-9.-]+\".*\"eigen\": \"5\\.0\\.1\"")

uvlas_add_test(toolchain.pinned_dependencies
    LABELS unit
    SOURCES toolchain/pinned_dependencies_test.cpp
    LIBS uvlas::eigen Spectra::Spectra Boost::multiprecision Boost::hash2
         nlohmann_json::nlohmann_json)
target_compile_definitions(uvlas_test_toolchain_pinned_dependencies PRIVATE
    UVLAS_MANIFEST_PATH="${PROJECT_SOURCE_DIR}/vcpkg.json")

# Isolate injected allocation failures from the test runner and exercise
# optional-NRVO-disabled MSVC Debug paths through the installed JSON package.
add_executable(uvlas_json_allocation_probe toolchain/json_allocation_probe.cpp)
uvlas_configure_target(uvlas_json_allocation_probe)
target_link_libraries(uvlas_json_allocation_probe PRIVATE nlohmann_json::nlohmann_json)
if(MSVC)
    target_compile_options(uvlas_json_allocation_probe PRIVATE /Zc:nrvo-)
endif()

add_test(NAME toolchain.json_allocation_exceptions
    COMMAND "${Python3_EXECUTABLE}" -m tools.qa.json_allocation_probe_test
        --probe "$<TARGET_FILE:uvlas_json_allocation_probe>")
set_tests_properties(toolchain.json_allocation_exceptions PROPERTIES
    TIMEOUT 180 LABELS "negative;verification"
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}" ENVIRONMENT "PYTHONUTF8=1")

uvlas_add_test(toolchain.linear_algebra
    LABELS unit verification
    SOURCES toolchain/linear_algebra_test.cpp
    LIBS uvlas::eigen)
uvlas_add_test(toolchain.arnoldi
    LABELS unit verification
    SOURCES toolchain/arnoldi_test.cpp
    LIBS uvlas::eigen Spectra::Spectra)
uvlas_add_test(toolchain.precise_arithmetic
    LABELS unit verification
    SOURCES toolchain/precise_arithmetic_test.cpp
    LIBS Boost::multiprecision Boost::hash2)

add_test(NAME toolchain.third_party_notices
    COMMAND "${CMAKE_COMMAND}"
        "-DSHARE_DIR=${UVLAS_THIRD_PARTY_SHARE}"
        "-DNOTICES_DIR=${UVLAS_THIRD_PARTY_NOTICES}"
        "-DBUILD_BENCHMARKS=${UVLAS_BUILD_BENCHMARKS}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/toolchain/check_notices.cmake")
set_tests_properties(toolchain.third_party_notices PROPERTIES TIMEOUT 10 LABELS "integration")

add_test(NAME toolchain.notice_configuration
    COMMAND "${CMAKE_COMMAND}"
        "-DSOURCE_ROOT=${PROJECT_SOURCE_DIR}"
        "-DBINARY_ROOT=${CMAKE_CURRENT_BINARY_DIR}"
        "-DDEPENDENCY_PREFIX=${VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}"
        "-DTRIPLET=${VCPKG_TARGET_TRIPLET}"
        "-DCXX_COMPILER=${CMAKE_CXX_COMPILER}"
        "-DPYTHON_EXECUTABLE=${Python3_EXECUTABLE}"
        "-DCTEST_COMMAND=${CMAKE_CTEST_COMMAND}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/toolchain/check_notice_configuration.cmake")
set_tests_properties(toolchain.notice_configuration PROPERTIES TIMEOUT 180 LABELS "integration;negative")

uvlas_add_test(core.failure
    LABELS unit negative
    SOURCES core/failure_test.cpp
    LIBS uvlas_core)
uvlas_add_test(core.error_certificate
    LABELS unit negative
    SOURCES core/error_certificate_test.cpp
    LIBS uvlas_core)

uvlas_add_test(aero.exact_triangle_predicates
    LABELS unit property negative verification V-AERO
    SOURCES aero/exact_triangle_predicates_test.cpp
    LIBS uvlas_aero Boost::multiprecision Threads::Threads)
target_include_directories(uvlas_test_aero_exact_triangle_predicates
    PRIVATE "${PROJECT_SOURCE_DIR}/src")

uvlas_add_test(aero.exact_triangle_allocations
    LABELS property negative verification
    SOURCES aero/exact_triangle_allocations_test.cpp support/allocation_audit.cpp
    LIBS uvlas_aero_audit uvlas::eigen Boost::headers)
target_include_directories(uvlas_test_aero_exact_triangle_allocations
    PRIVATE "${PROJECT_SOURCE_DIR}/src")
uvlas_enable_allocation_audit(uvlas_test_aero_exact_triangle_allocations)
uvlas_require_audited_dependencies(uvlas_test_aero_exact_triangle_allocations)

uvlas_add_test(aero.exact_triangle_resources
    LABELS property negative verification
    SOURCES aero/exact_triangle_resource_test.cpp
    LIBS uvlas_aero_audit Boost::headers)
target_include_directories(uvlas_test_aero_exact_triangle_resources
    PRIVATE "${PROJECT_SOURCE_DIR}/src")
uvlas_enable_allocation_audit(uvlas_test_aero_exact_triangle_resources)
uvlas_require_audited_dependencies(uvlas_test_aero_exact_triangle_resources)

uvlas_add_test(aero.geometry_snapshot
    LABELS unit property negative verification V-AERO
    SOURCES aero/geometry_snapshot_test.cpp
    LIBS uvlas_aero Boost::multiprecision Threads::Threads)
target_include_directories(uvlas_test_aero_geometry_snapshot
    PRIVATE "${PROJECT_SOURCE_DIR}/src")
uvlas_add_test(aero.geometry_snapshot_resources
    LABELS property negative verification V-AERO
    SOURCES aero/geometry_snapshot_resources_test.cpp
    LIBS uvlas_aero_audit Boost::headers)
target_include_directories(uvlas_test_aero_geometry_snapshot_resources
    PRIVATE "${PROJECT_SOURCE_DIR}/src")
uvlas_enable_allocation_audit(uvlas_test_aero_geometry_snapshot_resources)
uvlas_require_audited_dependencies(uvlas_test_aero_geometry_snapshot_resources)

uvlas_add_test(aero.local_geometry_packet
    LABELS unit property negative verification V-AERO
    SOURCES aero/local_geometry_packet_test.cpp
    LIBS uvlas_aero Boost::multiprecision Threads::Threads)
target_include_directories(uvlas_test_aero_local_geometry_packet
    PRIVATE "${PROJECT_SOURCE_DIR}/src")
uvlas_add_test(aero.local_geometry_packet_resources
    LABELS property negative verification V-AERO
    SOURCES aero/local_geometry_packet_resources_test.cpp
    LIBS uvlas_aero_audit Boost::headers)
target_include_directories(uvlas_test_aero_local_geometry_packet_resources
    PRIVATE "${PROJECT_SOURCE_DIR}/src")
uvlas_enable_allocation_audit(uvlas_test_aero_local_geometry_packet_resources)
uvlas_require_audited_dependencies(uvlas_test_aero_local_geometry_packet_resources)

uvlas_add_test(core.checked_dimensions
    LABELS unit negative
    SOURCES core/checked_dimensions_test.cpp
    LIBS uvlas_core)
uvlas_add_test(core.resource_plan
    LABELS unit negative
    SOURCES core/resource_plan_test.cpp
    LIBS uvlas_core)

add_test(NAME core.identifier_compilation
    COMMAND "${CMAKE_COMMAND}"
        -S "${CMAKE_CURRENT_SOURCE_DIR}/core/identifier_compile"
        -B "${CMAKE_CURRENT_BINARY_DIR}/identifier-compile-$<CONFIG>"
        "-DPROJECT_INCLUDE=${PROJECT_SOURCE_DIR}/include"
        "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}")
set_tests_properties(core.identifier_compilation PROPERTIES TIMEOUT 120 LABELS "negative")

uvlas_add_test(core.instrumentation LABELS unit integration negative
    SOURCES core/instrumentation_test.cpp LIBS uvlas_core nlohmann_json::nlohmann_json)
uvlas_add_test(core.allocation_audit LABELS property negative
    SOURCES core/allocation_audit_test.cpp support/allocation_audit.cpp
    LIBS uvlas_core_audit uvlas::eigen)
uvlas_enable_allocation_audit(uvlas_test_core_allocation_audit)
uvlas_require_audited_dependencies(uvlas_test_core_allocation_audit)
add_executable(uvlas_eigen_allocation_probe core/eigen_allocation_probe.cpp support/allocation_audit.cpp)
uvlas_configure_target(uvlas_eigen_allocation_probe)
uvlas_enable_allocation_audit(uvlas_eigen_allocation_probe)
target_link_libraries(uvlas_eigen_allocation_probe PRIVATE uvlas::eigen)
add_test(NAME core.eigen_allocation_guard COMMAND "${CMAKE_COMMAND}"
    "-DPROBE=$<TARGET_FILE:uvlas_eigen_allocation_probe>"
    -P "${CMAKE_CURRENT_SOURCE_DIR}/core/check_eigen_allocation.cmake")
set_tests_properties(core.eigen_allocation_guard PROPERTIES TIMEOUT 40 LABELS "negative")
add_test(NAME core.audit_configuration COMMAND "${CMAKE_COMMAND}"
    "-DSOURCE=${CMAKE_CURRENT_SOURCE_DIR}/core/audit_configuration"
    "-DBINARY=${CMAKE_CURRENT_BINARY_DIR}/audit-configuration-$<CONFIG>"
    "-DAUDIT_MODULE=${PROJECT_SOURCE_DIR}/cmake/AllocationAudit.cmake"
    "-DCOMPILER=${CMAKE_CXX_COMPILER}"
    -P "${CMAKE_CURRENT_SOURCE_DIR}/core/check_audit_configuration.cmake")
set_tests_properties(core.audit_configuration PROPERTIES TIMEOUT 100 LABELS "negative")

uvlas_add_test(core.state
    LABELS unit negative
    SOURCES core/state_test.cpp
    LIBS uvlas_core Threads::Threads)

add_test(NAME tools.precision_witness_export
    COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tools/qa/export_precision_witness_test.py")
set_tests_properties(tools.precision_witness_export PROPERTIES TIMEOUT 10 LABELS "unit;negative")

add_test(NAME tools.precision_system_export
    COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tools/qa/export_precision_system_test.py")
set_tests_properties(tools.precision_system_export PROPERTIES TIMEOUT 30 LABELS "unit;negative"
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}" ENVIRONMENT "PYTHONUTF8=1")

configure_file(numerics/fixtures/precision-4096-system-v1.json
    "${CMAKE_CURRENT_BINARY_DIR}/precision-4096-system-v1.json" COPYONLY)
uvlas_add_test(numerics.full_precision_control
    LABELS unit verification negative
    SOURCES numerics/full_precision_control_test.cpp
    LIBS Boost::multiprecision Boost::hash2 nlohmann_json::nlohmann_json)
target_compile_definitions(uvlas_test_numerics_full_precision_control PRIVATE
    UVLAS_FULL_PRECISION_FIXTURE="${CMAKE_CURRENT_BINARY_DIR}/precision-4096-system-v1.json")
uvlas_add_test(numerics.foundation_precision_system
    LABELS capacity integration verification negative
    SOURCES numerics/foundation_precision_system_test.cpp
    LIBS uvlas_numerics Boost::multiprecision Boost::hash2 nlohmann_json::nlohmann_json
    CONFIGURATIONS Release
    TIMEOUT 3600)
target_compile_definitions(uvlas_test_numerics_foundation_precision_system PRIVATE
    UVLAS_FULL_PRECISION_FIXTURE="${CMAKE_CURRENT_BINARY_DIR}/precision-4096-system-v1.json")

uvlas_add_test(numerics.linear_validation
    LABELS unit negative verification
    SOURCES numerics/linear_validation_test.cpp
    LIBS uvlas_numerics)
target_include_directories(uvlas_test_numerics_linear_validation PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")

uvlas_add_test(numerics.linear_result
    LABELS unit negative verification
    SOURCES numerics/linear_result_test.cpp
    LIBS uvlas_numerics)
target_include_directories(uvlas_test_numerics_linear_result PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")

uvlas_add_test(numerics.linear_metrics
    LABELS unit negative verification
    SOURCES numerics/linear_metrics_test.cpp
    LIBS uvlas_numerics Boost::multiprecision)
target_include_directories(uvlas_test_numerics_linear_metrics PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")

uvlas_add_test(numerics.foundation_precision_rank
    LABELS integration verification negative
    SOURCES numerics/foundation_precision_rank_test.cpp
    LIBS uvlas_numerics Boost::multiprecision)

uvlas_add_test(numerics.backend_memory
    LABELS unit negative property
    SOURCES numerics/backend_memory_test.cpp support/allocation_audit.cpp
    LIBS uvlas_numerics_audit uvlas::eigen)
target_include_directories(uvlas_test_numerics_backend_memory PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")
uvlas_enable_allocation_audit(uvlas_test_numerics_backend_memory)
uvlas_require_audited_dependencies(uvlas_test_numerics_backend_memory)

uvlas_add_test(numerics.precision
    LABELS unit negative verification
    SOURCES numerics/precision_test.cpp
    LIBS uvlas_numerics Boost::multiprecision nlohmann_json::nlohmann_json)
target_compile_definitions(uvlas_test_numerics_precision PRIVATE
    UVLAS_PRECISION_WITNESS_PATH="${CMAKE_CURRENT_SOURCE_DIR}/numerics/fixtures/precision-4096-row-v1.json")

uvlas_add_test(structure.exact_polynomial
    LABELS unit property negative verification V-PG
    SOURCES structure/exact_polynomial_test.cpp
    LIBS uvlas_structure Boost::multiprecision Threads::Threads nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_structure_exact_polynomial
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")
target_compile_definitions(uvlas_test_structure_exact_polynomial PRIVATE
    UVLAS_EXACT_POLYNOMIAL_FIXTURE=\"${PROJECT_SOURCE_DIR}/tests/structure/fixtures/exact-polynomial-v1.json\")

uvlas_add_test(structure.exact_polynomial_resources
    LABELS property negative verification
    SOURCES structure/exact_polynomial_resource_test.cpp
    LIBS uvlas_structure_audit)
uvlas_enable_allocation_audit(uvlas_test_structure_exact_polynomial_resources)
uvlas_require_audited_dependencies(uvlas_test_structure_exact_polynomial_resources)

uvlas_add_test(structure.pg_graph
    LABELS unit property negative verification V-PG
    SOURCES structure/pg_graph_test.cpp
    LIBS uvlas_structure Boost::multiprecision Threads::Threads nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_structure_pg_graph
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")
target_compile_definitions(uvlas_test_structure_pg_graph PRIVATE
    UVLAS_PG_GRAPH_FIXTURE=\"${PROJECT_SOURCE_DIR}/tests/structure/fixtures/pg-graph-v1.json\")
uvlas_add_test(structure.pg_graph_resources
    LABELS property negative verification V-PG
    SOURCES structure/pg_graph_resource_test.cpp
    LIBS uvlas_structure_audit)
uvlas_enable_allocation_audit(uvlas_test_structure_pg_graph_resources)
uvlas_require_audited_dependencies(uvlas_test_structure_pg_graph_resources)

uvlas_add_test(structure.pg_coefficients
    TIMEOUT 300
    LABELS unit property negative verification V-PG
    SOURCES structure/pg_coefficients_test.cpp structure/pg_coefficients_reference_test.cpp
    LIBS uvlas_structure Boost::multiprecision Threads::Threads nlohmann_json::nlohmann_json)
# The instrumented exact-coefficient test exceeded the ordinary 300-second deadline.
# Keep the normal limit and a separate finite budget for instrumented execution.
if(UVLAS_SANITIZERS AND NOT MSVC)
    set_tests_properties(structure.pg_coefficients PROPERTIES TIMEOUT 900)
endif()
target_include_directories(uvlas_test_structure_pg_coefficients
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")
target_compile_definitions(uvlas_test_structure_pg_coefficients PRIVATE
    UVLAS_PG_COEFFICIENTS_FIXTURE=\"${PROJECT_SOURCE_DIR}/tests/structure/fixtures/pg-coefficients-v1.json\")
uvlas_add_test(structure.pg_coefficients_resources
    LABELS property negative verification V-PG
    SOURCES structure/pg_coefficients_resource_test.cpp
    LIBS uvlas_structure_audit)
target_include_directories(uvlas_test_structure_pg_coefficients_resources
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")
uvlas_enable_allocation_audit(uvlas_test_structure_pg_coefficients_resources)
uvlas_require_audited_dependencies(uvlas_test_structure_pg_coefficients_resources)

uvlas_add_test(numerics.storage LABELS unit negative
    SOURCES numerics/storage_test.cpp LIBS uvlas_numerics)
uvlas_add_test(numerics.eigen_views LABELS integration negative
    SOURCES numerics/eigen_views_test.cpp LIBS uvlas_numerics uvlas::eigen)
target_include_directories(uvlas_test_numerics_eigen_views PRIVATE "${PROJECT_SOURCE_DIR}/src")

add_test(NAME numerics.storage_compilation
    COMMAND "${CMAKE_COMMAND}"
        -S "${CMAKE_CURRENT_SOURCE_DIR}/numerics/borrow_compile"
        -B "${CMAKE_CURRENT_BINARY_DIR}/storage-compile-$<CONFIG>"
        "-DPROJECT_ROOT=${PROJECT_SOURCE_DIR}"
        "-DCMAKE_PREFIX_PATH=${VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}"
        "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}")
set_tests_properties(numerics.storage_compilation PROPERTIES TIMEOUT 120 LABELS "negative")

uvlas_add_test(numerics.sparse_spd
    LABELS unit verification negative
    SOURCES numerics/sparse_spd_test.cpp
    LIBS uvlas_numerics Boost::multiprecision)
target_include_directories(uvlas_test_numerics_sparse_spd PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")

uvlas_add_test(numerics.sparse_triangular
    LABELS unit verification negative
    SOURCES numerics/sparse_triangular_test.cpp
    LIBS uvlas_numerics uvlas::eigen)
target_include_directories(uvlas_test_numerics_sparse_triangular PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")

uvlas_add_test(numerics.sparse_solve
    LABELS unit integration verification negative
    SOURCES numerics/sparse_solve_test.cpp
    LIBS uvlas_numerics Boost::multiprecision)
target_include_directories(uvlas_test_numerics_sparse_solve PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")

uvlas_add_test(numerics.eigen_generalized LABELS unit negative verification
    SOURCES numerics/eigen_generalized_test.cpp LIBS uvlas_numerics Boost::multiprecision)
target_include_directories(uvlas_test_numerics_eigen_generalized PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")

add_test(NAME qa.eigen_generalized
    COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tools/qa/results.py" check
        --case eigen-generalized --run "$<TARGET_FILE:uvlas_eigen_generalized_canary>")
set_tests_properties(qa.eigen_generalized PROPERTIES TIMEOUT 30 LABELS "verification")

uvlas_add_test(numerics.sparse_capacity
    LABELS capacity verification
    SOURCES numerics/sparse_capacity_test.cpp
    LIBS uvlas_numerics)

uvlas_add_test(numerics.sparse_allocation
    LABELS property verification
    SOURCES numerics/sparse_allocation_test.cpp support/allocation_audit.cpp
    LIBS uvlas_numerics_audit uvlas::eigen)
target_include_directories(uvlas_test_numerics_sparse_allocation PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")
uvlas_enable_allocation_audit(uvlas_test_numerics_sparse_allocation)
uvlas_require_audited_dependencies(uvlas_test_numerics_sparse_allocation)

uvlas_add_test(numerics.dense_solve LABELS unit verification negative
 SOURCES numerics/dense_solve_test.cpp LIBS uvlas_numerics Boost::multiprecision)

uvlas_add_test(numerics.eigen_full_phase_audit LABELS property verification
    SOURCES numerics/eigen_full_phase_audit_test.cpp support/allocation_audit.cpp
    LIBS uvlas_numerics_audit uvlas::eigen Boost::headers)
target_include_directories(uvlas_test_numerics_eigen_full_phase_audit PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")
uvlas_enable_allocation_audit(uvlas_test_numerics_eigen_full_phase_audit)
uvlas_require_audited_dependencies(uvlas_test_numerics_eigen_full_phase_audit)

uvlas_add_test(numerics.eigen_full_contract LABELS unit negative verification
    SOURCES numerics/eigen_full_contract_test.cpp LIBS uvlas_numerics)

uvlas_add_test(numerics.eigen_full LABELS unit negative verification
    SOURCES numerics/eigen_full_test.cpp LIBS uvlas_numerics Boost::multiprecision nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_numerics_eigen_full PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")
target_compile_definitions(uvlas_test_numerics_eigen_full PRIVATE
    UVLAS_FULL_FIXTURE_PATH="${PROJECT_SOURCE_DIR}/tests/numerics/fixtures/j1-pg-free-history-24-v1/fixture.json")

uvlas_add_test(numerics.dense_contract LABELS unit negative verification
 SOURCES numerics/dense_contract_test.cpp LIBS uvlas_numerics)

uvlas_add_test(numerics.dense_allocations LABELS property verification
 SOURCES numerics/dense_allocations_test.cpp support/allocation_audit.cpp
 LIBS uvlas_numerics_audit uvlas::eigen)
uvlas_enable_allocation_audit(uvlas_test_numerics_dense_allocations)
uvlas_require_audited_dependencies(uvlas_test_numerics_dense_allocations)

uvlas_add_test(numerics.eigen_arnoldi_allocations LABELS unit negative verification
    SOURCES numerics/eigen_arnoldi_allocations_test.cpp support/allocation_audit.cpp
    LIBS uvlas_numerics_audit uvlas::eigen Spectra::Spectra)
target_include_directories(uvlas_test_numerics_eigen_arnoldi_allocations PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")
uvlas_enable_allocation_audit(uvlas_test_numerics_eigen_arnoldi_allocations)
uvlas_require_audited_dependencies(uvlas_test_numerics_eigen_arnoldi_allocations)
uvlas_add_test(numerics.eigen_arnoldi LABELS unit negative verification
    SOURCES numerics/eigen_arnoldi_test.cpp LIBS uvlas_numerics uvlas::eigen Spectra::Spectra Boost::multiprecision nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_numerics_eigen_arnoldi PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")
target_compile_definitions(uvlas_test_numerics_eigen_arnoldi PRIVATE
    UVLAS_ARNOLDI_REFERENCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/numerics/fixtures/j1-pg-free-history-24-v1")
uvlas_add_test(numerics.gmres_contract LABELS unit negative verification
    SOURCES numerics/gmres_contract_test.cpp LIBS uvlas_numerics Boost::multiprecision)
uvlas_add_test(numerics.gmres_solve LABELS unit verification
    SOURCES numerics/gmres_solve_test.cpp LIBS uvlas_numerics)
target_include_directories(uvlas_test_numerics_gmres_solve PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")
uvlas_add_test(numerics.gmres_residual LABELS unit negative verification
    SOURCES numerics/gmres_residual_test.cpp LIBS uvlas_numerics Boost::multiprecision)
target_include_directories(uvlas_test_numerics_gmres_residual PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")
uvlas_add_test(numerics.gmres_allocations LABELS unit negative verification
    SOURCES numerics/gmres_allocations_test.cpp support/allocation_audit.cpp
    LIBS uvlas_numerics_audit uvlas::eigen)
uvlas_enable_allocation_audit(uvlas_test_numerics_gmres_allocations)
uvlas_require_audited_dependencies(uvlas_test_numerics_gmres_allocations)
uvlas_add_test(numerics.foundation_reference
    LABELS integration verification negative
    SOURCES numerics/foundation_reference_test.cpp
    LIBS uvlas_numerics Boost::multiprecision Boost::hash2 nlohmann_json::nlohmann_json)
target_compile_definitions(uvlas_test_numerics_foundation_reference PRIVATE
    UVLAS_FOUNDATION_REFERENCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/numerics/fixtures/j1-pg-free-history-24-v1")

add_test(NAME tools.foundation_reference
    COMMAND "${Python3_EXECUTABLE}" -m unittest tools.qa.foundation_reference_test)
add_test(NAME tools.foundation_reference_verify
    COMMAND "${Python3_EXECUTABLE}" -m tools.qa.foundation_reference verify
        "${CMAKE_CURRENT_SOURCE_DIR}/numerics/fixtures/j1-pg-free-history-24-v1")
set_tests_properties(tools.foundation_reference tools.foundation_reference_verify
    PROPERTIES WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}" TIMEOUT 30 LABELS "unit;verification;negative")

if(WIN32)
    find_program(UVLAS_PWSH_EXECUTABLE NAMES pwsh REQUIRED)
    add_test(NAME tools.msvc_arguments
        COMMAND "${UVLAS_PWSH_EXECUTABLE}" -NoProfile -File
            "${PROJECT_SOURCE_DIR}/tools/dev/msvc_test.ps1")
    set_tests_properties(tools.msvc_arguments PROPERTIES TIMEOUT 75 LABELS "unit;negative")
endif()

uvlas_add_test(numerics.linear_candidate LABELS unit negative verification
    SOURCES numerics/linear_candidate_test.cpp LIBS uvlas_numerics)
target_include_directories(uvlas_test_numerics_linear_candidate PRIVATE "${PROJECT_SOURCE_DIR}/src/numerics")
uvlas_add_test(numerics.direct_progress LABELS unit negative verification
    SOURCES numerics/direct_progress_test.cpp LIBS uvlas_numerics Boost::multiprecision)

uvlas_add_test(numerics.eigen_common LABELS unit negative verification
    SOURCES numerics/eigen_common_test.cpp LIBS uvlas_numerics)
uvlas_add_test(numerics.eigen_metrics LABELS unit negative verification
    SOURCES numerics/eigen_metrics_test.cpp LIBS uvlas_numerics Boost::multiprecision)
uvlas_add_test(numerics.eigen_action LABELS unit negative verification
    SOURCES numerics/eigen_action_test.cpp LIBS uvlas_numerics)

add_test(NAME qa.eigen_common
    COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tools/qa/results.py" check
        --case eigen-common --run "$<TARGET_FILE:uvlas_eigen_common_canary>")
set_tests_properties(qa.eigen_common PROPERTIES TIMEOUT 30 LABELS "verification")

add_test(NAME qa.eigen_full
    COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tools/qa/results.py" check
        --case eigen-full --run "$<TARGET_FILE:uvlas_eigen_full_canary>")
set_tests_properties(qa.eigen_full PROPERTIES TIMEOUT 30 LABELS "verification")

add_test(NAME qa.eigen_arnoldi
    COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tools/qa/results.py" check
        --case eigen-arnoldi --run "$<TARGET_FILE:uvlas_eigen_arnoldi_canary>")
set_tests_properties(qa.eigen_arnoldi PROPERTIES TIMEOUT 30 LABELS "verification")


uvlas_add_test(structure.pg_integration_partition
    LABELS unit property negative verification V-PG
    SOURCES structure/pg_integration_partition_test.cpp
    LIBS uvlas_structure Boost::multiprecision Threads::Threads nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_structure_pg_integration_partition
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")
target_compile_definitions(uvlas_test_structure_pg_integration_partition PRIVATE
    UVLAS_PG_PARTITION_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/pg-partition-v1.json")
uvlas_add_test(structure.pg_integration_partition_resources
    LABELS property negative verification V-PG
    SOURCES structure/pg_integration_partition_resource_test.cpp
    LIBS uvlas_structure_audit)
target_include_directories(uvlas_test_structure_pg_integration_partition_resources
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")
uvlas_enable_allocation_audit(uvlas_test_structure_pg_integration_partition_resources)
uvlas_require_audited_dependencies(uvlas_test_structure_pg_integration_partition_resources)

uvlas_add_test(structure.pg_rank_preparation
    LABELS property negative verification V-PG
    TIMEOUT 120
    SOURCES structure/pg_rank_preparation_test.cpp
    LIBS uvlas_structure Threads::Threads)
uvlas_add_test(structure.pg_rank_preparation_resources
    LABELS property negative verification V-PG
    SOURCES structure/pg_rank_preparation_resource_test.cpp
    LIBS uvlas_structure_audit)
uvlas_enable_allocation_audit(uvlas_test_structure_pg_rank_preparation_resources)
uvlas_require_audited_dependencies(uvlas_test_structure_pg_rank_preparation_resources)

uvlas_add_test(structure.pg_reference_geometry
    LABELS unit property negative verification V-PG
    TIMEOUT 180
    TEST_SPEC "~[pg-r4-reference]~[pg-r5-integrals]~[pg-r5-sides]"
    SOURCES structure/pg_reference_geometry_test.cpp
    LIBS uvlas_structure Boost::multiprecision)
target_include_directories(uvlas_test_structure_pg_reference_geometry
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")
set(pg_reference_timeout "$<IF:$<CONFIG:Debug>,360,180>")
if(UVLAS_SANITIZERS)
    set(pg_reference_timeout 600)
endif()
set_tests_properties(structure.pg_reference_geometry PROPERTIES TIMEOUT ${pg_reference_timeout})
foreach(series IN ITEMS r4-reference r5-integrals r5-sides)
    set(test_name structure.pg_reference_geometry.${series})
    add_test(NAME ${test_name} COMMAND uvlas_test_structure_pg_reference_geometry "[pg-${series}]")
    set_tests_properties(${test_name} PROPERTIES
        LABELS "property;verification;V-PG" TIMEOUT ${pg_reference_timeout})
endforeach()

uvlas_add_test(structure.pg_flat_sparse_tangent
    LABELS unit negative verification R-05
    SOURCES structure/pg_flat_sparse_tangent_test.cpp
    LIBS uvlas_structure)
target_include_directories(uvlas_test_structure_pg_flat_sparse_tangent PRIVATE
    "${PROJECT_SOURCE_DIR}/src/structure")

uvlas_add_test(structure.pg_flat_correction
    LABELS unit negative verification R-05
    SOURCES structure/pg_flat_correction_test.cpp
    LIBS uvlas_structure)
target_include_directories(uvlas_test_structure_pg_flat_correction PRIVATE
    "${PROJECT_SOURCE_DIR}/src/structure")

uvlas_add_test(structure.pg_flat_line_search
    LABELS unit negative verification R-05
    SOURCES structure/pg_flat_line_search_test.cpp
    LIBS uvlas_structure)
target_include_directories(uvlas_test_structure_pg_flat_line_search PRIVATE
    "${PROJECT_SOURCE_DIR}/src/structure")

uvlas_add_test(structure.pg_flat_orientation
    LABELS unit negative verification R-05
    SOURCES structure/pg_flat_orientation_test.cpp
    LIBS uvlas_structure)
target_include_directories(uvlas_test_structure_pg_flat_orientation PRIVATE
    "${PROJECT_SOURCE_DIR}/src/structure")

uvlas_add_test(structure.pg_shell_material
    LABELS unit negative verification V-MAT
    SOURCES structure/pg_shell_material_test.cpp
    LIBS uvlas_structure)

set(pg_frozen_material_timeout "${pg_reference_timeout}")
if(WIN32)
    set(pg_frozen_material_timeout "$<IF:$<CONFIG:Debug>,1200,180>")
endif()
uvlas_add_test(structure.pg_frozen_shell_material
    LABELS verification V-MAT
    TIMEOUT ${pg_frozen_material_timeout}
    SOURCES structure/pg_frozen_shell_material_test.cpp
    LIBS uvlas_structure Boost::headers nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_structure_pg_frozen_shell_material
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")
target_compile_definitions(uvlas_test_structure_pg_frozen_shell_material PRIVATE
    UVLAS_PG_FROZEN_MATERIAL_PROBES="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/pg-frozen-material-probes-v1.json"
    UVLAS_PG_FROZEN_MATERIAL_TRANSFER="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/pg-frozen-material-transfer-v1.json")
add_test(NAME structure.pg_frozen_shell_material.composed
    COMMAND uvlas_test_structure_pg_frozen_shell_material "[.composed-vmat]")
set(pg_frozen_composed_material_timeout "${pg_frozen_material_timeout}")
if(UVLAS_SANITIZERS)
    set(pg_frozen_composed_material_timeout 1800)
elseif(WIN32)
    set(pg_frozen_composed_material_timeout "$<IF:$<CONFIG:Debug>,2400,180>")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    set(pg_frozen_composed_material_timeout "$<IF:$<CONFIG:Debug>,900,180>")
endif()
set_tests_properties(structure.pg_frozen_shell_material.composed PROPERTIES
    LABELS "verification;V-MAT" TIMEOUT ${pg_frozen_composed_material_timeout})

set(UVLAS_FORMAL_VMAT_ELASTIC_FIXTURE "" CACHE FILEPATH
    "Optional independent fixture for the 3672-point frozen V-MAT elastic check")
if(UVLAS_FORMAL_VMAT_ELASTIC_FIXTURE)
    get_filename_component(formal_vmat_fixture "${UVLAS_FORMAL_VMAT_ELASTIC_FIXTURE}"
        ABSOLUTE BASE_DIR "${PROJECT_SOURCE_DIR}")
    if(NOT EXISTS "${formal_vmat_fixture}")
        message(FATAL_ERROR "Formal V-MAT fixture not found: ${formal_vmat_fixture}")
    endif()
    target_compile_definitions(uvlas_test_structure_pg_frozen_shell_material PRIVATE
        UVLAS_FORMAL_VMAT_ELASTIC_FIXTURE="${formal_vmat_fixture}")
    add_test(NAME structure.pg_frozen_shell_material.high_elastic
        COMMAND uvlas_test_structure_pg_frozen_shell_material "[.high-elastic]")
    set_tests_properties(structure.pg_frozen_shell_material.high_elastic PROPERTIES
        LABELS "verification;V-MAT" TIMEOUT 14400 RUN_SERIAL ON)
endif()

uvlas_add_test(structure.pg_conditioning
    LABELS property negative verification V-PG
    TIMEOUT 180
    SOURCES structure/pg_conditioning_test.cpp support/allocation_audit.cpp
    LIBS uvlas_structure_audit Boost::headers uvlas::eigen)
target_include_directories(uvlas_test_structure_pg_conditioning
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")
uvlas_enable_allocation_audit(uvlas_test_structure_pg_conditioning)
uvlas_require_audited_dependencies(uvlas_test_structure_pg_conditioning)

uvlas_add_test(structure.pg_discrete_gram
    LABELS property negative verification V-PG
    TIMEOUT 300
    SOURCES structure/pg_discrete_gram_test.cpp
    LIBS uvlas_structure Boost::headers)
target_include_directories(uvlas_test_structure_pg_discrete_gram
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")
if(UVLAS_SANITIZERS AND NOT MSVC)
    # The curved trace and reference cache reuse the expensive certified Gram fixture.
    set_tests_properties(structure.pg_discrete_gram PROPERTIES TIMEOUT 540)
endif()

uvlas_add_test(structure.pg_product_quadrature
    LABELS property negative verification V-PG
    TIMEOUT 300
    SOURCES structure/pg_product_quadrature_test.cpp
    LIBS uvlas_structure Boost::headers)
target_include_directories(uvlas_test_structure_pg_product_quadrature
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")
if(UVLAS_SANITIZERS AND NOT MSVC)
    set_tests_properties(structure.pg_product_quadrature PROPERTIES TIMEOUT 420)
elseif(MSVC)
    # Debug evaluates the curved Gram paths and all three worker admission cases.
    set_tests_properties(structure.pg_product_quadrature PROPERTIES
        TIMEOUT "$<IF:$<CONFIG:Debug>,1800,300>")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    # The same curved Gram and worker checks took 246 s on one Debug runner
    # and reached the former 300 s limit on another. Keep the full comparison.
    set_tests_properties(structure.pg_product_quadrature PROPERTIES
        TIMEOUT "$<IF:$<CONFIG:Debug>,600,300>")
endif()

uvlas_add_test(structure.pg_prepared_patch
    LABELS property negative verification V-PG
    TIMEOUT 120
    SOURCES structure/pg_prepared_patch_test.cpp
    LIBS uvlas_structure Boost::headers)
target_include_directories(uvlas_test_structure_pg_prepared_patch
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")

uvlas_add_test(structure.pg_beam_mixed
    LABELS verification V-PG V-JOINT
    CONFIGURATIONS Release
    TIMEOUT 600
    SOURCES structure/pg_beam_mixed_fixture.cpp structure/pg_beam_mixed_newton.cpp
            structure/pg_beam_mixed_beam.cpp structure/pg_beam_mixed_shell.cpp
    LIBS uvlas_structure Boost::headers uvlas::eigen)
target_include_directories(uvlas_test_structure_pg_beam_mixed PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")

uvlas_add_test(structure.pg_joint_step
    LABELS verification V-PG V-JOINT CN-D01 CN-D03 CN-D07
    TEST_SPEC "[pg-joint-step]"
    CONFIGURATIONS Release
    TIMEOUT 240
    SOURCES structure/pg_joint_step_fixture.cpp structure/pg_joint_step_solve.cpp
    LIBS uvlas_structure Boost::headers uvlas::eigen)
target_include_directories(uvlas_test_structure_pg_joint_step PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")

if(CMAKE_CONFIGURATION_TYPES OR CMAKE_BUILD_TYPE STREQUAL "Release")
    set(pg_joint_configs)
    if(CMAKE_CONFIGURATION_TYPES)
        set(pg_joint_configs CONFIGURATIONS Release)
    endif()
    add_test(NAME structure.pg_joint_branch
        COMMAND uvlas_test_structure_pg_joint_step "[pg-joint-branch]" ${pg_joint_configs})
    set_tests_properties(structure.pg_joint_branch PROPERTIES
        LABELS "verification;negative;V-PG;V-JOINT;CN-D01;CN-D03;CN-D04;CN-D07;CN-D09"
        TIMEOUT 270)
endif()

uvlas_add_test(structure.pg_joint_fold
    TEST_SPEC "~[pg-layer-assembly]~[pg-refined]~[pg-two-response]~[pg-refinement]"
    LABELS verification negative V-PG V-JOINT CN-D01 CN-D03 CN-D07 CN-D08 N4-04 N4-05
    CONFIGURATIONS Release
    TIMEOUT 240
    SOURCES structure/pg_joint_fold_basis.cpp structure/pg_joint_fold_reference.cpp
            structure/pg_joint_fold_solve.cpp structure/pg_flat_joint_response_test.cpp
    LIBS uvlas_structure Boost::headers uvlas::eigen)
target_include_directories(uvlas_test_structure_pg_joint_fold PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")

if(CMAKE_CONFIGURATION_TYPES OR CMAKE_BUILD_TYPE STREQUAL "Release")
    foreach(mesh IN ITEMS 2 4)
        foreach(depth IN ITEMS 1 2)
            set(series "structure.pg_joint_fold_n${mesh}_h${depth}")
            add_test(NAME ${series}
                COMMAND uvlas_test_structure_pg_joint_fold "[pg-n${mesh}-h${depth}]" ${pg_joint_configs})
            set_tests_properties(${series} PROPERTIES
                LABELS "verification;V-PG;V-JOINT;CN-D01;CN-D03;CN-D07;CN-D08"
                TIMEOUT 360)
        endforeach()
    endforeach()
    foreach(layers IN ITEMS 2 4)
        foreach(depth IN ITEMS 1 2)
            set(series "structure.pg_joint_fold_n4_l${layers}_h${depth}")
            add_test(NAME ${series}
                COMMAND uvlas_test_structure_pg_joint_fold "[pg-n4-l${layers}-h${depth}]" ${pg_joint_configs})
            set_tests_properties(${series} PROPERTIES
                LABELS "verification;negative;V-PG;V-JOINT;CN-D01;CN-D03;CN-D07;CN-D08"
                RESOURCE_LOCK pg_joint_large_assembly TIMEOUT 1500)
        endforeach()
    endforeach()
    foreach(depth IN ITEMS 1 2)
        set(series "structure.pg_joint_response_n2_h${depth}")
        add_test(NAME ${series}
            COMMAND uvlas_test_structure_pg_joint_fold "[pg-n2-response-h${depth}]" ${pg_joint_configs})
        set_tests_properties(${series} PROPERTIES
            LABELS "verification;negative;V-PG;V-JOINT;CN-D01;CN-D03;CN-D07;CN-D08;N4-04;N4-05"
            TIMEOUT 2100)
        set(series "structure.pg_joint_response_n2_l2_h${depth}")
        add_test(NAME ${series}
            COMMAND uvlas_test_structure_pg_joint_fold "[pg-n2-l2-response-h${depth}]" ${pg_joint_configs})
        set_tests_properties(${series} PROPERTIES
            LABELS "verification;negative;V-PG;V-JOINT;CN-D01;CN-D03;CN-D07;CN-D08;N4-04;N4-05"
            TIMEOUT 4200)
    endforeach()
    add_test(NAME structure.pg_joint_four_response
        COMMAND uvlas_test_structure_pg_joint_fold "[pg-l4-response-h2]" ${pg_joint_configs})
    set_tests_properties(structure.pg_joint_four_response PROPERTIES
        LABELS "verification;negative;V-PG;V-JOINT;CN-D01;CN-D03;CN-D07;CN-D08;N4-04;N4-05"
        TIMEOUT 1500)
    add_test(NAME structure.pg_joint_four_thin_response
        COMMAND uvlas_test_structure_pg_joint_fold "[pg-l4-response-h1]" ${pg_joint_configs})
    set_tests_properties(structure.pg_joint_four_thin_response PROPERTIES
        LABELS "verification;negative;V-PG;V-JOINT;CN-D01;CN-D03;CN-D07;CN-D08;N4-04;N4-05"
        TIMEOUT 1500)
    add_test(NAME structure.pg_joint_refinement
        COMMAND uvlas_test_structure_pg_joint_fold "[pg-refinement]" ${pg_joint_configs})
    set_tests_properties(structure.pg_joint_refinement PROPERTIES
        LABELS "verification;negative;V-PG;V-JOINT;CN-D01;CN-D03;CN-D07;CN-D08;N4-04;N4-05"
        TIMEOUT 420)
    add_test(NAME structure.pg_joint_two_response
        COMMAND uvlas_test_structure_pg_joint_fold "[pg-two-response]" ${pg_joint_configs})
    set_tests_properties(structure.pg_joint_two_response PROPERTIES
        LABELS "verification;negative;V-PG;V-JOINT;CN-D01;CN-D03;CN-D07;CN-D08;N4-04;N4-05"
        TIMEOUT 420)
    add_test(NAME structure.pg_joint_layers
        COMMAND uvlas_test_structure_pg_joint_fold "[pg-layer-assembly]" ${pg_joint_configs})
    set_tests_properties(structure.pg_joint_layers PROPERTIES
        LABELS "verification;negative;V-PG;V-JOINT;CN-D01;CN-D03;CN-D07;CN-D08"
        TIMEOUT 240)
endif()

uvlas_add_test(structure.pg_joint_mass
    LABELS verification negative V-PG V-JOINT CN-D01 CN-D03 CN-D07 CN-D08 CN-D09
    CONFIGURATIONS Release
    TIMEOUT 240
    SOURCES structure/pg_joint_mass_test.cpp
    LIBS uvlas_structure Boost::headers)
target_include_directories(uvlas_test_structure_pg_joint_mass PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")

uvlas_add_test(structure.pg_full_trace
    LABELS property negative verification V-PG V-JOINT
    TIMEOUT 240
    SOURCES structure/pg_full_trace_test.cpp
    LIBS uvlas_structure Boost::headers)
target_include_directories(uvlas_test_structure_pg_full_trace
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")

uvlas_add_test(structure.pg_chart_candidate
    LABELS property negative verification V-PG
    TIMEOUT 180
    SOURCES structure/pg_chart_candidate_test.cpp
    LIBS uvlas_structure Boost::headers)
target_include_directories(uvlas_test_structure_pg_chart_candidate
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")

uvlas_add_test(structure.pg_support_history
    LABELS property negative verification V-PG
    TIMEOUT 120
    SOURCES structure/pg_support_history_test.cpp
    LIBS uvlas_structure Boost::headers)
target_include_directories(uvlas_test_structure_pg_support_history
    PRIVATE "${PROJECT_SOURCE_DIR}/src/structure")

uvlas_add_test(aero.p1_induction
    LABELS unit property negative verification V-AERO
    SOURCES aero/p1_induction_test.cpp aero/p1_area_reference_test.cpp
    LIBS uvlas_aero Boost::multiprecision Threads::Threads nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_aero_p1_induction PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_compile_definitions(uvlas_test_aero_p1_induction PRIVATE
    UVLAS_P1_GAUSS_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/p1-gauss-legendre-v1.json"
    UVLAS_P1_AREA_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/p1-area-reference-v1.json"
    UVLAS_P1_AREA_PRECISE_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/p1-area-precision-v1.json")
if(UVLAS_SANITIZERS AND NOT MSVC)
    # The full 13-column interval/independent-reference suite exceeded 60 s under
    # ASan/UBSan in PR129. This runner limit does not alter numerical or performance acceptance.
    set_tests_properties(aero.p1_induction PROPERTIES TIMEOUT 300)
endif()
uvlas_add_test(aero.p1_induction_resources
    LABELS property negative verification V-AERO
    SOURCES aero/p1_induction_resources_test.cpp
    LIBS uvlas_aero_audit Boost::headers)
target_include_directories(uvlas_test_aero_p1_induction_resources PRIVATE "${PROJECT_SOURCE_DIR}/src")
uvlas_enable_allocation_audit(uvlas_test_aero_p1_induction_resources)
uvlas_require_audited_dependencies(uvlas_test_aero_p1_induction_resources)

uvlas_add_test(aero.p1_shared_action
    LABELS unit property negative verification V-AERO
    SOURCES aero/p1_shared_action_test.cpp
    LIBS uvlas_aero Boost::multiprecision nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_aero_p1_shared_action PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_compile_definitions(uvlas_test_aero_p1_shared_action PRIVATE
    UVLAS_P1_SHARED_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/p1-shared-action-v1.json")

uvlas_add_test(aero.global_geometry
    LABELS unit property negative verification V-AERO
    SOURCES aero/global_geometry_test.cpp
    LIBS uvlas_aero Boost::multiprecision Threads::Threads nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_aero_global_geometry PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_compile_definitions(uvlas_test_aero_global_geometry PRIVATE
    UVLAS_GLOBAL_GEOMETRY_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/global-geometry-reference-v1.json")
uvlas_add_test(aero.global_geometry_resources
    LABELS property negative verification V-AERO
    SOURCES aero/global_geometry_resources_test.cpp
    LIBS uvlas_aero_audit Boost::headers)
target_include_directories(uvlas_test_aero_global_geometry_resources PRIVATE "${PROJECT_SOURCE_DIR}/src")
uvlas_enable_allocation_audit(uvlas_test_aero_global_geometry_resources)
uvlas_require_audited_dependencies(uvlas_test_aero_global_geometry_resources)
uvlas_add_test(aero.pchip_rational_slots
    LABELS "V-AERO;verification;negative"
    SOURCES aero/pchip_rational_slots_test.cpp
    LIBS uvlas_aero Boost::multiprecision Threads::Threads)
target_include_directories(uvlas_test_aero_pchip_rational_slots PRIVATE "${PROJECT_SOURCE_DIR}/src")
uvlas_add_test(aero.pchip_rational_slots_resources
    LABELS property negative verification V-AERO
    SOURCES aero/pchip_rational_slots_resources_test.cpp
    LIBS uvlas_aero_audit)
target_include_directories(uvlas_test_aero_pchip_rational_slots_resources PRIVATE "${PROJECT_SOURCE_DIR}/src")
uvlas_enable_allocation_audit(uvlas_test_aero_pchip_rational_slots_resources)
uvlas_require_audited_dependencies(uvlas_test_aero_pchip_rational_slots_resources)
uvlas_add_test(aero.pchip_coefficients
    LABELS V-AERO property negative verification
    SOURCES aero/pchip_coefficients_test.cpp
    LIBS uvlas_aero Boost::multiprecision Threads::Threads nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_aero_pchip_coefficients PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_compile_definitions(uvlas_test_aero_pchip_coefficients PRIVATE
    UVLAS_PCHIP_COEFFICIENT_REFERENCE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/pchip-coefficients-v1.json")
uvlas_add_test(aero.pchip_coefficients_resources
    LABELS V-AERO property negative verification
    SOURCES aero/pchip_coefficients_resources_test.cpp
    LIBS uvlas_aero_audit)
target_include_directories(uvlas_test_aero_pchip_coefficients_resources PRIVATE "${PROJECT_SOURCE_DIR}/src")
uvlas_enable_allocation_audit(uvlas_test_aero_pchip_coefficients_resources)
uvlas_require_audited_dependencies(uvlas_test_aero_pchip_coefficients_resources)
uvlas_add_test(aero.pchip_interval
    LABELS V-AERO property negative verification
    SOURCES aero/pchip_interval_jet_test.cpp
    LIBS uvlas_aero Boost::multiprecision Threads::Threads nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_aero_pchip_interval PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_compile_definitions(uvlas_test_aero_pchip_interval PRIVATE
    UVLAS_PCHIP_COEFFICIENT_REFERENCE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/pchip-coefficients-v1.json"
    UVLAS_PCHIP_INTERVAL_REFERENCE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/pchip-interval-values-v1.json")
uvlas_add_test(aero.pchip_locator
    LABELS V-AERO property negative verification
    SOURCES aero/pchip_knot_locator_test.cpp
    LIBS uvlas_aero Boost::multiprecision Threads::Threads nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_aero_pchip_locator PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_compile_definitions(uvlas_test_aero_pchip_locator PRIVATE
    UVLAS_PCHIP_COEFFICIENT_REFERENCE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/pchip-coefficients-v1.json"
    UVLAS_PCHIP_INTERVAL_REFERENCE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/pchip-interval-values-v1.json")

uvlas_add_test(aero.pchip_domain
    LABELS V-AERO property negative verification
    SOURCES aero/pchip_domain_route_test.cpp
    LIBS uvlas_aero Boost::multiprecision Threads::Threads nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_aero_pchip_domain PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_compile_definitions(uvlas_test_aero_pchip_domain PRIVATE
    UVLAS_PCHIP_COEFFICIENT_REFERENCE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/pchip-coefficients-v1.json")

uvlas_add_test(aero.pchip_boundary
    LABELS V-AERO property negative verification
    SOURCES aero/pchip_boundary_test.cpp
    LIBS uvlas_aero Boost::multiprecision Threads::Threads)
target_include_directories(uvlas_test_aero_pchip_boundary PRIVATE "${PROJECT_SOURCE_DIR}/src")

uvlas_add_test(aero.pchip_side
    LABELS V-AERO property negative verification
    SOURCES aero/pchip_side_test.cpp support/allocation_audit.cpp
    LIBS uvlas_aero_audit uvlas::eigen Boost::headers Threads::Threads)
target_include_directories(uvlas_test_aero_pchip_side PRIVATE "${PROJECT_SOURCE_DIR}/src")
uvlas_enable_allocation_audit(uvlas_test_aero_pchip_side)
uvlas_require_audited_dependencies(uvlas_test_aero_pchip_side)


uvlas_add_test(aero.pchip_preparation_input
    LABELS V-AERO property negative verification
    SOURCES aero/pchip_preparation_input_test.cpp
    LIBS uvlas_aero Boost::multiprecision Threads::Threads)
target_include_directories(uvlas_test_aero_pchip_preparation_input PRIVATE "${PROJECT_SOURCE_DIR}/src")

uvlas_add_test(aero.pchip_curve
    LABELS V-AERO property negative verification
    SOURCES aero/pchip_curve_test.cpp
    LIBS uvlas_aero Boost::multiprecision nlohmann_json::nlohmann_json Threads::Threads)
target_include_directories(uvlas_test_aero_pchip_curve PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_compile_definitions(uvlas_test_aero_pchip_curve PRIVATE
    UVLAS_PCHIP_COEFFICIENT_REFERENCE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/pchip-coefficients-v1.json"
    UVLAS_PCHIP_INTERVAL_REFERENCE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/pchip-interval-values-v1.json")

uvlas_add_test(aero.uniform_flow
    LABELS V-AERO property negative verification
    SOURCES aero/uniform_flow_test.cpp
    LIBS uvlas_aero)
target_include_directories(uvlas_test_aero_uniform_flow PRIVATE "${PROJECT_SOURCE_DIR}/src")

uvlas_add_test(coupling.j1_initial_system
    LABELS verification negative
    SOURCES coupling/j1_initial_system_test.cpp
    LIBS uvlas_coupling Boost::multiprecision)
target_include_directories(uvlas_test_coupling_j1_initial_system PRIVATE "${PROJECT_SOURCE_DIR}/src")

uvlas_add_test(coupling.case_pg_shell_material
    LABELS V-MAT integration negative verification
    SOURCES coupling/case_pg_shell_material_test.cpp
    LIBS uvlas_coupling nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_coupling_case_pg_shell_material PRIVATE
    "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/src/io")

set(pg_lateral_traction_timeout 600)
if(UVLAS_SANITIZERS)
    set(pg_lateral_traction_timeout 1800)
elseif(WIN32)
    # Windows Debug runners have exceeded 1800 s on the exact lateral rule.
    set(pg_lateral_traction_timeout "$<IF:$<CONFIG:Debug>,3000,600>")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    set(pg_lateral_traction_timeout "$<IF:$<CONFIG:Debug>,1200,600>")
endif()
uvlas_add_test(coupling.case_pg_lateral_traction
    LABELS FD-05 V-LOAD integration negative verification
    SOURCES coupling/case_pg_lateral_traction_test.cpp
    LIBS uvlas_coupling Boost::multiprecision nlohmann_json::nlohmann_json
    TIMEOUT ${pg_lateral_traction_timeout})
target_include_directories(uvlas_test_coupling_case_pg_lateral_traction PRIVATE
    "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/src/io")

# The exact fallback and original-row checks exceed the default 60 s in Debug and ASan.
set(pg_flat_elastic_timeout 60)
if(UVLAS_SANITIZERS)
    set(pg_flat_elastic_timeout 600)
elseif(WIN32)
    set(pg_flat_elastic_timeout "$<IF:$<CONFIG:Debug>,900,60>")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    set(pg_flat_elastic_timeout "$<IF:$<CONFIG:Debug>,360,60>")
endif()
uvlas_add_test(coupling.case_pg_flat_elastic
    LABELS FD-10 V-LOAD integration negative verification
    SOURCES coupling/case_pg_flat_elastic_test.cpp
    LIBS uvlas_coupling Boost::multiprecision nlohmann_json::nlohmann_json
    TIMEOUT ${pg_flat_elastic_timeout})
target_include_directories(uvlas_test_coupling_case_pg_flat_elastic PRIVATE
    "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/src/io")

# Each flat-shell check has its own CTest entry so a timeout identifies the
# operation and cannot prevent the remaining Catch cases from running.
set(pg_flat_case_timeout "$<IF:$<CONFIG:Debug>,900,120>")
if(UVLAS_SANITIZERS)
    set(pg_flat_case_timeout 1800)
elseif(MSVC)
    # The full exact quadrature passed in 2141 s in MSVC Debug and exceeded 120 s in Release.
    set(pg_flat_case_timeout "$<IF:$<CONFIG:Debug>,2400,600>")
elseif(WIN32)
    set(pg_flat_case_timeout "$<IF:$<CONFIG:Debug>,2400,120>")
endif()
uvlas_add_test(coupling.case_pg_flat_quadrature
    LABELS FD-10 V-LOAD integration negative verification
    SOURCES coupling/case_pg_flat_quadrature_test.cpp
    LIBS uvlas_coupling Boost::multiprecision nlohmann_json::nlohmann_json
    TEST_SPEC "[flat-rule]"
    TIMEOUT ${pg_flat_case_timeout})
target_include_directories(uvlas_test_coupling_case_pg_flat_quadrature PRIVATE
    "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/src/io")
if(TARGET uvlas_app_recovery)
    target_link_libraries(uvlas_test_coupling_case_pg_flat_quadrature PRIVATE
        uvlas_app_recovery Boost::hash2 nlohmann_json::nlohmann_json)
    target_compile_definitions(uvlas_test_coupling_case_pg_flat_quadrature PRIVATE UVLAS_FLAT_RHS_CHECKPOINT)
    add_test(NAME coupling.case_pg_flat_quadrature.recovery-launch
        COMMAND uvlas_test_coupling_case_pg_flat_quadrature "[.flat-recovery-wall-budget]")
    set_tests_properties(coupling.case_pg_flat_quadrature.recovery-launch PROPERTIES
        LABELS "FD-08;FD-11;IO4-06;integration;negative;verification"
        TIMEOUT ${pg_flat_case_timeout})
    add_dependencies(uvlas_test_coupling_case_pg_flat_quadrature uvlas_cli)
    set(recovery_python)
    if(TARGET uvlas_python)
        add_dependencies(uvlas_test_coupling_case_pg_flat_quadrature uvlas_python)
        set(recovery_python "$<TARGET_FILE_DIR:uvlas_python>")
        set(static_run_test "${Python3_EXECUTABLE}" -I
            "${CMAKE_CURRENT_SOURCE_DIR}/python/test_static_run.py"
            "$<TARGET_FILE_DIR:uvlas_python>" "$<TARGET_FILE:uvlas_cli>")
        add_test(NAME python.static_beam_run COMMAND ${static_run_test}
            StaticRun.test_static_chain_run StaticRun.test_static_chain_rejection
            StaticRun.test_static_chain_frames)
        set_tests_properties(python.static_beam_run PROPERTIES
            LABELS "IO4-01;IO4-02;IO4-03;IO4-05;FD-09;FD-11;BM-D06;CN-D04;integration;negative;verification" TIMEOUT 240)
        add_test(NAME python.static_beam_preparation COMMAND ${static_run_test}
            StaticRun.test_static_chain_preparation)
        set_tests_properties(python.static_beam_preparation PROPERTIES
            LABELS "IO4-01;IO4-02;IO4-03;BM-D06;CN-D04;integration;negative;verification" TIMEOUT 240)
        add_test(NAME python.static_run_inputs COMMAND ${static_run_test}
            StaticRun.test_inputs StaticRun.test_exhausted StaticRun.test_prepare_inputs
            StaticRun.test_owned_prepare_inputs StaticRun.test_owned_run_roots
            StaticRun.test_si_file_precision
            StaticRun.test_inspection StaticRun.test_external_reference_admission
            StaticRun.test_loaded_reference StaticRun.test_split_reference_diagnostics)
        set(import_test "${Python3_EXECUTABLE}" -I
            "${CMAKE_CURRENT_SOURCE_DIR}/python/test_loaded_import.py"
            "$<TARGET_FILE_DIR:uvlas_python>" "$<TARGET_FILE:uvlas_cli>")
        add_test(NAME python.static_import_si COMMAND ${static_run_test}
            StaticRun.test_r05_si_conversion)
        set_tests_properties(python.static_import_si PROPERTIES
            LABELS "IO4-01;IO4-02;IO4-04;FD-10;V-USE;integration;negative;verification" TIMEOUT 240)
        add_test(NAME python.static_import_consistency COMMAND ${import_test}
            LoadedImport.test_thickness_mismatch LoadedImport.test_material_mismatch)
        set_tests_properties(python.static_import_consistency PROPERTIES
            LABELS "IO4-01;IO4-02;IO4-03;IO4-04;IO4-05;FD-11;integration;negative;verification" TIMEOUT 240)
        add_test(NAME python.static_inspection_capacity COMMAND ${static_run_test}
            StaticRun.test_inspection_capacity)
        set_tests_properties(python.static_inspection_capacity PROPERTIES
            LABELS "IO4-01;IO4-02;IO4-05;integration;negative;verification"
            PROCESSORS 2 TIMEOUT 240)
        set_tests_properties(python.static_run_inputs PROPERTIES
            LABELS "IO4-01;IO4-02;IO4-05;FD-08;FD-10;FD-11;integration;negative;verification" TIMEOUT 90)
    endif()
    add_test(NAME coupling.case_pg_flat_quadrature.recovery
        COMMAND "${Python3_EXECUTABLE}" -I "${CMAKE_CURRENT_SOURCE_DIR}/coupling/check_flat_recovery.py"
            "$<TARGET_FILE:uvlas_test_coupling_case_pg_flat_quadrature>"
            "$<TARGET_FILE:uvlas_cli>" ${recovery_python})
    # Six independent chart preparations took 104 s in Linux Release under load.
    # Keep the longer limits for debug, sanitizer and MSVC configurations.
    set(recovery_timeout "${pg_flat_case_timeout}")
    if(NOT UVLAS_SANITIZERS AND NOT MSVC)
        set(recovery_timeout "$<IF:$<CONFIG:Debug>,${pg_flat_case_timeout},360>")
    endif()
    set_tests_properties(coupling.case_pg_flat_quadrature.recovery PROPERTIES
        LABELS "FD-08;FD-09;IO4-06;R-05;integration;negative;verification"
        TIMEOUT ${recovery_timeout})
endif()
add_test(NAME coupling.case_pg_flat_quadrature.gram-workers
    COMMAND uvlas_test_coupling_case_pg_flat_quadrature "[flat-gram-workers]")
set_tests_properties(coupling.case_pg_flat_quadrature.gram-workers PROPERTIES
    LABELS "FD-09;N4-08;integration;verification"
    TIMEOUT ${pg_flat_case_timeout})
foreach(check gradient line-search reduction newton-scales reaction loaded-trial transient-momentum displacement convergence)
    add_test(NAME coupling.case_pg_flat_quadrature.${check}
        COMMAND uvlas_test_coupling_case_pg_flat_quadrature "[flat-${check}]")
    set_tests_properties(coupling.case_pg_flat_quadrature.${check} PROPERTIES
        LABELS "FD-10;V-LOAD;integration;negative;verification"
        TIMEOUT ${pg_flat_case_timeout})
endforeach()
add_test(NAME coupling.case_pg_flat_equilibrium_owner
    COMMAND uvlas_test_coupling_case_pg_flat_quadrature "[.flat-equilibrium-owner]")
set(pg_flat_owner_timeout "$<IF:$<CONFIG:Release>,300,${pg_flat_case_timeout}>")
if(WIN32 AND NOT UVLAS_SANITIZERS)
    # The owner check includes two complete, independently prepared solves.
    set(pg_flat_owner_timeout "$<IF:$<CONFIG:Debug>,5400,300>")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT UVLAS_SANITIZERS)
    # Two independent solves exceeded one 900 s Debug slot on the Linux runner.
    set(pg_flat_owner_timeout "$<IF:$<CONFIG:Debug>,1800,${pg_flat_owner_timeout}>")
endif()
set_tests_properties(coupling.case_pg_flat_equilibrium_owner PROPERTIES
    LABELS "FD-09;R-05;integration;negative;verification"
    TIMEOUT ${pg_flat_owner_timeout})
add_test(NAME coupling.case_pg_flat_effective_tangent
    COMMAND uvlas_test_coupling_case_pg_flat_quadrature "[.flat-effective-tangent]")
set_tests_properties(coupling.case_pg_flat_effective_tangent PROPERTIES
    LABELS "FD-10;J1-D01;ST-08;integration;negative;verification"
    TIMEOUT ${pg_flat_owner_timeout})
add_test(NAME coupling.case_pg_flat_structural_step
    COMMAND uvlas_test_coupling_case_pg_flat_quadrature "[.flat-structural-step]")
set_tests_properties(coupling.case_pg_flat_structural_step PROPERTIES
    LABELS "FD-10;J1-D01;ST-08;integration;negative;verification"
    TIMEOUT ${pg_flat_owner_timeout})
option(UVLAS_VERIFY_FLAT_EQUILIBRIUM_SEED "Run the full flat Case equilibrium seed verification" OFF)
if(UVLAS_VERIFY_FLAT_EQUILIBRIUM_SEED)
    # Reintegrating the complete correction in exact arithmetic took 216 s on Linux Release.
    add_test(NAME coupling.case_pg_flat_structural_direct
        COMMAND uvlas_test_coupling_case_pg_flat_quadrature "[.flat-structural-direct]")
    set_tests_properties(coupling.case_pg_flat_structural_direct PROPERTIES
        LABELS "FD-10;J1-D01;ST-08;integration;negative;verification"
        TIMEOUT "$<IF:$<CONFIG:Release>,1200,5400>")
    if(TARGET uvlas_app_recovery)
        if(TARGET uvlas_python)
            add_test(NAME python.static_loaded_imports COMMAND ${import_test}
                LoadedImport.test_loaded_imports)
            set_tests_properties(python.static_loaded_imports PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-04;FD-09;V-USE;integration;verification"
                PROCESSORS 4 TIMEOUT 7500)
            add_test(NAME python.static_prepare_snapshot COMMAND ${import_test}
                LoadedImport.test_prepare_snapshot)
            set_tests_properties(python.static_prepare_snapshot PROPERTIES
                LABELS "IO4-02;IO4-04;FD-08;FD-11;integration;verification"
                PROCESSORS 2 TIMEOUT 7200)
            add_test(NAME python.static_material_positions COMMAND ${static_run_test}
                StaticRun.test_material_positions)
            set_tests_properties(python.static_material_positions PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-05;FD-09;V-USE;integration;verification"
                PROCESSORS 2 TIMEOUT 7500)
            add_test(NAME python.static_explicit_observations COMMAND ${static_run_test}
                StaticRun.test_explicit_observations)
            set_tests_properties(python.static_explicit_observations PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-05;FD-09;V-USE;integration;verification"
                PROCESSORS 2 TIMEOUT 7500)
            add_test(NAME python.static_run_snapshot COMMAND ${import_test}
                LoadedImport.test_run_snapshot)
            set_tests_properties(python.static_run_snapshot PROPERTIES
                LABELS "IO4-02;IO4-04;FD-09;V-USE;integration;verification"
                PROCESSORS 2 TIMEOUT 7500)
            add_test(NAME python.static_prepare_without_root COMMAND ${static_run_test}
                StaticRun.test_owned_prepare_without_root)
            set_tests_properties(python.static_prepare_without_root PROPERTIES
                LABELS "IO4-02;FD-08;FD-11;integration;negative;verification" TIMEOUT 7200)
            add_test(NAME python.static_prepare_reference COMMAND ${static_run_test}
                StaticRun.test_prepare_reference)
            set_tests_properties(python.static_prepare_reference PROPERTIES
                LABELS "IO4-01;IO4-02;FD-08;FD-11;integration;verification"
                PROCESSORS 2 TIMEOUT 7200)
            # Link the accepted-state comparator separately from the wheel and CSV oracle.
            add_executable(uvlas_test_static_observation_probe
                app/static_observation_probe.cpp ../src/app/compare_static_observation.cpp)
            uvlas_configure_target(uvlas_test_static_observation_probe)
            target_include_directories(uvlas_test_static_observation_probe PRIVATE
                "${PROJECT_SOURCE_DIR}/src")
            target_link_libraries(uvlas_test_static_observation_probe PRIVATE uvlas_app_recovery)
            add_test(NAME python.static_split_references COMMAND ${static_run_test}
                --probe "$<TARGET_FILE:uvlas_test_static_observation_probe>"
                StaticRun.test_split_reference_comparison)
            set_tests_properties(python.static_split_references PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-05;FD-09;V-USE;integration;negative;verification"
                PROCESSORS 3 TIMEOUT 7500)
            # The producer must live in the same executable image as the receiver.
            # Keep both fixture writers out of the normal CLI, extension and packages.
            add_library(uvlas_test_resume_main OBJECT "${PROJECT_SOURCE_DIR}/src/app/main.cpp")
            uvlas_configure_target(uvlas_test_resume_main)
            target_compile_definitions(uvlas_test_resume_main PRIVATE
                main=uvlas_original_main wmain=uvlas_original_main)
            target_link_libraries(uvlas_test_resume_main PRIVATE uvlas_app_recovery)
            add_executable(uvlas_test_resume_cli app/static_resume_cli.cpp)
            uvlas_configure_target(uvlas_test_resume_cli)
            target_link_libraries(uvlas_test_resume_cli PRIVATE uvlas_test_resume_main uvlas_app_recovery)
            find_package(Python3 3.12 EXACT REQUIRED COMPONENTS Interpreter Development.Module)
            set(PYBIND11_FINDPYTHON ON)
            find_package(pybind11 3.1.0 EXACT CONFIG REQUIRED)
            pybind11_add_module(uvlas_test_resume_python MODULE NO_EXTRAS
                "${PROJECT_SOURCE_DIR}/src/python/module.cpp"
                "${PROJECT_SOURCE_DIR}/src/python/case_dictionary.cpp"
                python/static_resume_writer.cpp)
            uvlas_configure_target(uvlas_test_resume_python)
            target_include_directories(uvlas_test_resume_python PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/app")
            target_link_libraries(uvlas_test_resume_python PRIVATE uvlas_core uvlas_numerics
                Boost::multiprecision uvlas_app_recovery)
            set_target_properties(uvlas_test_resume_python PROPERTIES OUTPUT_NAME _uvlas
                LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/resume-python"
                RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/resume-python")
            add_test(NAME python.static_public_resume COMMAND "${Python3_EXECUTABLE}" -I
                "${CMAKE_CURRENT_SOURCE_DIR}/python/test_static_run.py"
                "$<TARGET_FILE_DIR:uvlas_test_resume_python>" "$<TARGET_FILE:uvlas_test_resume_cli>"
                StaticRun.test_public_resume)
            set_tests_properties(python.static_public_resume PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-05;IO4-06;FD-11;V-STATE;integration;verification"
                PROCESSORS 4 TIMEOUT 7200)
            add_test(NAME python.static_loaded_resume COMMAND "${Python3_EXECUTABLE}" -I
                "${CMAKE_CURRENT_SOURCE_DIR}/python/test_static_run.py"
                "$<TARGET_FILE_DIR:uvlas_test_resume_python>" "$<TARGET_FILE:uvlas_test_resume_cli>"
                StaticRun.test_loaded_resume)
            set_tests_properties(python.static_loaded_resume PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-05;IO4-06;FD-11;V-STATE;integration;verification"
                PROCESSORS 4 TIMEOUT 7500)
            add_test(NAME python.static_visualization COMMAND "${Python3_EXECUTABLE}" -I
                "${CMAKE_CURRENT_SOURCE_DIR}/python/test_static_visualization.py"
                "$<TARGET_FILE_DIR:uvlas_test_resume_python>" "$<TARGET_FILE:uvlas_test_resume_cli>"
                StaticVisualization.test_static_layer_series)
            set_tests_properties(python.static_visualization PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-05;IO4-06;FD-11;V-STATE;integration;verification"
                PROCESSORS 4 TIMEOUT 11000)
            add_test(NAME python.static_imported_surfaces COMMAND "${Python3_EXECUTABLE}" -I
                "${CMAKE_CURRENT_SOURCE_DIR}/python/test_static_visualization.py"
                "$<TARGET_FILE_DIR:uvlas_python>" "$<TARGET_FILE:uvlas_cli>"
                StaticVisualization.test_imported_surfaces)
            set_tests_properties(python.static_imported_surfaces PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-03;IO4-04;IO4-05;FD-11;V-USE;integration;verification"
                PROCESSORS 4 TIMEOUT 7500)
            add_test(NAME python.static_laminate_surfaces COMMAND "${Python3_EXECUTABLE}" -I
                "${CMAKE_CURRENT_SOURCE_DIR}/python/test_static_visualization.py"
                "$<TARGET_FILE_DIR:uvlas_python>" "$<TARGET_FILE:uvlas_cli>"
                StaticVisualization.test_laminate_surfaces)
            set_tests_properties(python.static_laminate_surfaces PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-05;FD-11;V-USE;integration;verification"
                PROCESSORS 3 TIMEOUT 7500)
            add_test(NAME python.static_import_recovery COMMAND "${Python3_EXECUTABLE}" -I
                "${CMAKE_CURRENT_SOURCE_DIR}/python/test_loaded_import.py"
                "$<TARGET_FILE_DIR:uvlas_test_resume_python>" "$<TARGET_FILE:uvlas_test_resume_cli>"
                LoadedImport.test_moved_checkpoint)
            set_tests_properties(python.static_import_recovery PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-04;IO4-05;IO4-06;FD-09;V-STATE;V-USE;integration;verification"
                PROCESSORS 4 TIMEOUT 7500)
            add_test(NAME python.static_split_recovery COMMAND "${Python3_EXECUTABLE}" -I
                "${CMAKE_CURRENT_SOURCE_DIR}/python/test_loaded_checkpoint.py"
                "$<TARGET_FILE_DIR:uvlas_test_resume_python>" "$<TARGET_FILE:uvlas_test_resume_cli>"
                LoadedCheckpoint.test_split_recovery)
            set_tests_properties(python.static_split_recovery PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-05;IO4-06;FD-09;V-STATE;integration;negative;verification"
                PROCESSORS 4 TIMEOUT 11000)
            add_test(NAME python.static_loaded_checkpoint_boundaries COMMAND "${Python3_EXECUTABLE}" -I
                "${CMAKE_CURRENT_SOURCE_DIR}/python/test_loaded_checkpoint.py"
                "$<TARGET_FILE_DIR:uvlas_test_resume_python>" "$<TARGET_FILE:uvlas_test_resume_cli>"
                LoadedCheckpoint.test_loaded_boundaries)
            set_tests_properties(python.static_loaded_checkpoint_boundaries PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-06;FD-11;V-STATE;integration;negative;verification"
                PROCESSORS 4 TIMEOUT 7500)
            add_test(NAME python.static_checkpoint_processes COMMAND ${static_run_test}
                --probe "$<TARGET_FILE:uvlas_test_coupling_case_pg_flat_quadrature>"
                StaticRun.test_checkpoint_processes)
            set_tests_properties(python.static_checkpoint_processes PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-05;IO4-06;FD-11;V-STATE;integration;verification"
                PROCESSORS 2 TIMEOUT 7200)
            add_test(NAME python.static_run_equilibrium COMMAND ${static_run_test}
                StaticRun.test_equilibrium)
            set_tests_properties(python.static_run_equilibrium PROPERTIES
                LABELS "IO4-01;IO4-02;IO4-05;FD-08;FD-11;integration;verification"
                PROCESSORS 2 TIMEOUT 7200)
        endif()
        add_test(NAME coupling.case_pg_flat_quadrature.reuse-reference
            COMMAND uvlas_test_coupling_case_pg_flat_quadrature "[.flat-reuse-reference]")
        set_tests_properties(coupling.case_pg_flat_quadrature.reuse-reference PROPERTIES
            LABELS "FD-08;FD-11;IO4-01;IO4-05;integration;negative;verification"
            TIMEOUT 7200)
        add_test(NAME coupling.case_pg_flat_quadrature.resume-equilibrium
            COMMAND uvlas_test_coupling_case_pg_flat_quadrature "[.flat-resume-equilibrium]")
        set_tests_properties(coupling.case_pg_flat_quadrature.resume-equilibrium PROPERTIES
            LABELS "FD-08;IO4-06;R-05;integration;negative;verification"
            TIMEOUT 7200)
        add_test(NAME coupling.case_pg_flat_quadrature.replay-profile
            COMMAND uvlas_test_coupling_case_pg_flat_quadrature "[.flat-replay-profile]")
        set_tests_properties(coupling.case_pg_flat_quadrature.replay-profile PROPERTIES
            LABELS "FD-08;FD-10;IO4-06;integration;negative;verification"
            TIMEOUT 7200)
        add_test(NAME coupling.case_pg_flat_quadrature.physical-recovery
            COMMAND "${Python3_EXECUTABLE}" -I "${CMAKE_CURRENT_SOURCE_DIR}/coupling/check_flat_recovery.py"
                "$<TARGET_FILE:uvlas_test_coupling_case_pg_flat_quadrature>"
                "$<TARGET_FILE:uvlas_cli>" --physical ${recovery_python})
        set_tests_properties(coupling.case_pg_flat_quadrature.physical-recovery PROPERTIES
            LABELS "FD-08;FD-09;IO4-06;R-05;integration;negative;verification"
            TIMEOUT 7200)
    endif()
    add_test(NAME coupling.case_pg_flat_equilibrium_seed
        COMMAND uvlas_test_coupling_case_pg_flat_quadrature "[.flat-equilibrium-reference]")
    # This opt-in full equilibrium took 375 s in Linux Release with concurrent solves.
    set_tests_properties(coupling.case_pg_flat_equilibrium_seed PROPERTIES
        LABELS "FD-10;R-05;integration;verification" TIMEOUT "$<IF:$<CONFIG:Release>,1200,5400>")
    add_test(NAME coupling.case_pg_flat_native_merge
        COMMAND uvlas_test_coupling_case_pg_flat_quadrature "[.flat-native-merge]")
    set_tests_properties(coupling.case_pg_flat_native_merge PROPERTIES
        LABELS "N4-05;R-05;ST-08;integration;negative;verification"
        TIMEOUT ${pg_flat_case_timeout})
endif()

uvlas_add_test(coupling.case_uniform_flow
    LABELS V-AERO property negative verification
    SOURCES coupling/case_uniform_flow_test.cpp
    LIBS uvlas_coupling Boost::multiprecision nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_coupling_case_uniform_flow PRIVATE
    "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/tests" "${PROJECT_SOURCE_DIR}/src/structure")
target_compile_definitions(uvlas_test_coupling_case_uniform_flow PRIVATE
    UVLAS_FINITE_WING_CASE_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-case-v1.json")
# Debug CI exhausted the previous 60 s and 120 s limits.
set_tests_properties(coupling.case_uniform_flow PROPERTIES
    TIMEOUT "$<IF:$<CONFIG:Debug>,300,60>")
if(MSVC)
    # The nested exact interval load fixture exhausts the 1 MiB PE default in Debug.
    target_link_options(uvlas_test_coupling_case_uniform_flow PRIVATE
        "$<$<CONFIG:Debug>:/STACK:8388608>")
endif()

uvlas_add_test(coupling.case_known_bdf2_loads
    LABELS V-AERO verification negative
    SOURCES coupling/case_known_bdf2_loads_test.cpp
    LIBS uvlas_coupling Boost::multiprecision nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_coupling_case_known_bdf2_loads PRIVATE
    "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/tests")
if(MSVC)
    target_link_options(uvlas_test_coupling_case_known_bdf2_loads PRIVATE
        "$<$<CONFIG:Debug>:/STACK:8388608>")
endif()

set(finite_wing_shapes fw_v01 fw_v02)
set(finite_wing_series steady wake_length core_radius)
foreach(wing_index RANGE 0 1)
    list(GET finite_wing_shapes ${wing_index} wing_shape)
    foreach(series_index RANGE 0 2)
        list(GET finite_wing_series ${series_index} series)
        set(test_name coupling.finite_wing_${series}.${wing_shape})
        set(target uvlas_test_coupling_finite_wing_${series}_${wing_shape})
        uvlas_add_test(${test_name}
            LABELS V-AERO verification
            SOURCES coupling/finite_wing_steady_test.cpp
            LIBS uvlas_coupling Boost::multiprecision nlohmann_json::nlohmann_json)
        target_include_directories(${target} PRIVATE
            "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/tests")
        target_compile_definitions(${target} PRIVATE
            UVLAS_FINITE_WING_INDEX=${wing_index}
            UVLAS_FINITE_WING_SERIES=${series_index}
            UVLAS_FINITE_WING_CASE_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-case-v1.json"
            UVLAS_FINITE_WING_STEADY_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-steady-v1.json"
            UVLAS_FINITE_WING_POLARS_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-polars-v1.json"
            UVLAS_FINITE_WING_SENSITIVITY_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-wake-core-v1.json"
            UVLAS_FINITE_WING_SPAN_LINES_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-span-lines-v1.json")
        # Each shape keeps the paired angles or the members of a sensitivity series together.
        set_tests_properties(${test_name} PROPERTIES
            TIMEOUT "$<IF:$<CONFIG:Debug>,720,150>")
    endforeach()
endforeach()
set(finite_wing_drag_grids m2n4 m4n8)
set(UVLAS_FORMAL_HARMONIC_FIXTURE "" CACHE FILEPATH
    "Optional frozen product-verification input for the three formal harmonic wing grids")
if(UVLAS_FORMAL_HARMONIC_FIXTURE)
    get_filename_component(formal_harmonic_fixture "${UVLAS_FORMAL_HARMONIC_FIXTURE}"
        ABSOLUTE BASE_DIR "${PROJECT_SOURCE_DIR}")
    if(NOT EXISTS "${formal_harmonic_fixture}")
        message(FATAL_ERROR "Formal harmonic fixture not found: ${formal_harmonic_fixture}")
    endif()
endif()
set(UVLAS_FORMAL_WING_GEOMETRY "" CACHE FILEPATH
    "Optional independent geometry fixture for the M128/N192 finite-wing checks")
option(UVLAS_FORMAL_WING_PRODUCT "Run the M128/N192 steady circulation and drag checks" OFF)
if(UVLAS_FORMAL_WING_PRODUCT AND NOT UVLAS_FORMAL_WING_GEOMETRY)
    message(FATAL_ERROR "UVLAS_FORMAL_WING_PRODUCT requires UVLAS_FORMAL_WING_GEOMETRY")
endif()
if(UVLAS_FORMAL_WING_GEOMETRY)
    get_filename_component(formal_wing_fixture "${UVLAS_FORMAL_WING_GEOMETRY}"
        ABSOLUTE BASE_DIR "${PROJECT_SOURCE_DIR}")
    if(NOT EXISTS "${formal_wing_fixture}")
        message(FATAL_ERROR "Formal finite-wing geometry fixture not found: ${formal_wing_fixture}")
    endif()
    list(APPEND finite_wing_drag_grids m128n192_geometry)
    if(UVLAS_FORMAL_WING_PRODUCT)
        list(APPEND finite_wing_drag_grids m128n192_product)
    endif()
endif()
foreach(wing_index RANGE 0 1)
    list(GET finite_wing_shapes ${wing_index} wing_shape)
    foreach(grid IN LISTS finite_wing_drag_grids)
        list(FIND finite_wing_drag_grids ${grid} level)
        set(refinement_fixture "${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-drag-refinement-v1.json")
        if(grid MATCHES "^m128n192_")
            set(refinement_fixture "${formal_wing_fixture}")
            set(level 0)
        endif()
        set(test_name coupling.finite_wing_drag_refinement.${wing_shape}.${grid})
        set(target uvlas_test_coupling_finite_wing_drag_refinement_${wing_shape}_${grid})
        uvlas_add_test(${test_name}
            LABELS V-AERO verification
            SOURCES coupling/finite_wing_steady_test.cpp
            LIBS uvlas_coupling Boost::multiprecision nlohmann_json::nlohmann_json)
        target_include_directories(${target} PRIVATE
            "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/tests")
        target_compile_definitions(${target} PRIVATE
            UVLAS_FINITE_WING_INDEX=${wing_index}
            UVLAS_FINITE_WING_SERIES=3
            UVLAS_FINITE_WING_REFINEMENT_LEVEL=${level}
            UVLAS_FINITE_WING_CASE_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-case-v1.json"
            UVLAS_FINITE_WING_STEADY_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-steady-v1.json"
            UVLAS_FINITE_WING_POLARS_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-polars-v1.json"
            UVLAS_FINITE_WING_SENSITIVITY_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-wake-core-v1.json"
            UVLAS_FINITE_WING_SPAN_LINES_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-span-lines-v1.json"
            UVLAS_FINITE_WING_REFINEMENT_FIXTURE="${refinement_fixture}"
            UVLAS_HARMONIC_M2N4_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/finite-wing-harmonic-m2n4-v1.json")
        if((WIN32 OR CMAKE_SYSTEM_NAME STREQUAL "Linux") AND wing_index EQUAL 0 AND
           grid STREQUAL "m2n4")
            target_sources(${target} PRIVATE coupling/checkpoint_closed_contour_test_support.cpp)
            target_compile_definitions(${target} PRIVATE UVLAS_CONTOUR_WORKER_CHECKPOINT_PROBE)
            add_test(NAME io.checkpoint_closed_contour_process COMMAND "${CMAKE_COMMAND}"
                "-DPROBE=$<TARGET_FILE:${target}>" "-DWORK_ROOT=${CMAKE_CURRENT_BINARY_DIR}"
                -P "${CMAKE_CURRENT_SOURCE_DIR}/io/check_checkpoint_closed_contour.cmake")
            set_tests_properties(io.checkpoint_closed_contour_process PROPERTIES
                LABELS "IO4-06;N4-06;QA-06;V-AERO;integration;negative;verification" TIMEOUT 720)
        endif()
        if(UVLAS_FORMAL_HARMONIC_FIXTURE AND wing_index EQUAL 0 AND grid STREQUAL "m2n4")
            target_compile_definitions(${target} PRIVATE
                UVLAS_FORMAL_HARMONIC_FIXTURE="${formal_harmonic_fixture}")
            foreach(frequency IN ITEMS k005 k020 k080)
                set(harmonic_test coupling.finite_wing_harmonic.${frequency})
                add_test(NAME ${harmonic_test} COMMAND ${target} "[${frequency}][.formal-harmonic]")
                set_tests_properties(${harmonic_test} PROPERTIES LABELS "V-AERO;verification"
                    RUN_SERIAL TRUE TIMEOUT 18000)
            endforeach()
        endif()
        set(drag_timeout 1200)
        if(grid STREQUAL "m4n8")
            # FW-V02 took 1321 seconds with MSVC Debug. Keep the Release limit fixed.
            set(drag_timeout "$<IF:$<CONFIG:Debug>,1800,1200>")
        elseif(grid MATCHES "^m128n192_")
            target_compile_definitions(${target} PRIVATE UVLAS_FINITE_WING_FORMAL_GEOMETRY)
            if(grid STREQUAL "m128n192_product")
                target_compile_definitions(${target} PRIVATE
                    UVLAS_FINITE_WING_FORMAL_PRODUCT
                    UVLAS_FINITE_WING_COMMON_LIMIT="${PROJECT_SOURCE_DIR}/rd/aero/finite-wing/records/drag-common-limit-result.json")
                set_tests_properties(${test_name} PROPERTIES RUN_SERIAL TRUE)
            endif()
        endif()
        set_tests_properties(${test_name} PROPERTIES TIMEOUT ${drag_timeout})
    endforeach()
endforeach()
set(multiple_surface_cases steady loads)
foreach(native_loads RANGE 0 1)
    list(GET multiple_surface_cases ${native_loads} mode)
    set(test_name coupling.multiple_surface_${mode})
    set(target uvlas_test_coupling_multiple_surface_${mode})
    set(mode_options TIMEOUT "$<IF:$<CONFIG:Debug>,720,150>")
    if(native_loads)
        # The full frozen load observation repeats the qualified action at every
        # load point. The matrix and work regression still runs in every build.
        set(mode_options TIMEOUT 420 CONFIGURATIONS Release)
    endif()
    uvlas_add_test(${test_name}
        LABELS V-MULTI verification
        SOURCES coupling/multiple_surface_steady_test.cpp
        LIBS uvlas_coupling Boost::multiprecision nlohmann_json::nlohmann_json
        ${mode_options})
    target_include_directories(${target} PRIVATE
        "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/tests")
    target_compile_definitions(${target} PRIVATE
        UVLAS_MULTIPLE_SURFACE_NATIVE_LOADS=${native_loads}
        UVLAS_MULTIPLE_SURFACE_FIXTURE="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/multiple-surface-steady-v1.json")
    if(native_loads AND TEST "${test_name}")
        set_tests_properties(${test_name} PROPERTIES RUN_SERIAL TRUE)
    endif()
endforeach()
uvlas_add_test(coupling.case_motion
    LABELS V-AERO property negative verification
    SOURCES coupling/case_motion_test.cpp
    LIBS uvlas_coupling Boost::multiprecision)
target_include_directories(uvlas_test_coupling_case_motion PRIVATE
    "${PROJECT_SOURCE_DIR}/src")

uvlas_add_test(coupling.case_motion_time_series
    LABELS V-AERO property negative verification
    SOURCES coupling/case_motion_time_series_test.cpp
    LIBS uvlas_coupling Boost::multiprecision nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_coupling_case_motion_time_series PRIVATE
    "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/tests")

uvlas_add_test(coupling.case_structural_pg_support
    LABELS V-PG property negative verification
    TIMEOUT 180
    SOURCES coupling/case_structural_pg_support_test.cpp
    LIBS uvlas_coupling Boost::multiprecision nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_coupling_case_structural_pg_support PRIVATE
    "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/src/structure" "${PROJECT_SOURCE_DIR}/tests")

# Newton endpoint checks include a Case wall clock as well as the CTest timeout.
# Keep the Release fixture limits. Instrumented runs require both budgets to
# cover the same arithmetic, including a rejected solve before the supported step.
set(beam_reference_timeout "$<IF:$<CONFIG:Debug>,900,120>")
set(beam_endpoint_timeout "$<IF:$<CONFIG:Debug>,2400,480>")
# The eccentric free beam now advances three loaded steps instead of two.
# Scale only the complete CTest run, keeping the per-step Case budget.
set(beam_free_series_timeout "$<IF:$<CONFIG:Debug>,3600,720>")
set(beam_wall_seconds "$<IF:$<CONFIG:Debug>,2280,0>")
if(UVLAS_SANITIZERS)
    set(beam_reference_timeout 1800)
    set(beam_endpoint_timeout 3600)
    set(beam_free_series_timeout 5400)
    set(beam_wall_seconds 3480)
elseif(WIN32)
    set(beam_reference_timeout "$<IF:$<CONFIG:Debug>,2400,180>")
    set(beam_endpoint_timeout "$<IF:$<CONFIG:Debug>,7200,480>")
    set(beam_free_series_timeout "$<IF:$<CONFIG:Debug>,10800,720>")
    set(beam_wall_seconds "$<IF:$<CONFIG:Debug>,7080,0>")
endif()
set(beam_bdf2_reference "Physical beam BDF2 uses the committed Case history and its exact clock")
uvlas_add_test(coupling.case_beam_reference
    LABELS V-BEAM property negative verification
    TEST_SPEC "~${beam_bdf2_reference}"
    TIMEOUT ${beam_reference_timeout}
    SOURCES coupling/case_beam_reference_test.cpp
    LIBS uvlas_coupling uvlas_app_io Boost::multiprecision nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_coupling_case_beam_reference PRIVATE
    "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/tests")
set(beam_pg_sources
    structure/pg_beam_mixed_shell.cpp structure/pg_beam_modal_fixture.cpp
    structure/pg_beam_modal_solve.cpp structure/pg_beam_modal_spectrum.cpp)
if(CMAKE_CONFIGURATION_TYPES OR CMAKE_BUILD_TYPE STREQUAL "Release")
    # Do not build dense QR and SVD checks in the Windows Debug beam shards.
    foreach(source IN LISTS beam_pg_sources)
        target_sources(uvlas_test_coupling_case_beam_reference PRIVATE
            $<$<CONFIG:Release>:${source}>)
    endforeach()
    target_include_directories(uvlas_test_coupling_case_beam_reference PRIVATE
        "$<$<CONFIG:Release>:${PROJECT_SOURCE_DIR}/src/structure>")
    target_link_libraries(uvlas_test_coupling_case_beam_reference PRIVATE
        $<$<CONFIG:Release>:uvlas::eigen>)
    set(beam_pg_configs)
    if(CMAKE_CONFIGURATION_TYPES)
        set(beam_pg_configs CONFIGURATIONS Release)
    endif()
    add_test(NAME coupling.case_beam_pg_modes
        COMMAND uvlas_test_coupling_case_beam_reference "[.beam-pg-modes]" ${beam_pg_configs})
    set_tests_properties(coupling.case_beam_pg_modes PROPERTIES
        LABELS "verification;V-JOINT;V-PG;V-BEAM" TIMEOUT 600)
    add_test(NAME coupling.case_beam_pg_prepare
        COMMAND uvlas_test_coupling_case_beam_reference "[.beam-pg-prepare]" ${beam_pg_configs})
    set_tests_properties(coupling.case_beam_pg_prepare PROPERTIES
        LABELS "verification;negative;V-JOINT;V-PG;V-BEAM" TIMEOUT 900)
else()
    # Supply a complete compilation database for Linux Debug clang-tidy.
    add_library(uvlas_test_pg_beam_modes OBJECT EXCLUDE_FROM_ALL ${beam_pg_sources})
    uvlas_configure_target(uvlas_test_pg_beam_modes)
    target_include_directories(uvlas_test_pg_beam_modes PRIVATE
        "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/src/structure" "${PROJECT_SOURCE_DIR}/tests")
    target_link_libraries(uvlas_test_pg_beam_modes PRIVATE
        Catch2::Catch2WithMain uvlas_structure Boost::headers uvlas::eigen)
endif()
if(MSVC)
    # The fixed-width beam jets and live Case state exceed the default PE stack.
    target_link_options(uvlas_test_coupling_case_beam_reference PRIVATE /STACK:16777216)
endif()
set(beam_modal_record "${PROJECT_SOURCE_DIR}/rd/structure/beam/records/beam-se3-physical-v4-result.json")
file(SHA256 "${beam_modal_record}" beam_modal_sha)
if(NOT beam_modal_sha STREQUAL "95a8afeeee1f350736efaeedc2167754fb2a44c560fb7a69aca2c4158eed46d7")
    message(FATAL_ERROR "V-BEAM frozen physical v4 record differs from the adoption audit")
endif()
set(beam_cut_record "${PROJECT_SOURCE_DIR}/rd/structure/integration/records/structural-recovery-result.json")
file(SHA256 "${beam_cut_record}" beam_cut_sha)
if(NOT beam_cut_sha STREQUAL "d6a85738a4db03bb26562d48dc7b96efe9d5e928ec90aca72b5928eb4a34e234")
    message(FATAL_ERROR "SI-D06 beam cut recovery record differs from the adoption audit")
endif()
foreach(weld_schedule IN ITEMS step event chart)
    add_test(NAME coupling.case_beam_weld_${weld_schedule}
        COMMAND uvlas_test_coupling_case_beam_reference "[.beam-weld-${weld_schedule}]")
    set_tests_properties(coupling.case_beam_weld_${weld_schedule} PROPERTIES
        LABELS "V-BEAM;BM-D05;BM-D06;N4-05;CN-D04;FD-05;J1-D01;verification;negative"
        RESOURCE_LOCK beam_newton TIMEOUT ${beam_free_series_timeout})
endforeach()
add_test(NAME coupling.case_beam_weld_bend_time
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-weld-bend-time]")
set_tests_properties(coupling.case_beam_weld_bend_time PROPERTIES
    LABELS "V-BEAM;BM-D01;BM-D05;BM-D06;N4-05;CN-D04;FD-05;J1-D01;verification;negative"
    TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_body_gravity
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-body-gravity]")
set_tests_properties(coupling.case_beam_body_gravity PROPERTIES
    LABELS "V-BEAM;V-JOINT;BM-D01;BM-D05;BM-D06;N4-05;CN-D04;CN-D05;CN-D06;FD-05;J1-D01;verification;negative"
    TIMEOUT ${beam_endpoint_timeout})
# Leave 60 s per step outside the release Case budget of 3 x 300 s.
# Debug and sanitizer runs already allow for the instrumented Case budget.
set(beam_tip_restart_timeout "$<IF:$<CONFIG:Debug>,${beam_free_series_timeout},1080>")
if(UVLAS_SANITIZERS)
    set(beam_tip_restart_timeout "${beam_free_series_timeout}")
endif()
add_test(NAME coupling.case_beam_tip_restart
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-tip-restart]")
set_tests_properties(coupling.case_beam_tip_restart PROPERTIES
    LABELS "V-BEAM;V-JOINT;BM-D01;BM-D05;BM-D06;N4-05;CN-D04;CN-D05;CN-D06;FD-05;J1-D01;verification;negative"
    TIMEOUT ${beam_tip_restart_timeout})
add_test(NAME coupling.case_beam_tip_spin
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-tip-spin]")
set_tests_properties(coupling.case_beam_tip_spin PROPERTIES
    LABELS "V-BEAM;V-JOINT;BM-D01;BM-D05;BM-D06;N4-05;CN-D04;CN-D05;CN-D06;FD-05;J1-D01;verification;negative"
    TIMEOUT ${beam_tip_restart_timeout})
add_test(NAME coupling.case_beam_particle_bend
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-particle-bend]")
set_tests_properties(coupling.case_beam_particle_bend PROPERTIES
    LABELS "V-BEAM;BM-D01;BM-D05;BM-D06;N4-05;CN-D04;CN-D05;CN-D06;FD-05;J1-D01;verification;negative"
    TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_particle_time
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-particle-time]")
set_tests_properties(coupling.case_beam_particle_time PROPERTIES
    LABELS "V-BEAM;BM-D05;BM-D06;N4-05;CN-D04;CN-D05;CN-D06;FD-05;J1-D01;verification;negative"
    TIMEOUT ${beam_free_series_timeout})
add_test(NAME coupling.case_beam_weld_time
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-weld-time]")
set_tests_properties(coupling.case_beam_weld_time PROPERTIES
    LABELS "V-BEAM;BM-D05;BM-D06;N4-05;CN-D04;FD-05;J1-D01;verification;negative"
    TIMEOUT ${beam_free_series_timeout})
add_test(NAME coupling.case_beam_initial_weld
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-initial-weld]")
set_tests_properties(coupling.case_beam_initial_weld PROPERTIES
    LABELS "V-BEAM;BM-D05;BM-D06;N4-05;CN-D04;FD-05;verification;negative"
    TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_transverse
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-transverse]")
set_tests_properties(coupling.case_beam_transverse PROPERTIES
    LABELS "V-BEAM;V-RECOVER;BM-D01;BM-D06;BM-D08;SI-D06;CN-D04;FD-05;verification;negative" TIMEOUT ${beam_endpoint_timeout})
target_compile_definitions(uvlas_test_coupling_case_beam_reference PRIVATE
    UVLAS_NASTRAN_BEAM_DIR="${PROJECT_SOURCE_DIR}/tests/io/fixtures/nastran-weld-v1")
add_test(NAME coupling.case_nastran_weld
    COMMAND uvlas_test_coupling_case_beam_reference "[.nastran-weld]")
set_tests_properties(coupling.case_nastran_weld PROPERTIES
    LABELS "V-BEAM;IO4-03;BM-D06;CN-D04;FD-05;verification;negative" TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_reference_weld
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-weld]")
set_tests_properties(coupling.case_beam_reference_weld PROPERTIES
    LABELS "V-BEAM;BM-D06;CN-D04;FD-05;verification" TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_reference_tip_gyro
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-tip-gyro]")
set_tests_properties(coupling.case_beam_reference_tip_gyro PROPERTIES
    LABELS "V-BEAM;V-JOINT;BM-D05;CN-D05;CN-D06;FD-05;N4-05;verification"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_reference_tip_body
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-tip-body]")
set_tests_properties(coupling.case_beam_reference_tip_body PROPERTIES
    LABELS "V-BEAM;V-JOINT;CN-D05;CN-D06;BM-D06;EIG-03;FD-05;verification;negative"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_reference_particles
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-particles]")
set_tests_properties(coupling.case_beam_reference_particles PROPERTIES
    LABELS "V-BEAM;V-JOINT;CN-D05;CN-D06;BM-D06;EIG-03;FD-05;verification;negative"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_reference_cut
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-cut]")
set_tests_properties(coupling.case_beam_reference_cut PROPERTIES
    LABELS "V-BEAM;V-RECOVER;BM-D02;BM-D03;BM-D07;SI-D06;verification;negative"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_reference_frame
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-frame]")
set_tests_properties(coupling.case_beam_reference_frame PROPERTIES
    LABELS "V-BEAM;BM-D01;BM-D06;BM-D08;verification;negative"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_reference_origin
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-origin]")
set_tests_properties(coupling.case_beam_reference_origin PROPERTIES
    LABELS "V-BEAM;BM-D01;BM-D02;BM-D03;BM-D05;BM-D06;verification;negative"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_reference_patch
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-patch]")
set_tests_properties(coupling.case_beam_reference_patch PROPERTIES
    LABELS "V-BEAM;BM-D01;BM-D02;BM-D07;BM-D08;verification;negative" TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_reference_bending
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-bending]")
set_tests_properties(coupling.case_beam_reference_bending PROPERTIES
    LABELS "V-BEAM;BM-D01;BM-D06;BM-D08;verification" TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_weld_linear_tip
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-weld-linear-tip]")
set_tests_properties(coupling.case_beam_weld_linear_tip PROPERTIES
    LABELS "V-BEAM;BM-D01;BM-D02;BM-D06;CN-D04;FD-05;verification"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_weld_spectrum
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-weld-spectrum]")
set_tests_properties(coupling.case_beam_weld_spectrum PROPERTIES
    LABELS "V-BEAM;N4-07;BM-D01;BM-D03;CN-D04;FD-05;EIG-03;verification;negative"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_free_series_timeout})
add_test(NAME coupling.case_beam_weld_curved
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-weld-curved]")
set_tests_properties(coupling.case_beam_weld_curved PROPERTIES
    LABELS "V-BEAM;BM-D01;BM-D06;SI-D04;SI-D05;SI-D09;CN-D04;FD-05;EIG-06;verification;negative"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_weld_follower
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-weld-follower]")
set_tests_properties(coupling.case_beam_weld_follower PROPERTIES
    LABELS "V-BEAM;BM-D01;BM-D06;SI-D04;SI-D09;CN-D04;FD-05;EIG-06;verification;negative"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_weld_compression
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-weld-compression]")
set_tests_properties(coupling.case_beam_weld_compression PROPERTIES
    LABELS "V-BEAM;N4-07;BM-D06;SI-D09;CN-D04;FD-05;EIG-03;EIG-06;verification;negative"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_weld_preload
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-weld-preload]")
set_tests_properties(coupling.case_beam_weld_preload PROPERTIES
    LABELS "V-BEAM;N4-07;BM-D01;BM-D06;SI-D05;SI-D09;CN-D04;FD-05;EIG-03;EIG-06;verification;negative"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_weld_damping
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-weld-damping]")
set_tests_properties(coupling.case_beam_weld_damping PROPERTIES
    LABELS "V-BEAM;BM-D01;SI-D05;SI-D09;CN-D04;FD-05;verification;negative"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_weld_rest
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-weld-rest]")
set_tests_properties(coupling.case_beam_weld_rest PROPERTIES
    LABELS "V-BEAM;BM-D01;BM-D03;CN-D04;FD-05;EIG-03;verification;negative"
    RESOURCE_LOCK beam_newton TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_reference_fixed_free
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-fixed-free]")
set_tests_properties(coupling.case_beam_reference_fixed_free PROPERTIES
    LABELS "V-BEAM;BM-D01;BM-D03;EIG-03;verification" TIMEOUT ${beam_endpoint_timeout})
target_compile_definitions(uvlas_test_coupling_case_beam_reference PRIVATE
    UVLAS_BEAM_CUT_RECORD="${beam_cut_record}"
    UVLAS_BEAM_MODAL_RECORD="${beam_modal_record}"
    UVLAS_BEAM_WALL_SECONDS=${beam_wall_seconds}
    UVLAS_BEAM_SECTION_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-section-v1.json"
    UVLAS_BEAM_LOG_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-reference-log-v1.json"
    UVLAS_BEAM_REFERENCE_MASS_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-reference-mass-v1.json"
    UVLAS_BEAM_CURRENT_MASS_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-current-mass-v1.json"
    UVLAS_BEAM_CURRENT_INERTIA_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-current-inertia-v1.json"
    UVLAS_BEAM_CURRENT_NEWTON_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-current-newton-v1.json"
    UVLAS_BEAM_CURRENT_STRUCTURE_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-current-structure-v1.json"
    UVLAS_BEAM_CURRENT_LOADS_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-current-loads-v1.json"
    UVLAS_BEAM_FIXED_SUPPORT_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-fixed-support-v1.json"
    UVLAS_BEAM_INITIAL_STRUCTURE_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-initial-structure-v1.json"
    UVLAS_BEAM_INITIAL_BLOCK_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-initial-block-v1.json"
    UVLAS_BEAM_DENSE_INITIAL_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-dense-initial-v1.json"
    UVLAS_BEAM_BDF2_WORLD_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-bdf2-world-v1.json"
    UVLAS_BEAM_UNIFORM_TRANSIENT_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-uniform-transient-v1.json"
    UVLAS_BEAM_LOADED_FIRST_FIXTURE="${PROJECT_SOURCE_DIR}/tests/structure/fixtures/beam-loaded-first-v1.json")
function(uvlas_add_beam_bdf2_reference suffix)
    set(name "coupling.case_beam_reference_bdf2_${suffix}")
    add_test(NAME "${name}" COMMAND uvlas_test_coupling_case_beam_reference
        "${beam_bdf2_reference}" ${ARGN})
    set_tests_properties("${name}" PROPERTIES
        LABELS "V-BEAM;property;negative;verification" TIMEOUT ${beam_reference_timeout})
endfunction()
uvlas_add_beam_bdf2_reference(centred --section "Centred section")
uvlas_add_beam_bdf2_reference(eccentric_unloaded
    --section "Thin section with eccentric anisotropic inertia" --section "Unloaded")
uvlas_add_beam_bdf2_reference(eccentric_member_loads
    --section "Thin section with eccentric anisotropic inertia" --section "With prescribed loads")
uvlas_add_beam_bdf2_reference(eccentric_analysis_loads
    --section "Thin section with eccentric anisotropic inertia"
    --section "With Analysis loads only and a force owned by another beam")
uvlas_add_beam_bdf2_reference(eccentric_mixed_loads
    --section "Thin section with eccentric anisotropic inertia"
    --section "With independent declarations in both scopes")
add_test(NAME coupling.case_beam_loaded_first
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-loaded-startup]")
set_tests_properties(coupling.case_beam_loaded_first PROPERTIES
    LABELS "V-BEAM;N4-05;verification" TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_supported_first
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-supported-first]")
set_tests_properties(coupling.case_beam_supported_first PROPERTIES
    LABELS "V-BEAM;N4-05;verification;negative" TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_supported_second
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-supported-second]")
set_tests_properties(coupling.case_beam_supported_second PROPERTIES
    LABELS "V-BEAM;N4-05;verification" TIMEOUT ${beam_endpoint_timeout})
add_test(NAME coupling.case_beam_supported_restart
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-supported-restart]")
set_tests_properties(coupling.case_beam_supported_restart PROPERTIES
    LABELS "V-BEAM;N4-05;verification;negative" TIMEOUT ${beam_free_series_timeout})
add_test(NAME coupling.case_beam_supported_event
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-supported-event]")
set_tests_properties(coupling.case_beam_supported_event PROPERTIES
    LABELS "V-BEAM;N4-05;verification;negative" TIMEOUT ${beam_free_series_timeout})
add_test(NAME coupling.case_beam_material
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-material]")
set_tests_properties(coupling.case_beam_material PROPERTIES
    LABELS "V-BEAM;N4-05;verification" TIMEOUT ${beam_free_series_timeout})
add_test(NAME coupling.case_beam_loaded_chart
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-loaded-chart]")
set_tests_properties(coupling.case_beam_loaded_chart PROPERTIES
    LABELS "V-BEAM;N4-05;verification;negative" TIMEOUT ${beam_free_series_timeout})
add_test(NAME coupling.case_beam_loaded_second
    COMMAND uvlas_test_coupling_case_beam_reference "[.beam-loaded-second]")
set_tests_properties(coupling.case_beam_loaded_second PROPERTIES
    LABELS "V-BEAM;N4-05;verification" TIMEOUT ${beam_free_series_timeout})

# A parallel CTest run should not place several loaded Newton series under
# their independent Case wall limits at once. Other tests may still overlap.
set_tests_properties(
    coupling.case_beam_loaded_first coupling.case_beam_supported_first
    coupling.case_beam_loaded_second coupling.case_beam_supported_second
    coupling.case_beam_supported_restart coupling.case_beam_supported_event
    coupling.case_beam_loaded_chart coupling.case_beam_material
    coupling.case_beam_transverse coupling.case_beam_initial_weld coupling.case_beam_weld_time
    coupling.case_beam_particle_time coupling.case_beam_particle_bend coupling.case_beam_body_gravity
    coupling.case_beam_tip_restart coupling.case_beam_tip_spin coupling.case_beam_weld_bend_time
    PROPERTIES RESOURCE_LOCK beam_newton)

uvlas_add_test(coupling.case_pg_support_motion
    LABELS V-PG V-AERO property negative verification
    TIMEOUT 180
    TEST_SPEC "~[case-pg-chart-entry]~[mixed-gust-newton]~[mixed-jvp-newton]~[mixed-kinematic]~[mixed-displacement]~[.mixed-dynamic]~[mixed-step-inputs]~[mixed-startup]"
    SOURCES coupling/case_pg_support_motion_test.cpp
    LIBS uvlas_coupling Boost::multiprecision nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_coupling_case_pg_support_motion PRIVATE
    "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/src/structure" "${PROJECT_SOURCE_DIR}/tests")
# The Schur test re-solves circulation for 24 directions. The joint tests probe
# their 26 or 27 actions only after the solve, as an independent LU comparison.
# Keep their independent time allowances separate from the short assembly checks.
add_test(NAME coupling.mixed_startup
    COMMAND uvlas_test_coupling_case_pg_support_motion "[mixed-startup]")
set_tests_properties(coupling.mixed_startup PROPERTIES
    LABELS "integration;negative;verification;V-PG;V-AERO;J1-D03"
    TIMEOUT "$<IF:$<CONFIG:Debug>,1800,600>")
add_test(NAME coupling.mixed_step_inputs
    COMMAND uvlas_test_coupling_case_pg_support_motion "[mixed-step-inputs]")
set_tests_properties(coupling.mixed_step_inputs PROPERTIES
    LABELS "integration;negative;verification;V-PG;V-AERO"
    TIMEOUT "$<IF:$<CONFIG:Debug>,1800,600>")
option(UVLAS_VERIFY_MIXED_NEWTON "Run the complete mixed Case Newton and direct force verification" OFF)
if(UVLAS_VERIFY_MIXED_NEWTON)
    add_test(NAME coupling.mixed_three_steps
        COMMAND uvlas_test_coupling_case_pg_support_motion "[.mixed-three-steps]")
    set_tests_properties(coupling.mixed_three_steps PROPERTIES
        LABELS "integration;verification;negative;V-PG;V-AERO;J1-D01;J1-D02;J1-D03"
        TIMEOUT 28800)
    add_test(NAME coupling.mixed_sliding_retirement
        COMMAND uvlas_test_coupling_case_pg_support_motion "[.mixed-sliding-retirement]")
    set_tests_properties(coupling.mixed_sliding_retirement PROPERTIES
        LABELS "integration;verification;negative;V-PG;V-AERO;J1-D01;J1-D02;J1-D03"
        TIMEOUT 28800)
    add_test(NAME coupling.mixed_repeated_retirement
        COMMAND uvlas_test_coupling_case_pg_support_motion "[.mixed-repeated-retirement]")
    set_tests_properties(coupling.mixed_repeated_retirement PROPERTIES
        LABELS "integration;verification;negative;V-PG;V-AERO;J1-D01;J1-D02;J1-D03"
        TIMEOUT 28800)
    add_test(NAME coupling.mixed_one_retirement
        COMMAND uvlas_test_coupling_case_pg_support_motion "[.mixed-one-retirement]")
    set_tests_properties(coupling.mixed_one_retirement PROPERTIES
        LABELS "integration;verification;negative;V-PG;V-AERO;J1-D01;J1-D02;J1-D03"
        TIMEOUT 28800)
    add_test(NAME coupling.mixed_two_steps
        COMMAND uvlas_test_coupling_case_pg_support_motion "[.mixed-two-steps]")
    set_tests_properties(coupling.mixed_two_steps PROPERTIES
        LABELS "integration;verification;negative;V-PG;V-AERO;J1-D01;J1-D02;J1-D03"
        TIMEOUT 28800)
    add_test(NAME coupling.mixed_first
        COMMAND uvlas_test_coupling_case_pg_support_motion "[.mixed-first]")
    set_tests_properties(coupling.mixed_first PROPERTIES
        LABELS "integration;verification;V-PG;V-AERO;J1-D01;J1-D02;J1-D03"
        TIMEOUT 28800)
    add_test(NAME coupling.mixed_dynamic
        COMMAND uvlas_test_coupling_case_pg_support_motion "[.mixed-dynamic]")
    set_tests_properties(coupling.mixed_dynamic PROPERTIES
        LABELS "integration;verification;V-PG;V-AERO;J1-D01;J1-D02"
        TIMEOUT 28800)
endif()
add_test(NAME coupling.mixed_displacement
    COMMAND uvlas_test_coupling_case_pg_support_motion "[mixed-displacement]")
add_test(NAME coupling.mixed_kinematic
    COMMAND uvlas_test_coupling_case_pg_support_motion "[mixed-kinematic]")
add_test(NAME coupling.mixed_jvp_newton
    COMMAND uvlas_test_coupling_case_pg_support_motion "[mixed-jvp-newton]")
add_test(NAME coupling.mixed_gust_newton
    COMMAND uvlas_test_coupling_case_pg_support_motion "[mixed-gust-newton]")
set_tests_properties(coupling.mixed_gust_newton coupling.mixed_jvp_newton coupling.mixed_kinematic coupling.mixed_displacement PROPERTIES
    LABELS "integration;negative;verification;V-PG;V-AERO"
    TIMEOUT "$<IF:$<CONFIG:Debug>,3600,900>")
if(UVLAS_SANITIZERS AND NOT MSVC)
    set_tests_properties(coupling.mixed_gust_newton coupling.mixed_jvp_newton coupling.mixed_kinematic coupling.mixed_displacement PROPERTIES TIMEOUT 5400)
endif()
add_test(NAME coupling.case_pg_chart_entry
    COMMAND uvlas_test_coupling_case_pg_support_motion "[case-pg-chart-entry]")
set_tests_properties(coupling.case_pg_chart_entry PROPERTIES
    LABELS "integration;verification;V-PG" TIMEOUT "$<IF:$<CONFIG:Debug>,300,180>")
# Run all exact PG preparations in Release. The same executable runs the
# two-layer Case preparation and its negative checks in every configuration.
if(CMAKE_CONFIGURATION_TYPES OR CMAKE_BUILD_TYPE STREQUAL "Release")
    set(frozen_pg_configs)
    if(CMAKE_CONFIGURATION_TYPES)
        set(frozen_pg_configs CONFIGURATIONS Release)
    endif()
    add_test(NAME coupling.frozen_case_pg_reference
        COMMAND "${Python3_EXECUTABLE}" -m tools.qa.vpg_product_reference
            "$<TARGET_FILE:uvlas_test_coupling_case_pg_support_motion>"
        ${frozen_pg_configs})
    set_tests_properties(coupling.frozen_case_pg_reference PROPERTIES
        WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
        LABELS "integration;verification;V-PG"
        TIMEOUT 600)
endif()

uvlas_add_test(coupling.case_motion_frame
    LABELS V-AERO property negative verification
    SOURCES coupling/case_motion_frame_test.cpp
    LIBS uvlas_coupling Boost::multiprecision nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_coupling_case_motion_frame PRIVATE
    "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/tests")

uvlas_add_test(io.case_schema
    LABELS unit property negative verification
    SOURCES io/case_schema_test.cpp io/case_schema_intrinsic_test.cpp io/case_schema_cross_test.cpp io/case_schema_fragments_test.cpp io/case_schema_inventory_test.cpp
    LIBS uvlas_io nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_io_case_schema PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
uvlas_add_test(io.case_schema_resources
    LABELS property negative verification
    SOURCES io/case_schema_resource_test.cpp
    LIBS uvlas_io_audit Threads::Threads)
target_include_directories(uvlas_test_io_case_schema_resources PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
uvlas_enable_allocation_audit(uvlas_test_io_case_schema_resources)
uvlas_require_audited_dependencies(uvlas_test_io_case_schema_resources)
if(UVLAS_SANITIZERS AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
    # Both full schema suites reached the default 60 s on GCC 14 with
    # ASan/UBSan. Give these runners a separate, bounded test time.
    set_tests_properties(io.case_schema io.case_schema_resources PROPERTIES TIMEOUT 300)
    # Exact coefficient work and the full circulation path are slower under ASan and UBSan.
    set_tests_properties(structure.pg_conditioning PROPERTIES TIMEOUT 600)
    set_tests_properties(coupling.case_uniform_flow PROPERTIES TIMEOUT 300)
endif()

uvlas_add_test(io.reference_root_plan
    LABELS integration property negative verification
    SOURCES io/reference_root_plan_test.cpp
    LIBS uvlas_io nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_io_reference_root_plan PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
uvlas_add_test(io.reference_dependency_walk
    LABELS unit property negative verification
    SOURCES io/reference_dependency_walk_test.cpp
    LIBS uvlas_io)
target_include_directories(uvlas_test_io_reference_dependency_walk
    PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
uvlas_add_test(io.reference_declarations
    LABELS unit property negative verification
    SOURCES io/reference_declarations_test.cpp
    LIBS uvlas_io nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_io_reference_declarations PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
uvlas_add_test(io.reference_declarations_resources
    LABELS property negative verification
    SOURCES io/reference_declarations_resource_test.cpp
    LIBS uvlas_io_audit nlohmann_json::nlohmann_json Threads::Threads)
target_include_directories(uvlas_test_io_reference_declarations_resources PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
uvlas_enable_allocation_audit(uvlas_test_io_reference_declarations_resources)
uvlas_require_audited_dependencies(uvlas_test_io_reference_declarations_resources)

uvlas_add_test(io.si_interval
    LABELS unit property negative verification
    SOURCES io/si_case_interval_test.cpp
    LIBS uvlas_core Boost::headers)
target_include_directories(uvlas_test_io_si_interval PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.si_case
    LABELS unit property negative verification
    SOURCES io/si_case_units_test.cpp io/si_case_ownership_test.cpp io/si_case_fragments_test.cpp io/si_case_fields_test.cpp
    LIBS uvlas_io Boost::headers)
target_include_directories(uvlas_test_io_si_case PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(io.si_case_resources
    LABELS property negative verification
    SOURCES io/si_case_resource_test.cpp
    LIBS uvlas_io_audit Threads::Threads Boost::headers)
target_include_directories(uvlas_test_io_si_case_resources PRIVATE "${PROJECT_SOURCE_DIR}/src/io")
uvlas_enable_allocation_audit(uvlas_test_io_si_case_resources)
uvlas_require_audited_dependencies(uvlas_test_io_si_case_resources)

uvlas_add_test(io.nastran_number_fields
    LABELS unit negative verification
    SOURCES io/nastran_number_fields_test.cpp
    LIBS uvlas_io)
target_include_directories(uvlas_test_io_nastran_number_fields PRIVATE "${PROJECT_SOURCE_DIR}/src/io")

uvlas_add_test(coupling.case_wing_geometry
    LABELS V-AERO V-MULTI verification negative
    SOURCES coupling/case_wing_geometry_test.cpp
    LIBS uvlas_coupling nlohmann_json::nlohmann_json)
target_include_directories(uvlas_test_coupling_case_wing_geometry PRIVATE
    "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/tests")
# Two transient starts solve both the bound and the birth-rate systems.
# Keep their budget separate from the geometry and harmonic regression.
add_test(NAME coupling.case_wing_start
    COMMAND uvlas_test_coupling_case_wing_geometry "[.wing-start]")
set_tests_properties(coupling.case_wing_start PROPERTIES
    LABELS "V-AERO;V-MULTI;UW-D03;UW-D06;UW-D08;verification;negative" TIMEOUT 600)
# Run the two full P1 wake load assemblies (68 edge velocities per
# step) in Release. Startup, parent checks and geometry run everywhere.
if(CMAKE_CONFIGURATION_TYPES OR CMAKE_BUILD_TYPE STREQUAL "Release")
    set(wing_march_configs)
    if(CMAKE_CONFIGURATION_TYPES)
        set(wing_march_configs CONFIGURATIONS Release)
    endif()
    add_test(NAME coupling.case_wing_march
        COMMAND uvlas_test_coupling_case_wing_geometry "[.wing-march]"
        ${wing_march_configs})
    set_tests_properties(coupling.case_wing_march PROPERTIES
        LABELS "V-AERO;V-MULTI;UW-D03;UW-D05;UW-D08;verification;negative" TIMEOUT 1800)
endif()
set(vmulti_small "${PROJECT_SOURCE_DIR}/tests/aero/fixtures/vmulti-harmonic-d0-m2-n8-v1.json")
file(SHA256 "${vmulti_small}" vmulti_small_sha)
if(NOT vmulti_small_sha STREQUAL "5f9b8603a48de1548c8a2e56145cbf5f51ca80772f9f2dd1d1808f080a040790")
    message(FATAL_ERROR "V-MULTI small finite-core fixture differs from its recorded SHA-256")
endif()
set(vmulti_ideal "${PROJECT_SOURCE_DIR}/tests/aero/fixtures/vmulti-harmonic-ideal-v1.json")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${vmulti_ideal}")
file(SHA256 "${vmulti_ideal}" vmulti_ideal_sha)
if(NOT vmulti_ideal_sha STREQUAL "847cc69595dfddd66f4acb445f74c13f1bdc8f5423ac867e18241b603b580115")
    message(FATAL_ERROR "V-MULTI ideal observations differ from their recorded SHA-256")
endif()
target_compile_definitions(uvlas_test_coupling_case_wing_geometry PRIVATE
    UVLAS_VMULTI_IDEAL_OBSERVATIONS="${vmulti_ideal}"
    UVLAS_WING_EDGE_CASES="${PROJECT_SOURCE_DIR}/tests/aero/fixtures/wing-edge-pairing-v1"
    UVLAS_VMULTI_SMALL_FIXTURE="${vmulti_small}")
set(UVLAS_VMULTI_FORMAL_FIXTURE "" CACHE FILEPATH "Independent finite-core V-MULTI six-grid fixture")
if(UVLAS_VMULTI_FORMAL_FIXTURE)
    get_filename_component(vmulti_fixture "${UVLAS_VMULTI_FORMAL_FIXTURE}"
        ABSOLUTE BASE_DIR "${PROJECT_SOURCE_DIR}")
    if(NOT EXISTS "${vmulti_fixture}")
        message(FATAL_ERROR "V-MULTI harmonic fixture not found: ${vmulti_fixture}")
    endif()
    file(SHA256 "${vmulti_fixture}" vmulti_formal_sha)
    if(NOT vmulti_formal_sha STREQUAL "a0d44fd777be6a42909bdad846b068e0766930fff523dec95adf0eb4e211346f")
        message(FATAL_ERROR "V-MULTI formal finite-core fixture differs from its recorded SHA-256")
    endif()
    target_compile_definitions(uvlas_test_coupling_case_wing_geometry PRIVATE
        UVLAS_VMULTI_FORMAL_FIXTURE="${vmulti_fixture}")
    foreach(condition IN ITEMS d0m4n16 d0m8n32 d5m2n8 d5m4n16 d5m8n32)
        set(name coupling.vmulti_harmonic.${condition})
        add_test(NAME ${name} COMMAND uvlas_test_coupling_case_wing_geometry
            "[${condition}][.vmulti-harmonic]")
        set_tests_properties(${name} PROPERTIES LABELS "V-MULTI;verification"
            TIMEOUT 14400 RUN_SERIAL TRUE)
    endforeach()
endif()

set(UVLAS_VMULTI_SMALL_CORE_FIXTURES "" CACHE PATH "Independent V-MULTI fixtures at a positive 1e-7 m core")
if(UVLAS_VMULTI_SMALL_CORE_FIXTURES)
    get_filename_component(vmulti_core_dir "${UVLAS_VMULTI_SMALL_CORE_FIXTURES}"
        ABSOLUTE BASE_DIR "${PROJECT_SOURCE_DIR}")
    target_compile_definitions(uvlas_test_coupling_case_wing_geometry PRIVATE
        UVLAS_VMULTI_SMALL_CORE_FIXTURES="${vmulti_core_dir}")

    function(uvlas_add_vmulti_small_core_test condition frozen_sha reference_sha)
        set(frozen "${PROJECT_SOURCE_DIR}/tests/aero/fixtures/wing-edge-pairing-v1/${condition}.json")
        set(reference "${vmulti_core_dir}/${condition}-reference.json")
        file(SHA256 "${frozen}" actual_frozen_sha)
        file(SHA256 "${reference}" actual_reference_sha)
        if(NOT actual_frozen_sha STREQUAL frozen_sha OR NOT actual_reference_sha STREQUAL reference_sha)
            message(FATAL_ERROR "V-MULTI small-core Case or reference digest differs for ${condition}")
        endif()
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${frozen}" "${reference}")
        set(name coupling.vmulti_small_core.${condition})
        add_test(NAME "${name}" COMMAND uvlas_test_coupling_case_wing_geometry
            "[${condition}][.vmulti-small-core]")
        set_tests_properties("${name}" PROPERTIES LABELS "V-MULTI;verification"
            TIMEOUT 14400 RUN_SERIAL TRUE)
    endfunction()

    uvlas_add_vmulti_small_core_test(d0-m2-n8
        3c1b172e594b47f781bdff7cb74b55270e3311bc76c35e8241f6f555e1c669ec
        f8ec7567b41a718383b12d8f3109af4ae1a0b2c14a506fa7ffc03ef362bc6d73)
    uvlas_add_vmulti_small_core_test(d0-m4-n16
        b7dabb8177107ee975d1c5cb5a1f1e9fabb02dbc7b0f2f7d9d8a8a34466df81d
        dee885c6c1ecda5eb7d6c011be7b0c1b8e2a2bb92a9cdfaaec300a701e80bdf4)
    uvlas_add_vmulti_small_core_test(d0-m8-n32
        f6e9000507c674ea88c3106cb80d3833b96816c0e63d6ccf01aaeee6f4456af5
        4c0da70712f42230357c5805f2bc441f878835ab311db08612e52d361436b19b)
    uvlas_add_vmulti_small_core_test(d5-m2-n8
        a96dddf14e8e3bc54beffe9f05b26df570e773682837b3d4c9990b17186e3819
        529872a78e8f529659a580f2023f8f0cc507bcc29fc87a060d533087a57135ac)
    uvlas_add_vmulti_small_core_test(d5-m4-n16
        ca69ce26c62e848dfb0d80e5c23cc4d7cbda2a5b8e834adcafc2455ef1a9d96e
        cd637ce1b2c9b04c4fcd13ab0d8b8cd46a6a309a31c76618173e2aa37d53967c)
    uvlas_add_vmulti_small_core_test(d5-m8-n32
        4cc3106d19eead36d6ac8080741f0223549aa91162595ea3f6c3c19fabaae926
        517ec8b908a49a4d0f57f7206ef4a443bb3fb4fc77913e80bdcaac2962c8acbb)
endif()
