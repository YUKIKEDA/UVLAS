cmake_minimum_required(VERSION 3.25)
set(VCPKG_MANIFEST_DIR "${CMAKE_CURRENT_SOURCE_DIR}/.." CACHE PATH "Pinned UVLAS dependencies")
set(VCPKG_MANIFEST_FEATURES tests CACHE STRING "Required vcpkg features")
project(uvlas_core LANGUAGES CXX)
set(CMAKE_CXX_EXTENSIONS OFF)
find_package(boost_multiprecision 1.92 CONFIG REQUIRED)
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
    aero/topology.cpp
    "${schema_table}"
    io/schema.cpp
    io/schema_dimensions.cpp
    io/document.cpp
    io/document_plan.cpp
    io/si_exact.cpp
    io/si_map.cpp
    io/si_value.cpp
    io/si_interval.cpp
    io/unit_recipe.cpp
    numeric/precision.cpp
    structure/beam.cpp
    structure/pg_coefficients.cpp
    structure/pg_dictionary.cpp
    structure/pg_rank.cpp
    structure/pg_rank_activity.cpp
    structure/pg_rank_proof.cpp
)
target_include_directories(uvlas_operators PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(uvlas_operators PUBLIC Boost::multiprecision PRIVATE Boost::hash2 nlohmann_json::nlohmann_json)
target_include_directories(uvlas_operators PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
target_compile_features(uvlas_operators PUBLIC cxx_std_23)
if(MSVC)
    target_compile_options(uvlas_operators PUBLIC /W4 /WX /permissive- /fp:strict /utf-8 /bigobj)
else()
    target_compile_options(uvlas_operators PUBLIC -Wall -Wextra -Wpedantic -Wshadow -Werror
        -Wconversion -Wsign-conversion -ffp-contract=off -fno-fast-math)
endif()

function(operator_test name source)
    add_executable(${name} ${source})
    target_link_libraries(${name} PRIVATE uvlas_operators Catch2::Catch2WithMain)
    add_test(NAME ${name} COMMAND ${name})
endfunction()
operator_test(si_exact io/test_si_exact.cpp)
operator_test(pg_coefficients structure/test_pg_coefficients.cpp)
operator_test(precision numeric/test_precision.cpp)
operator_test(topology aero/test_topology.cpp)
operator_test(kinematics aero/test_kinematics.cpp)
operator_test(unit_recipe io/test_unit_recipe.cpp)
operator_test(contact aero/test_contact.cpp)
operator_test(pg_dictionary structure/test_pg_dictionary.cpp)
operator_test(induction aero/test_induction.cpp)
operator_test(input_document io/test_document.cpp)
operator_test(pg_rank structure/test_pg_rank.cpp)
operator_test(beam structure/test_beam.cpp)
operator_test(si_map io/test_si_map.cpp)
operator_test(si_value io/test_si_value.cpp)
operator_test(schema io/test_schema.cpp)
set(schema_inputs "${CMAKE_CURRENT_BINARY_DIR}/schema-inputs")
add_custom_target(schema_fixtures
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/io/schema_fixtures.py" "${schema_inputs}"
    VERBATIM)
add_dependencies(schema schema_fixtures)
target_compile_definitions(schema PRIVATE UVLAS_SCHEMA_INPUTS="${schema_inputs}")
