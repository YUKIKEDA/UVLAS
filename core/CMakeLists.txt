cmake_minimum_required(VERSION 3.25)
set(VCPKG_MANIFEST_DIR "${CMAKE_CURRENT_SOURCE_DIR}/.." CACHE PATH "Pinned UVLAS dependencies")
set(VCPKG_MANIFEST_FEATURES tests CACHE STRING "Required vcpkg features")
project(uvlas_core LANGUAGES CXX)
set(CMAKE_CXX_EXTENSIONS OFF)
find_package(boost_multiprecision 1.92 CONFIG REQUIRED)
find_package(Eigen3 5.0.1 EXACT CONFIG REQUIRED)
find_package(boost_hash2 1.92 CONFIG REQUIRED)
find_package(nlohmann_json 3.12.0 EXACT CONFIG REQUIRED)
find_package(Catch2 3.16 CONFIG REQUIRED)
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
    aero/topology.cpp
    coupled/startup.cpp
    io/document.cpp
    io/document_plan.cpp
    io/si_exact.cpp
    io/si_map.cpp
    io/si_value.cpp
    io/si_interval.cpp
    io/unit_recipe.cpp
    numeric/precision.cpp
    numeric/known_spectrum.cpp
    structure/beam.cpp
    structure/pg_arrangement.cpp
    structure/pg_coefficients.cpp
    structure/pg_dictionary.cpp
    structure/pg_partition.cpp
    structure/pg_partition_identity.cpp
    structure/pg_plate.cpp
    structure/pg_rank.cpp
    structure/pg_reference.cpp
    structure/pg_rank_activity.cpp
    structure/pg_rank_proof.cpp
    structure/pg_chart.cpp
    structure/pg_global_constraints.cpp
    structure/pg_trace.cpp
    structure/pg_trace_rows.cpp
    structure/pg_transform.cpp
)
target_include_directories(uvlas_operators PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_compile_definitions(uvlas_operators PUBLIC EIGEN_MPL2_ONLY EIGEN_DONT_PARALLELIZE)
target_link_libraries(uvlas_operators PUBLIC Boost::multiprecision Eigen3::Eigen
    PRIVATE Boost::hash2 nlohmann_json::nlohmann_json)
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
operator_test(startup coupled/test_startup.cpp)
operator_test(known_spectrum numeric/test_known_spectrum.cpp)
operator_test(induction aero/test_induction.cpp)
operator_test(input_document io/test_document.cpp)
operator_test(pg_rank structure/test_pg_rank.cpp)
operator_test(beam structure/test_beam.cpp)
operator_test(pg_reference structure/test_pg_reference.cpp)
operator_test(pg_partition structure/test_pg_partition.cpp)
operator_test(si_map io/test_si_map.cpp)
operator_test(si_value io/test_si_value.cpp)
operator_test(p1_gauss aero/test_gauss.cpp)
operator_test(p1_query aero/test_query.cpp)
operator_test(p1_scatter aero/test_scatter.cpp)
operator_test(pg_transform structure/test_pg_transform.cpp)
operator_test(pg_plate structure/test_pg_plate.cpp)
operator_test(pg_trace structure/test_pg_trace.cpp)
operator_test(pg_chart structure/test_pg_chart.cpp)
