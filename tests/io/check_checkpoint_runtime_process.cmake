cmake_minimum_required(VERSION 3.25)

string(RANDOM LENGTH 16 ALPHABET "0123456789abcdef" suffix)
set(work "${WORK_ROOT}/checkpoint-runtime-process-${suffix}")
file(MAKE_DIRECTORY "${work}/original" "${work}/variant")

function(check_probe expected message_text probe)
    execute_process(COMMAND "${probe}" ${ARGN}
        WORKING_DIRECTORY "${work}"
        RESULT_VARIABLE result OUTPUT_VARIABLE out ERROR_VARIABLE err TIMEOUT 20)
    if(NOT "${result}" STREQUAL "${expected}" OR
       NOT "${out}" MATCHES "${message_text}" OR NOT "${err}" STREQUAL "")
        file(REMOVE_RECURSE "${work}")
        message(FATAL_ERROR "Expected ${expected} and '${message_text}' for ${ARGN}. Got ${result}: ${out}${err}")
    endif()
endfunction()

execute_process(COMMAND "${PROBE}" save original WORKING_DIRECTORY "${work}"
    RESULT_VARIABLE saved OUTPUT_VARIABLE out ERROR_VARIABLE err TIMEOUT 20)
if("${saved}" STREQUAL "77")
    file(REMOVE_RECURSE "${work}")
    message(STATUS "Runtime image process probe architecture is unsupported")
    return()
endif()
if(NOT "${saved}" STREQUAL "0" OR NOT "${out}" MATCHES "UVLAS runtime probe A" OR
   NOT "${err}" STREQUAL "")
    file(REMOVE_RECURSE "${work}")
    message(FATAL_ERROR "Live runtime image capture failed: ${saved} ${out}${err}")
endif()
check_probe(0 "UVLAS runtime probe B" "${VARIANT}" save variant)

set(original "original/checkpoint-1")
set(changed_role "original/checkpoint-2")
set(changed_worker "original/checkpoint-3")
set(changed_residual "original/checkpoint-4")
set(variant "variant/checkpoint-1")
set(runtime_chunk "chunk-environment-runtime-images.bin")
# Invariant: both producers captured different live UVLAS image digests, even though
# the five roles and the test protocol are common. Skip version word 0 (eight bytes).
file(READ "${work}/${original}/${runtime_chunk}" original_image OFFSET 8 LIMIT 32 HEX)
file(READ "${work}/${variant}/${runtime_chunk}" variant_image OFFSET 8 LIMIT 32 HEX)
string(LENGTH "${original_image}" original_length)
string(LENGTH "${variant_image}" variant_length)
if(NOT original_length EQUAL 64 OR NOT variant_length EQUAL 64 OR
   original_image STREQUAL variant_image)
    file(REMOVE_RECURSE "${work}")
    message(FATAL_ERROR "Expected distinct live UVLAS image digests from the two producers")
endif()

file(SHA256 "${work}/${original}/manifest.json" original_hash)
file(SHA256 "${work}/${changed_role}/manifest.json" changed_role_hash)
file(SHA256 "${work}/${changed_worker}/manifest.json" changed_worker_hash)
file(SHA256 "${work}/${changed_residual}/manifest.json" changed_residual_hash)
file(SHA256 "${work}/${variant}/manifest.json" variant_hash)
file(SHA256 "${work}/original/checkpoint-5/manifest.json" changed_build_hash)
file(SHA256 "${work}/original/checkpoint-6/manifest.json" invalid_build_hash)
if(out MATCHES "Source identity unavailable")
    check_probe(6 "Build CheckpointIncompatible" "${PROBE}" verify "${original}" "${original_hash}" build)
else()
    check_probe(0 "Build metadata match" "${PROBE}" verify "${original}" "${original_hash}" build)
endif()
check_probe(6 "Build CheckpointIncompatible" "${PROBE}" verify original/checkpoint-5 "${changed_build_hash}" build)
check_probe(6 "Build CheckpointCorrupt" "${PROBE}" verify original/checkpoint-6 "${invalid_build_hash}" build)
check_probe(0 "Solved residual workers match" "${PROBE}" verify "${original}" "${original_hash}")
check_probe(0 "Solved residual workers match" "${VARIANT}" verify "${variant}" "${variant_hash}")
check_probe(6 "Runtime images CheckpointIncompatible" "${PROBE}" verify "${changed_role}" "${changed_role_hash}")
check_probe(6 "Runtime images CheckpointIncompatible" "${VARIANT}" verify "${original}" "${original_hash}")
foreach(control IN ITEMS round-up flush-outputs zero-inputs)
    check_probe(6 "Live worker controls CheckpointIncompatible"
        "${PROBE}" verify "${original}" "${original_hash}" "${control}")
endforeach()
check_probe(6 "Live worker controls CheckpointIncompatible" "${PROBE}" verify "${changed_worker}" "${changed_worker_hash}")
check_probe(0 "Solved residual workers match" "${PROBE}" verify "${changed_worker}" "${changed_worker_hash}" flush-outputs)
check_probe(0 "Solved residual workers match" "${PROBE}" verify "${original}" "${original_hash}")
check_probe(6 "Solved residual workers CheckpointIncompatible"
    "${PROBE}" verify "${original}" "${original_hash}" two-residual-workers)
check_probe(6 "Solved residual workers CheckpointIncompatible"
    "${PROBE}" verify "${changed_residual}" "${changed_residual_hash}")
check_probe(0 "Solved residual workers match" "${PROBE}" verify "${original}" "${original_hash}")
file(REMOVE_RECURSE "${work}")
