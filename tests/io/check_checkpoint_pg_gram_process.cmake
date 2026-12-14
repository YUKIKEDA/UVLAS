cmake_minimum_required(VERSION 3.25)

string(RANDOM LENGTH 16 ALPHABET "0123456789abcdef" suffix)
set(work "${WORK_ROOT}/checkpoint-pg-gram-process-${suffix}")
file(MAKE_DIRECTORY "${work}")

function(run_probe expected)
    execute_process(COMMAND "${PROBE}" ${ARGN}
        WORKING_DIRECTORY "${work}"
        RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err TIMEOUT 185)
    if(NOT "${status}" STREQUAL "0" OR NOT "${out}" MATCHES "${expected}" OR
       NOT "${err}" STREQUAL "")
        file(REMOVE_RECURSE "${work}")
        message(FATAL_ERROR "PG Gram replay ${ARGN}: ${status} ${out}${err}")
    endif()
    string(STRIP "${out}" out)
    message(STATUS "${out}")
endfunction()

execute_process(COMMAND "${PROBE}" save .
    WORKING_DIRECTORY "${work}"
    RESULT_VARIABLE saved OUTPUT_VARIABLE out ERROR_VARIABLE err TIMEOUT 185)
if("${saved}" STREQUAL "77")
    file(REMOVE_RECURSE "${work}")
    message(STATUS "Actual parallel Gram work is unavailable on this host")
    return()
endif()
if(NOT "${saved}" STREQUAL "0" OR NOT "${out}" MATCHES "Saved 4 actual Gram tasks" OR
   NOT "${err}" STREQUAL "")
    file(REMOVE_RECURSE "${work}")
    message(FATAL_ERROR "PG Gram save: ${saved} ${out}${err}")
endif()
string(STRIP "${out}" out)
message(STATUS "${out}")

foreach(number RANGE 1 3)
    file(SHA256 "${work}/checkpoint-${number}/manifest.json" hash_${number})
endforeach()
run_probe("Parallel Gram replay and authenticated FTZ and range rejections passed"
    verify checkpoint-1 "${hash_1}" checkpoint-2 "${hash_2}" checkpoint-3 "${hash_3}")
run_probe("Identical Gram endpoints with a different actual task layout rejected"
    serial checkpoint-1 "${hash_1}")
file(REMOVE_RECURSE "${work}")
