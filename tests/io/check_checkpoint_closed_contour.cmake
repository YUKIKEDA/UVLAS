cmake_minimum_required(VERSION 3.25)

string(RANDOM LENGTH 16 ALPHABET "0123456789abcdef" suffix)
set(work "${WORK_ROOT}/checkpoint-closed-contour-${suffix}")
file(MAKE_DIRECTORY "${work}")

function(run_probe mode expected)
    file(WRITE "${work}/contour-checkpoint-request.txt"
        "${mode}\n${hash_1}\n${hash_2}\n${hash_3}\n")
    execute_process(COMMAND "${PROBE}" "[.contour-worker-checkpoint]"
        WORKING_DIRECTORY "${work}"
        RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err TIMEOUT 220)
    if(NOT "${status}" STREQUAL "0" OR NOT "${out}" MATCHES "${expected}" OR
       NOT "${err}" STREQUAL "")
        file(REMOVE_RECURSE "${work}")
        message(FATAL_ERROR "Closed-contour checkpoint ${mode}: ${status} ${out}${err}")
    endif()
    string(STRIP "${out}" out)
    message(STATUS "${out}")
endfunction()

run_probe("save" "Saved three closed-contour stages, four workers")
foreach(number RANGE 1 3)
    file(SHA256 "${work}/checkpoint-${number}/manifest.json" hash_${number})
endforeach()
run_probe("parallel" "Closed-contour replay and authenticated residual FTZ")
run_probe("serial" "Identical closed-contour physical words")
file(REMOVE_RECURSE "${work}")
