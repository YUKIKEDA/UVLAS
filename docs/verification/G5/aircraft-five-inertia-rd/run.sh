#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH="$PYTHONPATH:.."
# Reuse the static_plate target's Release flags and the same Case reader.
g++-14 -std=c++23 -O3 -DNDEBUG -DBOOST_CONTAINER_NO_LIB -DBOOST_CONTAINER_STATIC_LINK \
    -DBOOST_RANDOM_NO_LIB -DBOOST_RANDOM_STATIC_LINK -DEIGEN_DONT_PARALLELIZE -DEIGEN_MPL2_ONLY \
    -DUVLAS_PLATE_INPUTS=\"$build/plate-inputs\" -I../../../../core -isystem "$prefix/include" \
    -isystem "$prefix/include/eigen3" -Wall -Wextra -Wpedantic -Wshadow -Werror -Wconversion \
    -Wsign-conversion -ffp-contract=off -fno-fast-math integrate.cpp "$build/libuvlas_operators.a" \
    "$prefix"/lib/{manual-link/libCatch2Main,libboost_container,libboost_random,libCatch2}.a \
    -o "$inertia/integrate"
ulimit -v 2097152
measure() {
    local name=$1
    shift
    /usr/bin/time -o "$inertia/$name.time" -f '%e %U %S %M' timeout 2400 "$@"
}
measure decimal python -B decimal_reference.py > "$inertia/reference.json"
cmp "$inertia/reference.json" reference.json
args=("$strip" "$common" "$whole" "$retain/joint" "$inertia")
measure prepare python -B prepare.py "${args[@]}"
(cd "$inertia" && measure integrate ./integrate '[.inertia]')
measure compare python -B compare.py "${args[@]}" > "$inertia/result.json"
cmp "$inertia/result.json" result.json
