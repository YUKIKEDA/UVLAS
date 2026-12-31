#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../aircraft-five-assembly-rd:../aircraft-five-bond-inertia-rd:../aircraft-five-inertia-rd:../aircraft-five-root-rd:../wing-root-action-rd:../spar-elastic-inertia-rd:../spar-shared-trace-rd:../spar-trace-coeff-rd:../spar-supported-basis-rd:../spar-all-pg-rd:../spar-sparse-rd:../spar-bay-rd:../spar-mixed-rd:../spar-tangent-rd:../spar-overlap-rd:../spar-space-rd:../spar-global-rd:../spar-curved-rd:../aircraft-five-strip-rd:../wing-root-beam-rd:../wing-web-action-rd:../wing-total-action-rd:../wing-web-interior-rd:../wing-edge-rd:..
measure() {
    local name=$1
    shift
    /usr/bin/time -o "$flight/$name.time" -f '%e %U %S %M' timeout 2400 "$@"
}
if [[ ${1:-} == build ]]; then
    # Reuse the same integration kernel, changing the selected grid and its invariants.
    sed -e 's/skins.at(0)/skins.at(1)/' -e 's/size() == 80/size() == 35/' \
        -e 's/i < 80/i < 35/' -e 's/1966080/860160/' \
        -e 's/thickness == 0.001/thickness == 0.0006/' \
        ../aircraft-five-inertia-rd/integrate.cpp > "$flight/tail.cpp"
    g++-14 -std=c++23 -O3 -DNDEBUG -DBOOST_CONTAINER_NO_LIB -DBOOST_CONTAINER_STATIC_LINK \
        -DBOOST_RANDOM_NO_LIB -DBOOST_RANDOM_STATIC_LINK -DEIGEN_DONT_PARALLELIZE -DEIGEN_MPL2_ONLY \
        -DUVLAS_PLATE_INPUTS=\"$build/plate-inputs\" -I../../../../core -isystem "$prefix/include" \
        -isystem "$prefix/include/eigen3" -Wall -Wextra -Wpedantic -Wshadow -Werror -Wconversion \
        -Wsign-conversion -ffp-contract=off -fno-fast-math "$flight/tail.cpp" "$operators" \
        "$prefix"/lib/{manual-link/libCatch2Main,libboost_container,libboost_random,libCatch2}.a \
        -o "$flight/integrate"
    exit 0
fi
ulimit -v 2097152
measure prepare python -B tail.py prepare "$flight"
(cd "$flight" && measure integrate ./integrate '[.inertia]')
measure compare python -B tail.py compare "$flight" > "$flight/tail.json"
measure aircraft python -B aircraft.py "$flight" "$assembly" "$build" > "$flight/aircraft.json"
python -B blocks.py "$flight" > "$flight/blocks.json"
