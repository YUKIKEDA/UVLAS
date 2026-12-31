#!/usr/bin/env bash
set -eu
export ASSEMBLY="$assembly" BUILD="$build"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../aircraft-five-bond-inertia-rd:../aircraft-five-inertia-rd:../aircraft-five-root-rd:../wing-root-action-rd:../spar-elastic-inertia-rd:../spar-shared-trace-rd:../spar-trace-coeff-rd:../spar-supported-basis-rd:../spar-all-pg-rd:../spar-sparse-rd:../spar-bay-rd:../spar-mixed-rd:../spar-tangent-rd:../spar-overlap-rd:../spar-space-rd:../spar-global-rd:../spar-curved-rd:../aircraft-five-strip-rd:../wing-root-beam-rd:../wing-web-action-rd:../wing-total-action-rd:../wing-web-interior-rd:../wing-edge-rd
ulimit -v 2097152
if [[ ${1:-} == trace ]]; then
    jobs=()
    for stable in 0 1; do
        for salt in 0 47; do
            /usr/bin/time -f '%e %M' timeout 2400 env BLOCKS=$salt STABLE=$stable \
                python -B replay.py 0 > "$assembly/$stable-$salt.json" &
            jobs+=("$!")
        done
    done
    for pid in "${jobs[@]}";do wait "$pid";done
    for stable in 0 1; do
        python -B replay.py "$assembly"/$stable-{0,47}.json > "$assembly/power$stable.json"
    done
else
    g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math \
        -I../../../../core -isystem "$inc" ../wing-root-beam-rd/nodal.cpp \
        ../../../../core/structure/beam.cpp -static-libstdc++ -o "$assembly/nodal"
    /usr/bin/time -f '%e %M' timeout 2400 python -B capture.py > "$assembly/fields.json"
    /usr/bin/time -f '%e %M' timeout 2400 python -B join.py > "$assembly/result.json"
fi
