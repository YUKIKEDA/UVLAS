#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../aircraft-five-stiffness-rd:../aircraft-five-tail-rd:../aircraft-five-assembly-rd:../aircraft-five-bond-inertia-rd:../aircraft-five-inertia-rd:../aircraft-five-root-rd:../wing-root-action-rd:../spar-elastic-inertia-rd:../spar-shared-trace-rd:../spar-trace-coeff-rd:../spar-supported-basis-rd:../spar-all-pg-rd:../spar-sparse-rd:../spar-bay-rd:../spar-mixed-rd:../spar-tangent-rd:../spar-overlap-rd:../spar-space-rd:../spar-global-rd:../spar-curved-rd:../aircraft-five-strip-rd:../wing-root-beam-rd:../wing-web-action-rd:../wing-total-action-rd:../wing-web-interior-rd:../wing-edge-rd:..
export ASSEMBLY="$assembly" BUILD="$build"
ulimit -v 2097152
measure() {
    local name=$1
    shift
    /usr/bin/time -o "$SKINRANK/$name.time" -f '%e %M' timeout 2400 python -B "$@"
}
jobs=()
measure rear rear.py > "$SKINRANK/rear.json" &
jobs+=("$!")
for i in 0 8;do
    measure "main$i" mainwing.py "$i" "$((i+8))" > "$SKINRANK/main$i.jsonl" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
jobs=()
for wing in rear main;do
    measure "$wing-interface" interface_rank.py "$wing" > "$SKINRANK/$wing-interface.json" &
    jobs+=("$!")
done
measure main check_main.py > "$SKINRANK/main.json"
for pid in "${jobs[@]}";do wait "$pid";done
