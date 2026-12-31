#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../aircraft-five-skin-rank-rd:../aircraft-five-stiffness-rd:../aircraft-five-tail-rd:../aircraft-five-assembly-rd:../aircraft-five-bond-inertia-rd:../aircraft-five-inertia-rd:../aircraft-five-root-rd:../wing-root-action-rd:../spar-elastic-inertia-rd:../spar-shared-trace-rd:../spar-trace-coeff-rd:../spar-supported-basis-rd:../spar-all-pg-rd:../spar-sparse-rd:../spar-bay-rd:../spar-mixed-rd:../spar-tangent-rd:../spar-overlap-rd:../spar-space-rd:../spar-global-rd:../spar-curved-rd:../aircraft-five-strip-rd:../wing-root-beam-rd:../wing-web-action-rd:../wing-total-action-rd:../wing-web-interior-rd:../wing-edge-rd:..
ulimit -v 2097152
export ASSEMBLY="$assembly" BUILD="$build"
jobs=()
run_wing() {
    local name=$1
    /usr/bin/time -f '%e %M' timeout 2400 python -B modes.py "$name" > "$REPLAY/$name-coordinates.json"
    /usr/bin/time -f '%e %M' timeout 2400 python -B verify.py "$name" > "$REPLAY/$name.json"
}
for wing in main rear;do
    run_wing "$wing" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
