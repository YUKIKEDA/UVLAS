#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../aircraft-five-skin-recovery-rd:../aircraft-five-storage-rd:../aircraft-five-skin-rank-rd:../aircraft-five-stiffness-rd:../aircraft-five-tail-rd:../aircraft-five-assembly-rd:../aircraft-five-bond-inertia-rd:../aircraft-five-inertia-rd:../aircraft-five-root-rd:../wing-root-action-rd:../spar-elastic-inertia-rd:../spar-shared-trace-rd:../spar-trace-coeff-rd:../spar-supported-basis-rd:../spar-all-pg-rd:../spar-sparse-rd:../spar-bay-rd:../spar-mixed-rd:../spar-tangent-rd:../spar-overlap-rd:../spar-space-rd:../spar-global-rd:../spar-curved-rd:../aircraft-five-strip-rd:../wing-root-beam-rd:../wing-web-action-rd:../wing-total-action-rd:../wing-web-interior-rd:../wing-edge-rd:..
ulimit -v 2097152
export REPLAY="$PGFIRST"
jobs=()
for n in 16 18;do
    export SKINRANK="$paired/$n"
    /usr/bin/time -f '%e %M' -o "$OPERATOR/$n.time" timeout 2400 python -B apply_mass.py > "$OPERATOR/main$n.json" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
