#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../aircraft-five-skin-recovery-rd:../aircraft-five-storage-rd:../aircraft-five-skin-rank-rd:../aircraft-five-stiffness-rd:../aircraft-five-tail-rd:../aircraft-five-assembly-rd:../aircraft-five-bond-inertia-rd:../aircraft-five-inertia-rd:../aircraft-five-root-rd:../wing-root-action-rd:../spar-elastic-inertia-rd:../spar-shared-trace-rd:../spar-trace-coeff-rd:../spar-supported-basis-rd:../spar-all-pg-rd:../spar-sparse-rd:../spar-bay-rd:../spar-mixed-rd:../spar-tangent-rd:../spar-overlap-rd:../spar-space-rd:../spar-global-rd:../spar-curved-rd:../aircraft-five-strip-rd:../wing-root-beam-rd:../wing-web-action-rd:../wing-total-action-rd:../wing-web-interior-rd:../wing-edge-rd:..
ulimit -v 2097152
export ASSEMBLY="$assembly" BUILD="$build" PAIRED="$paired"
jobs=()
for n in 16 18;do
    for kind in double extended double-stored extended-stored; do
        /usr/bin/time -f '%e %M' -o "$PRECISE/$n-$kind.time" timeout 2400 python -B sample.py "$n" "$kind" > "$PRECISE/$n-$kind.json" &
        jobs+=("$!")
    done
done
for pid in "${jobs[@]}";do wait "$pid";done
python -B summary.py > "$PRECISE/result.json"
