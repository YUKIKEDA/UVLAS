#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../aircraft-five-skin-recovery-rd:../aircraft-five-storage-rd:../aircraft-five-skin-rank-rd:../aircraft-five-stiffness-rd:../aircraft-five-tail-rd:../aircraft-five-assembly-rd:../aircraft-five-bond-inertia-rd:../aircraft-five-inertia-rd:../aircraft-five-root-rd:../wing-root-action-rd:../spar-elastic-inertia-rd:../spar-shared-trace-rd:../spar-trace-coeff-rd:../spar-supported-basis-rd:../spar-all-pg-rd:../spar-sparse-rd:../spar-bay-rd:../spar-mixed-rd:../spar-tangent-rd:../spar-overlap-rd:../spar-space-rd:../spar-global-rd:../spar-curved-rd:../aircraft-five-strip-rd:../wing-root-beam-rd:../wing-web-action-rd:../wing-total-action-rd:../wing-web-interior-rd:../wing-edge-rd:..
ulimit -v 2097152
export ASSEMBLY="$assembly" BUILD="$build" PAIRED="$paired"
export REPLAY="$PGFIRST" SKINRANK="$PGFIRST"
/usr/bin/time -f '%e %M' -o "$PGFIRST/prepare.time" timeout 2400 python -B project.py > "$PGFIRST/prepare.json"
timeout 2400 python -B budget.py > "$PGFIRST/budget.json"
timeout 2400 python -B coverage.py > "$PGFIRST/coverage.json"
jobs=()
src=../aircraft-five-skin-recovery-rd
for n in 16 18;do
    export OBSERVE="$PGFIRST/$n"
    mkdir -p "$OBSERVE"
    /usr/bin/time -f '%e %M' -o "$OBSERVE/main.time" timeout 2400 python -B "$src/rule.py" \
        "$n" "$src/compare.py" main > "$OBSERVE/main.json" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
