#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../aircraft-five-precision-rd:../aircraft-five-skin-recovery-rd:../aircraft-five-storage-rd:../aircraft-five-skin-rank-rd:../aircraft-five-stiffness-rd:../aircraft-five-tail-rd:../aircraft-five-assembly-rd:../aircraft-five-bond-inertia-rd:../aircraft-five-inertia-rd:../aircraft-five-root-rd:../wing-root-action-rd:../spar-elastic-inertia-rd:../spar-shared-trace-rd:../spar-trace-coeff-rd:../spar-supported-basis-rd:../spar-all-pg-rd:../spar-sparse-rd:../spar-bay-rd:../spar-mixed-rd:../spar-tangent-rd:../spar-overlap-rd:../spar-space-rd:../spar-global-rd:../spar-curved-rd:../aircraft-five-strip-rd:../wing-root-beam-rd:../wing-web-action-rd:../wing-total-action-rd:../wing-web-interior-rd:../wing-edge-rd:..
ulimit -v 2097152
export ASSEMBLY="$assembly" BUILD="$build" PGFIRST="$PRODUCT/pg"
run_column() {
    local n=$1 kind=$2
    export PRECISE="$REFINE/$n-$kind"
    mkdir -p "$PRECISE"
    if [[ "$kind" != prepare ]]; then
        cp "$REFINE/16-prepare/correction.npy" "$PRECISE/"
    fi
    /usr/bin/time -f '%e %U %S %M' -o "$PRECISE/run.time" timeout 2400 python -B refine_column.py "$n" extended "$kind" > "$PRECISE/result.json"
}
run_column 16 prepare
run_column 16 rebuilt
run_column 18 rebuilt
run_column 16 reversed
timeout 2400 python -B estimate.py > "$REFINE/report.json"
