#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../aircraft-five-skin-recovery-rd:../aircraft-five-storage-rd:../aircraft-five-skin-rank-rd:../aircraft-five-stiffness-rd:../aircraft-five-tail-rd:../aircraft-five-assembly-rd:../aircraft-five-bond-inertia-rd:../aircraft-five-inertia-rd:../aircraft-five-root-rd:../wing-root-action-rd:../spar-elastic-inertia-rd:../spar-shared-trace-rd:../spar-trace-coeff-rd:../spar-supported-basis-rd:../spar-all-pg-rd:../spar-sparse-rd:../spar-bay-rd:../spar-mixed-rd:../spar-tangent-rd:../spar-overlap-rd:../spar-space-rd:../spar-global-rd:../spar-curved-rd:../aircraft-five-strip-rd:../wing-root-beam-rd:../wing-web-action-rd:../wing-total-action-rd:../wing-web-interior-rd:../wing-edge-rd:..
ulimit -v 2097152
export ASSEMBLY="$assembly" BUILD="$build" PREVIOUS="$PGFIRST"
export PAIRED="$PRODUCT" PGFIRST="$PRODUCT/pg"
mkdir -p "$PGFIRST"
src=../aircraft-five-skin-recovery-rd
pg=../aircraft-five-pg-first-rd
rank=../aircraft-five-skin-rank-rd
jobs=()
for n in 16 18;do
    export SKINRANK="$PRODUCT/$n"
    mkdir -p "$SKINRANK"
    for start in 0 4 8 12;do
        /usr/bin/time -f '%e %M' -o "$SKINRANK/$start.time" timeout 2400 python -B cardinal_basis.py "$n" "$rank/mainwing.py" "$start" "$((start+4))" > "$SKINRANK/$start.jsonl" &
        jobs+=("$!")
    done
done
for pid in "${jobs[@]}";do wait "$pid";done
export REPLAY="$PRODUCT/16" SKINRANK="$PRODUCT/16"
timeout 2400 python -B "$src/modes.py" main > "$REPLAY/main-coordinates.json"
timeout 2400 python -B "$pg/project.py" > "$PGFIRST/prepare.json"
export REPLAY="$PGFIRST"
jobs=()
for n in 16 18;do
    export OBSERVE="$PRODUCT/check$n" SKINRANK="$PGFIRST"
    mkdir -p "$OBSERVE"
    /usr/bin/time -f '%e %M' -o "$OBSERVE/main.time" timeout 2400 python -B cardinal_basis.py "$n" "$src/compare.py" main > "$OBSERVE/main.json" &
    jobs+=("$!")
    export SKINRANK="$PRODUCT/$n"
    timeout 2400 python -B ../aircraft-five-operator-rd/apply_mass.py > "$OBSERVE/operator.json" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
timeout 2400 python -B angle.py > "$PRODUCT/angle.json"
timeout 2400 python -B reproduce.py > "$PRODUCT/reproduction.json"
bash second.sh
