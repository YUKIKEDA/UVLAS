#!/usr/bin/env bash
set -eu
ulimit -v 2097152
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
jobs=()
for order in 0 1; do
    /usr/bin/time -o "$mix/$order.time" -f '%e %U %S %M' timeout 2400 python -B coupled.py \
        "$build/plate-inputs/five" "$strip" "$common" "$whole" "$retain/joint" "$order" \
        > "$mix/$order.json" &
    jobs+=($!)
done
for pid in "${jobs[@]}";do wait "$pid";done
