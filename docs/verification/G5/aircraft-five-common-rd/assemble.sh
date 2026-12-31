#!/usr/bin/env bash
set -eu
ulimit -v 2097152
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
jobs=()
for ((i=0;i<5;++i));do
    timeout 2400 python -B assemble.py "$trial" "$common" "$i" 5 > "$common/sparse/$i.log" &
    jobs+=($!)
done
for pid in "${jobs[@]}"; do wait "$pid";done
