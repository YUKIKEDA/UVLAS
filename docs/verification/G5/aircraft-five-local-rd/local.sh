#!/usr/bin/env bash
set -eu
ulimit -v 2097152
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for part in vol trace; do
    pids=()
    for ((i=0; i<$2; ++i));do
        timeout 2400 python -B local.py "$1" "$part" "$i" "$2" > "$WORK/$1-$part-$i.log" &
        pids+=($!)
    done
    for pid in "${pids[@]}";do wait "$pid";done
done
