#!/usr/bin/env bash
set -eu
ulimit -v 2097152
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$shared"
jobs=()
for ((i=0;i<6;++i));do
    timeout 2400 python -B panels.py "$strip" "$tip" "$shared" "$i" 6 > "$shared/$i.log" &
    jobs+=($!)
done
for pid in "${jobs[@]}";do wait "$pid";done
