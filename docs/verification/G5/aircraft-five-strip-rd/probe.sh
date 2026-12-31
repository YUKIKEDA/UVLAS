#!/usr/bin/env bash
set -eu
ulimit -v 2097152
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
jobs=()
for ((k=0;k<6;++k));do
    (
        for ((j=k;j<23;j+=6));do
            if ((j<16));then base=coupled; i=$j;else base=tail; i=$((j-16));fi
            timeout 2400 python -B weak.py "$strip" "$base" "$i"
        done
    ) > "$strip/worker-$k.log" &
    jobs+=($!)
done
for pid in "${jobs[@]}";do wait "$pid";done
