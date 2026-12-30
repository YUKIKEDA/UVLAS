#!/usr/bin/env bash
set -eu
export WORK="$work" TRIAL="$trial" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ulimit -v 2097152
mkdir -p "$work"
for method in col mmd scale; do
    for base in coupled tail; do
        timeout 2400 python -B probe.py "$base" "$method" > "$work/$base-$method.json" &
        if [ "$base" = coupled ]; then first=$!; else second=$!; fi
    done
    wait "$first"
    wait "$second"
done
