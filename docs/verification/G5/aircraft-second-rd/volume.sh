#!/usr/bin/env bash
set -eu
export PYTHONPATH=../spar-overlap-rd:../aircraft-count-rd
jobs=()
for t in 0 1; do
    python -B volume.py "$t" > "$trial/volume$t.cpp"
    g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/volume$t.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/volume$t"
    for mod in 0 1; do
        /usr/bin/time -o "$trial/local$t-$mod.time" -f "%e %M" timeout 2400 "$trial/volume$t" 0 1 "$mod" > "$trial/local$t-$mod.csv" &
        jobs+=("$!")
    done
done
for pid in "${jobs[@]}"; do wait "$pid"; done
