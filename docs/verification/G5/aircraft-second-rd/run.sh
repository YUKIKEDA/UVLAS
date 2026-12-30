#!/usr/bin/env bash
set -eu
export PYTHONPATH=../spar-overlap-rd:../aircraft-count-rd
jobs=()
for t in 0 1; do
    python -B generate.py "$t" > "$trial/wing$t.cpp"
    g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/wing$t.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/wing$t"
    args=(1)
    if [[ "$t" = 1 ]]; then args+=(1); fi
    for mod in 0 1; do
        /usr/bin/time -o "$trial/$t-$mod.time" -f "%e %M" timeout 2400 "$trial/wing$t" "${args[@]}" "$mod" > "$trial/$t-$mod.csv" &
        jobs+=("$!")
    done
done
for pid in "${jobs[@]}"; do wait "$pid"; done
