#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH=../spar-overlap-rd:../aircraft-count-rd:../spar-trace-coeff-rd
jobs=()
for start in 3 7 11; do
    name="$trial/window$start"
    python -B windows.py "$start" > "$name.cpp"
    g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$name.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$name"
    /usr/bin/time -o "$name.export" -f "%e %M" timeout 2400 "$name" 2>"$name.overlap" | /usr/bin/time -o "$name.time" -f "%e %M" timeout 2400 python -B front.py "$start" > "$name.csv" &
    jobs+=("$!")
done
for pid in "${jobs[@]}"; do wait "$pid"; done
