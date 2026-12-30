#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH=../aircraft-five-rd:../aircraft-second-rd:../spar-overlap-rd:../aircraft-count-rd:../spar-trace-coeff-rd
python -B split.py > "$trial/split.cpp"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/split.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/split"
jobs=()
for n in 10 30 50;do
    /usr/bin/time -o "$trial/stream$n.time" -f "%e %M" timeout 2400 "$trial/split" "$n" 2>"$trial/shared$n.csv" | /usr/bin/time -o "$trial/part$n.time" -f "%e %M" timeout 2400 python -B ../aircraft-five-rd/eliminate.py "$n" > "$trial/part$n.csv" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
