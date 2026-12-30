#!/usr/bin/env bash
set -eu
python -B tail.py > "$trial/tail.cpp"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/tail.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/tail"
jobs=()
for method in 0 1; do
    /usr/bin/time -f "%e %M" timeout 2400 "$trial/tail" 1 1 "$method" > "$trial/rank$method.csv" &
    jobs+=("$!")
done
for pid in "${jobs[@]}"; do wait "$pid"; done
cmp "$trial/rank0.csv" "$trial/rank1.csv"
tail -1 "$trial/rank0.csv"
python -B kernel.py > "$trial/kernel.cpp"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/kernel.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/kernel"
/usr/bin/time -f "%e %M" timeout 2400 "$trial/kernel" > "$trial/kernel.json"
python -B count.py "$trial" > "$trial/count.json"
