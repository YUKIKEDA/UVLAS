#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH=../aircraft-second-rd:../spar-overlap-rd:../aircraft-count-rd:../spar-trace-coeff-rd
jobs=()
build_trial(){
    python -B trial.py "$1" > "$trial/$1.cpp"
    g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/$1.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/$1"
}
record_trial(){
    local name=$1
    shift
    /usr/bin/time -o "$trial/$name.time" -f "%e %M" timeout 2400 "$@" > "$trial/$name.csv"
}
build_trial volume
for j in 0 1;do
    record_trial "volume$j" "$trial/volume" 0 1 "$j" &
    jobs+=("$!")
done
build_trial trace
record_trial modular "$trial/trace" 1 1 &
jobs+=("$!")
build_trial pieces
for n in 0 20 40 60;do
    /usr/bin/time -o "$trial/stream$n.time" -f "%e %M" timeout 2400 "$trial/pieces" "$n" |record_trial "part$n" python -B eliminate.py "$n" &
    jobs+=("$!")
done
for pid in "${jobs[@]}"; do wait "$pid"; done
