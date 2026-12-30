#!/usr/bin/env bash
set -eu
export PYTHONPATH=../spar-overlap-rd:../aircraft-count-rd
python -B root.py > "$trial/root.cpp"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/root.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/root"
/usr/bin/time -o "$trial/root.time" -f "%e %M" timeout 2400 "$trial/root" > "$trial/root.json"
