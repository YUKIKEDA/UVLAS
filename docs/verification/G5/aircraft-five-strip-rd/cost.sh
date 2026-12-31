#!/usr/bin/env bash
set -eu
ulimit -v 2097152
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B rows.py "$strip" coupled 0
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -isystem "$inc" factor.cpp -static-libstdc++ -o "$strip/factor"
timeout 2400 "$strip/factor" "$strip/coupled-0.rows" 648 0 > "$strip/coupled-0-0.ech" 2> "$strip/coupled-0-0.gap"
python -B cost.py "$strip" > "$strip/cost.json"
