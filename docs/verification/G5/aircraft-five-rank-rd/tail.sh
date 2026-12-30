#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH=../aircraft-second-rd:../spar-overlap-rd:../aircraft-count-rd
python -B tail_basis.py > "$trial/tail.cpp"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/tail.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/tail"
/usr/bin/time -f '%e %M' -o "$trial/tail.time" timeout 2400 "$trial/tail" > "$trial/tail.json"
