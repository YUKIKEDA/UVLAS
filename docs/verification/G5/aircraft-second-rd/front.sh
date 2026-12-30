#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH=../spar-overlap-rd:../aircraft-count-rd:../spar-trace-coeff-rd
python -B export.py > "$trial/export.cpp"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/export.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/export"
/usr/bin/time -o "$trial/export.time" -f "%e %M" timeout 2400 "$trial/export" | /usr/bin/time -o "$trial/front.time" -f "%e %M" timeout 2400 python -B front.py > "$trial/front.csv"
