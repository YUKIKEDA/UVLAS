#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH=../aircraft-five-rd:../aircraft-second-rd:../spar-overlap-rd:../aircraft-count-rd:../spar-trace-coeff-rd
python -B coupled.py > "$trial/coupled.cpp"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/coupled.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/coupled"
PYTHONPATH="$trial":$PYTHONPATH timeout 2400 python -B marker.py "$trial" > "$trial/coeff.txt"
/usr/bin/time -f '%e %M' -o "$trial/coupled.time" timeout 2400 "$trial/coupled" < "$trial/coeff.txt" > "$trial/coupled.json"
