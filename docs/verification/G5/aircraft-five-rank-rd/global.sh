#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH=../aircraft-five-rd:../aircraft-second-rd:../spar-overlap-rd:../aircraft-count-rd:../spar-trace-coeff-rd
(cd ../aircraft-five-rd && python -B trial.py pieces) > "$trial/pieces.cpp"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/pieces.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/pieces"
sed 's/start + 20/start + 80/' ../aircraft-five-rd/eliminate.py >"$trial/all.py"
for i in 0 20 40 60; do timeout 2400 "$trial/pieces" "$i"; done | /usr/bin/time -f '%e %M' -o "$trial/all.time" timeout 2400 python -B "$trial/all.py" 0 >"$trial/all.csv"
