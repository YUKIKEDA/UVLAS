#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH=../aircraft-five-rd:../aircraft-second-rd:../spar-overlap-rd:../aircraft-count-rd:../spar-trace-coeff-rd
python -B root_data.py >"$trial/root.cpp"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/root.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/root"
/usr/bin/time -f '%e %M' -o "$trial/root.time" timeout 2400 "$trial/root" > "$trial/root.dat"
jobs=()
for j in 0 1;do
    /usr/bin/time -f '%e %M' -o "$trial/cell$j.time" timeout 2400 python -B aperture.py "$j" <"$trial/root.dat" >"$trial/cell$j.dat" &
    jobs+=("$!")
done
for j in "${jobs[@]}";do wait "$j";done
