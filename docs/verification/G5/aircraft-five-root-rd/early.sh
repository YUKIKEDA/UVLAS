#!/usr/bin/env bash
set -eu
ulimit -v 2097152
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sed 's/constexpr int n = 1595;/constexpr int n = 1645;/' ../aircraft-five-strip-rd/factor.cpp > "$whole/factor.cpp"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -isystem "$inc" "$whole/factor.cpp" -static-libstdc++ -o "$whole/factor"
/usr/bin/time -o "$whole/setup.time" -f '%e %U %S %M' timeout 2400 python -B early.py "$strip" "$whole"
jobs=()
for order in 0 1;do
    path="$whole/early$order"
    /usr/bin/time -o "$path.time" -f '%e %U %S %M' timeout 2400 "$whole/factor" "$path.rows" 1121 "$order" > "$path.ech" 2> "$path.gap" &
    jobs+=($!)
done
for pid in "${jobs[@]}";do wait "$pid";done
