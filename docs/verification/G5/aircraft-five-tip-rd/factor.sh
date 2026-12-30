#!/usr/bin/env bash
set -eu
ulimit -v 2097152
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$tip"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -isystem "$inc" ../aircraft-five-strip-rd/factor.cpp -static-libstdc++ -o "$tip/factor"
/usr/bin/time -o "$tip/prepare.time" -f '%e %U %S %M' timeout 2400 python -B prepare.py "$strip" "$tip"
jobs=()
for n in 827 400;do
    for order in 0 1;do
        name="$tip/$n-$order"
        /usr/bin/time -o "$name.time" -f '%e %U %S %M' timeout 2400 "$tip/factor" "$tip/$n.rows" "$n" "$order" > "$name.ech" 2> "$name.gap" &
        jobs+=($!)
    done
done
for pid in "${jobs[@]}";do wait "$pid";done
