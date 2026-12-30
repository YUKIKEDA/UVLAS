#!/usr/bin/env bash
set -eu
for k in coupled tail;do
    python -B pack.py "$trial/$k.cpp" > "$trial/${k}-pack.cpp"
    g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/${k}-pack.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/${k}-pack"
    /usr/bin/time -f '%e %M' -o "$trial/$k-pack.time" timeout 2400 "$trial/$k-pack" "$trial/$k.bin" < "$trial/coeff.txt" > "$trial/$k-pack.json"
    cmp "$trial/$k-pack.json" "$trial/$k.json"
done
