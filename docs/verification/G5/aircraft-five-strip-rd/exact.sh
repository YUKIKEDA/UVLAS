#!/usr/bin/env bash
set -eu
ulimit -v 2097152
mkdir -p "$strip"
for k in tail coupled;do
    python -B exact.py "$trial/$k.cpp" > "$strip/$k.cpp"
    g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$strip/$k.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$strip/$k"
    if [ "$k" = tail ]; then n=7; else n=16;fi
    timeout 2400 "$strip/$k" "$strip/$k-" "$n" > "$strip/$k.log"
done
