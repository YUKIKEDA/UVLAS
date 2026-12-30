#!/usr/bin/env bash
set -eu
ulimit -v 2097152
mkdir -p "$WORK"
for k in tail coupled;do
    python -B emit.py "$TRIAL/$k-pack.cpp" > "$WORK/$k.cpp"
    g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$WORK/$k.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$WORK/$k"
    timeout 2400 "$WORK/$k" "$WORK/$k.bin" < "$TRIAL/coeff.txt" > "$WORK/$k-meta.json"
    cmp "$TRIAL/$k.bin" "$WORK/$k.bin"
    cmp "$TRIAL/$k.json" "$WORK/$k-meta.json"
    cmp "$work/$k.keys" "$WORK/$k.bin-rows"
done
