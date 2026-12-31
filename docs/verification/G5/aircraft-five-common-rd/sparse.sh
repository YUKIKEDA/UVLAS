#!/usr/bin/env bash
set -eu
ulimit -v 2097152
jobs=()
for base in coupled tail;do
    mkdir -p "$common/sparse/$base"
    python -B sparse.py "$common/$base.cpp" > "$common/sparse/$base.cpp"
    g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$common/sparse/$base.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$common/sparse/$base.out"
    timeout 2400 "$common/sparse/$base.out" "$common/sparse/$base" 0 1 &
    jobs+=($!)
done
for pid in "${jobs[@]}";do wait "$pid";done
