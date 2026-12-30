#!/usr/bin/env bash
set -eu
mkdir -p "$work"
ulimit -v 2097152
for k in tail coupled; do
    sed '/    write(selected);/i\    for (auto [key, index] : row) std::cerr << index << " " << key << "\\n";' "$trial/$k-pack.cpp" > "$work/$k-label.cpp"
    g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$work/$k-label.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$work/$k-label"
    timeout 2400 "$work/$k-label" "$work/$k.bin" < "$trial/coeff.txt" > "$work/$k-meta.json" 2> "$work/$k.keys"
    cmp "$trial/$k.bin" "$work/$k.bin"
    cmp "$trial/$k.json" "$work/$k-meta.json"
done
