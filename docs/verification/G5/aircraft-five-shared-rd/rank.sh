#!/usr/bin/env bash
set -euo pipefail
ulimit -v 2097152
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math rank.cpp -static-libstdc++ -o "$shared/rank"
for base in tail coupled; do
    if [ "$base" = tail ];then n=7;else n=16;fi
    timeout 2400 python -B residue.py "$strip" "$base" | timeout 2400 "$shared/rank" "$n" > "$shared/$base.csv"
done
