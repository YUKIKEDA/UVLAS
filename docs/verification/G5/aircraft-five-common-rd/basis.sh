#!/usr/bin/env bash
set -eu
ulimit -v 2097152
jobs=()
for base in coupled tail;do
    mkdir -p "$common/$base"
    python -B basis.py "$trial/$base.cpp" > "$common/$base.cpp"
    sed "s/; i < 16; i += std::stoul/; i < 8; i += std::stoul/" "$common/$base.cpp" > "$common/$base-direct.cpp"
    g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$common/$base-direct.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$common/$base.out"
    if [ "$base" = coupled ]; then n=4;else n=2;fi
    for ((i=0;i<n;++i));do
        timeout 2400 "$common/$base.out" "$common/$base" "$i" "$n" 2> "$common/$base/$i.ranks" &
        jobs+=($!)
    done
done
for pid in "${jobs[@]}";do wait "$pid";done
