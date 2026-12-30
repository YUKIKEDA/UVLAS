#!/usr/bin/env bash
set -eu
python -B strips.py > "$trial/strips.cpp"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$trial/strips.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$trial/strips"
