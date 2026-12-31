#!/usr/bin/env bash
source ../aircraft-five-jet-bond-rd/environment.sh
mkdir -p "$JET_SPAR"
g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math \
   -I../../../../core -isystem "$inc" stiffness.cpp ../../../../core/structure/beam.cpp \
   -static-libstdc++ -o "$JET_SPAR/stiffness"
/usr/bin/time -o "$JET_SPAR/result.time" -f '%e %M' timeout 2400 python -B assembled.py 16 extended > "$JET_SPAR/result.json"
