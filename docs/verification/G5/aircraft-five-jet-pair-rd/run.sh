#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_PAIR"
g++-14 -std=c++23 -O3 -ffp-contract=off -fno-fast-math -march=native -Wall -Wextra -Wpedantic -Werror -fPIC -shared kernel.cpp -o "$JET_PAIR/kernel.so"
/usr/bin/time -o "$JET_PAIR/run.time" -f "%e %M" timeout 2400 python -B balance_pair.py 16 extended
