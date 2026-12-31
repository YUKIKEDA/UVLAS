#!/usr/bin/env bash
source environment.sh
g++-14 -std=c++23 -O3 -ffp-contract=off -fno-fast-math -Wall -Wextra -Wpedantic -Werror -fPIC -shared reference.cpp -o "$JET_CHAIN/ref.so"
/usr/bin/time -o "$JET_CHAIN/ref$1.time" -f "%e %M" timeout 3600 nice -n 15 python -B verify_force.py 16 extended "$1" > "$JET_CHAIN/ref$1.json"
