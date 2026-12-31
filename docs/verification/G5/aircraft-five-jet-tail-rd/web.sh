#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_TAIL"
for n in 16 18; do
    /usr/bin/time -o "$JET_TAIL/web$n.time" -f '%e %M' timeout 2400 python -B order.py "$n" extended &
    if [[ $n == 16 ]]; then left=$!; else right=$!; fi
done
wait "$left"
wait "$right"
