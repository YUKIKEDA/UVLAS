#!/usr/bin/env bash
set -eu
export OBSERVE="$paired/o8-8"
mkdir -p "$OBSERVE"
jobs=()
for wing in rear main;do
    /usr/bin/time -f '%e %M' -o "$OBSERVE/$wing.time" timeout 2400 python -B rule.py \
        8 compare.py "$wing" > "$OBSERVE/$wing.json" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
