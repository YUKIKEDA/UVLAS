#!/usr/bin/env bash
set -eu
base=$1
wing=$2
jobs=()
for n in 16 18;do
    export OBSERVE="$paired/o$base-$n"
    mkdir -p "$OBSERVE"
    /usr/bin/time -f '%e %M' -o "$OBSERVE/$wing.time" timeout 2400 python -B rule.py \
        "$n" compare.py "$wing" > "$OBSERVE/$wing.json" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
