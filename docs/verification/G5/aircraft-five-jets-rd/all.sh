#!/usr/bin/env bash
source environment.sh
jobs=()
for first in 0 1 2 3;do
    /usr/bin/time -f '%e %M' -o "$JETS/part$first.time" timeout 2400 python -B all_panels.py "$first" extended "$JETS" > "$JETS/part$first.log" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
python -B all_panels.py combine extended "$JETS" > "$JETS/all.json"
