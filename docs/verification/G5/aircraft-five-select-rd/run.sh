#!/usr/bin/env bash
source environment.sh
export PRECISE="$SELECTED"
for pass in prepare16 check16 check18;do
    jobs=()
    for start in {0..14..2};do
        /usr/bin/time -f '%e %M' -o "$SELECTED/$pass-$start.time" timeout 2400 python -B evaluate.py "${pass: -2}" extended "${pass::-2}" "$start" &
        jobs+=("$!")
    done
    for pid in "${jobs[@]}";do wait "$pid";done
done
timeout 2400 python -B combine.py 16 extended > "$SELECTED/wing.json"
timeout 2400 python -B shared.py > "$SELECTED/shared.json"
