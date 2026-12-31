#!/usr/bin/env bash
set -eu
jobs=()
for n in 16 18; do
    export SKINRANK=$paired/$n
    mkdir -p "$SKINRANK"
    for k in rear main0 main8;do
        args=(../aircraft-five-skin-rank-rd/rear.py)
        if [[ $k != rear ]]; then
            i=${k#main}
            args=(../aircraft-five-skin-rank-rd/mainwing.py "$i" "$((i+8))")
        fi
        /usr/bin/time -f '%e %M' -o "$SKINRANK/$k.time" timeout 2400 python -B rule.py \
            "$n" "${args[@]}" > "$SKINRANK/$k.jsonl" &
        jobs+=("$!")
    done
done
for pid in "${jobs[@]}";do wait "$pid";done
