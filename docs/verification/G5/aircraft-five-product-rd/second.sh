#!/usr/bin/env bash
set -eu
export PRECISE="$PRODUCT/second" PGFIRST="$PRODUCT/pg"
mkdir -p "$PRECISE"
jobs=()
for n in 16 18;do
    for kind in double extended;do
        timeout 2400 python -B ../aircraft-five-precision-rd/sample.py "$n" "$kind" > "$PRECISE/$n-$kind.json" &
        jobs+=("$!")
    done
done
for pid in "${jobs[@]}";do wait "$pid";done
