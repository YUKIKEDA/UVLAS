#!/usr/bin/env bash
source environment.sh
export SKINRANK="$CLOSURE/16"
/usr/bin/time -f '%e %M' -o "$CLOSURE/combine.time" timeout 2400 python -B combine_bound.py > "$CLOSURE/whole.json"
