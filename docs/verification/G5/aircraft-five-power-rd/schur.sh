#!/usr/bin/env bash
source ../aircraft-five-select-rd/environment.sh
export PYTHONPATH=../aircraft-five-select-rd:$PYTHONPATH
export REPLAY="$PGFIRST"
export SKINRANK="$PRODUCT/18"
/usr/bin/time -f "%e %M" -o "$POWER/schur.time" timeout 2400 python -B schur.py > "$POWER/schur.json"
