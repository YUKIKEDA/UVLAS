#!/usr/bin/env bash
source ../aircraft-five-select-rd/environment.sh
export PYTHONPATH=../aircraft-five-power-rd:$PYTHONPATH
/usr/bin/time -f '%e %M' -o "$BATCH/final.time" timeout 2400 python -B compare_joint.py > "$BATCH/report.json"
