#!/usr/bin/env bash
source environment.sh
/usr/bin/time -o "$JET_REUSE/refine.time" -f "%e %M" timeout 2400 python -B refinement.py > "$JET_REUSE/refine.json"
