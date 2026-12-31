#!/usr/bin/env bash
source environment.sh
python -B cost.py 16 extended > "$JET_MOMENT/cost.json"
