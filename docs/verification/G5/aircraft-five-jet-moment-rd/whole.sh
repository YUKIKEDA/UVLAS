#!/usr/bin/env bash
source environment.sh
bash inside.sh
bash mixed.sh
bash report.sh
/usr/bin/time -o "$JET_MOMENT/whole.time" -f '%e %M' timeout 2400 python -B totals.py 16 extended > "$JET_MOMENT/whole.json"
