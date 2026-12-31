#!/usr/bin/env bash
source environment.sh
/usr/bin/time -f '%e %M' -o "$JETS/run.time" timeout 2400 python -B jets.py 16 extended > "$JETS/panel.json"
