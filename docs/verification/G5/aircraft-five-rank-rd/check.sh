#!/usr/bin/env bash
set -eu
sed -e 's|a = c / 2 + (s + 5) / 80|a = 3 * c / 5 + (s + 1) / 100|' -e 's|CELL = 8 \* 3072|CELL = 0|' ../wing-root-trace-rd/curve.py > "$trial/curve.py"
export PYTHONPATH="$trial":../wing-root-trace-rd:../spar-trace-coeff-rd
/usr/bin/time -f '%e %M' -o "$trial/check.time" timeout 2400 python -B check.py "$trial"
