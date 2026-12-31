#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_NONLINEAR"
/usr/bin/time -o "$JET_NONLINEAR/tail.time" -f "%e %M" timeout 2400 python -B tail_shell.py 16 extended
