#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_NEWTON"
/usr/bin/time -o "$JET_NEWTON/solve.time" -f "%e %M" timeout 1800 python -B solve_trial.py 16 extended 4
