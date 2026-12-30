#!/usr/bin/env bash
set -eu
export WORK="$work" TRIAL="$trial" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ulimit -v 2097152
timeout 2400 python -B diagnose.py
timeout 2400 python -B isolate.py
