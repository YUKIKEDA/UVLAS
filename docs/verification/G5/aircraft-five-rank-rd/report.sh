#!/usr/bin/env bash
set -eu
export PYTHONPATH=../spar-sparse-rd:../spar-global-rd:../spar-curved-rd:../spar-trace-coeff-rd:../wing-web-interior-rd
python -B storage.py "$trial" > "$trial/storage.json"
