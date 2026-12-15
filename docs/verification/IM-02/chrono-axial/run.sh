#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source activate
python3 axial.py 1/268435456 nominal.json >nominal.log
python3 axial.py 13/10000 control.json >control.log
python3 compare.py "${1:-source}" | tee comparison.txt
