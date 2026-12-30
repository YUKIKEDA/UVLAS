#!/usr/bin/env bash
set -eu
export PYTHONPATH=${revision:-..}:../wing-web-action-rd:../wing-web-interior-rd:../wing-edge-rd:../spar-sparse-rd:../spar-global-rd:../spar-curved-rd:../spar-trace-coeff-rd
sed 's/divisions(16, 6)/divisions(16, 5)/' ../aircraft-second-rd/ribs.py > "$trial/ribs.py"
python -B "$trial/ribs.py" > "$trial/ribs.json"
python -B count.py "$trial" > "$trial/result.json"
