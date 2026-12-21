"""Compare thickness, surface mesh and integration changes for each frequency."""

import json
import math
from pathlib import Path

root = Path(__file__).resolve().parent
rows = json.loads((root / "curved.json").read_bytes())["results"]
ref = {tuple(r["mesh"]): r["Hz"] for r in rows}
data = {}
for line in (root / "refine.txt").read_text().splitlines():
    n, order, *values = line.split()
    if len(values) != 3:
        raise ValueError(line)
    data[int(n), int(order)] = list(map(float, values))
for j in range(3):
    a = data[16, 5][j]
    b = data[20, 5][j]
    c = ref[16, 32, 2][j]
    thickness = abs(a / c - 1)
    mesh = abs(a / b - 1)
    integration = max(abs(data[n, 5][j] / data[n, 6][j] - 1) for n in (16, 20))
    total = thickness + mesh + integration
    print(j + 1, "thickness", thickness, "surface", mesh, "quadrature", integration, "sum", total)
    if not math.isfinite(total) or total > 0.004:
        raise SystemExit("frequency budget exceeded")
