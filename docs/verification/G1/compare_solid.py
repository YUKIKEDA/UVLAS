"""Read the G1 test_shell log only after generating the independent solid result."""

import json
import math
import re
import sys
from pathlib import Path

rows = json.loads(Path(sys.argv[1]).read_bytes())["results"]
log = Path(sys.argv[2]).read_text(encoding="utf-8")
product = {
    (float(h), int(n)): float(value)
    for h, n, value in re.findall(r"^h (\S+) ny (\d+) pure \S+ tip ratio (\S+)", log, re.MULTILINE)
}
if set(product) != {(h, n) for h in (0.02, 0.002) for n in (2, 8)}:
    raise ValueError("missing or unexpected product output")


def ratio(h, n):
    (v,) = (r["tip_ratio"] for r in rows if r["thickness_m"] == h and r["mesh"][1] == n)
    if not math.isfinite(v) or v <= 0:
        raise ValueError(v)
    return v


comparison = []
for (h, n), value in sorted(product.items(), reverse=True):
    same, refined = ratio(h, n), ratio(h, 64)
    comparison.append(
        {
            "thickness_m": h,
            "ny": n,
            "product_tip_ratio": value,
            "same_grid_difference_percent": 100 * abs(value / same - 1),
            "refined_difference_percent": 100 * abs(value / refined - 1),
            "solid_32_to_64_percent": 100 * abs(ratio(h, 32) / refined - 1),
        }
    )
print(json.dumps(comparison, indent=2, allow_nan=False))
