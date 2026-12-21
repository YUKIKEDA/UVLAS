"""Check the G1 grid changes component by component against the finer result."""

import json
import math
import subprocess
import sys
from pathlib import Path

rows = json.loads(Path(__file__).with_name("grids.json").read_bytes())
if len(sys.argv) == 2:
    runner = Path(__file__).resolve().parents[3] / "solver" / "refinement.py"
    rows = [
        json.loads(
            subprocess.check_output(
                [
                    sys.executable,
                    str(runner),
                    sys.argv[1],
                    str(r["structure"]),
                    str(r["aero"]),
                    str(r["order"]),
                    r["edge_velocity"],
                ]
            )
        )
        for r in rows
    ]
elif len(sys.argv) != 1:
    raise SystemExit("usage: budget.py [uvlas]")
cases = {(r["structure"], r["aero"], r["order"], r["edge_velocity"]): r for r in rows}
if len(cases) != len(rows):
    raise ValueError("duplicate case")


def compare(coarse, fine):
    left, right = cases[coarse], cases[fine]
    changes = []
    for key in ("tip_m", "force_N", "moment_Nm", "reaction_N", "support_Nm"):
        for axis, x, y in zip("xyz", left[key], right[key], strict=True):
            change = abs((x - y) / y)
            if not math.isfinite(change):
                raise ArithmeticError(key)
            changes.append((change, key, axis))
    worst, key, axis = max(changes)
    print(coarse, "->", fine, key, axis, f"{100 * worst:.6g}%")
    return [v for v, _, _ in changes]


p = "prescribed"
i = "induced"
base = (16, 16, 5, p)
compare((4, 16, 5, p), (8, 16, 5, p))
compare((8, 16, 5, p), base)
compare((16, 8, 5, p), base)
changes = [
    compare(base, (24, 16, 5, p)),
    compare((24, 16, 5, p), (24, 32, 5, p)),
    compare((24, 16, 5, p), (24, 16, 6, p)),
]
compare(base, (16, 32, 5, p))
compare(base, (16, 16, 6, p))
budget = max(map(sum, zip(*changes, strict=True)))
print("prescribed sum", f"{100 * budget:.6g}%")
compare((16, 8, 5, i), (16, 16, 5, i))
compare((16, 16, 5, i), (16, 32, 5, i))
compare((16, 32, 5, i), (16, 48, 5, i))
compare((16, 32, 5, i), (16, 32, 6, i))
induced_changes = [
    compare((16, 32, 5, i), (24, 32, 5, i)),
    compare((24, 32, 5, i), (24, 48, 5, i)),
    compare((24, 32, 5, i), (24, 32, 6, i)),
]
induced = max(map(sum, zip(*induced_changes, strict=True)))
print("induced sum", f"{100 * induced:.6g}%")
if max(budget, induced) > 0.01:
    raise SystemExit("G1 remains open: grid change above 1%")
