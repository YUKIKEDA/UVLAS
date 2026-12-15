"""Complete the three-by-three steady line-load comparison from verified original rows."""

import argparse
import json
import sys
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "finite-wing-band-trend-v1"
STAMP = "02402d085008e2159033668a1a097fd19dcb4cdc7c90b8c1b9758a1ccbe6defa"
if sha256((PRIOR / "solve_bands.py").read_bytes()).hexdigest() != STAMP:
    raise ValueError("Different even reduction")
sys.path.insert(0, str(PRIOR))
import solve_bands as bands  # noqa: E402

MISSING = ((8, 96), (8, 192), (8, 384), (32, 384))


def run(d, m, n):
    if (m, n) not in MISSING:
        raise ValueError("Use the existing grid records")
    lattice = bands.h.grid(m, n, d)
    x, rhs = bands.solve(lattice, n)
    residual, discrepancy = bands.verify(lattice, x, rhs, m == 8)
    f, my, strip = bands.h.loads(*lattice[:2], x)
    observed = bands.h.rings.observe(
        {"F": [0, 0, f], "M": [0, my, 0], "bands": strip, "residual": residual}
    )
    observed.update(dihedral=d, span=n, chord=m, coefficient_difference=discrepancy)
    return observed


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("dihedral", type=int, choices=(0, 5))
    cli.add_argument("chord", type=int)
    cli.add_argument("span", type=int)
    args = cli.parse_args()
    print(
        json.dumps(
            run(args.dihedral, args.chord, args.span), indent=2, sort_keys=True, allow_nan=False
        )
    )
