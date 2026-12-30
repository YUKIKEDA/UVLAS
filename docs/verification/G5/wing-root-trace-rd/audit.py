"""Compare an exact polynomial upper bound to finite-field evaluations."""

import json
import sys
from pathlib import Path

from curve import Poly, eliminate, reduce, t
from sample import inspect, points
from shared import space


def bounds(data, columns):
    for col in columns:
        root = {}
        for key, value in col.items():
            i, j = divmod(key, 32)
            root[i] = root.get(i, 0) + (-1) ** j * value
        assert not any(root.values())
    reduced = [reduce(col) for col in columns]
    upper = eliminate(reduced, 1024)[0]
    for degree in range(1, 5):
        power = {j: int(x) for (j,), x in Poly((t + 1) ** degree, t).terms()}
        reduced.append(reduce(power))
    assert eliminate(reduced, 1024)[0] == upper
    lower = inspect(data, columns)
    assert lower["pg"] == upper > 0 and lower["z"] == 28 and lower["combined"] == upper + 24
    return {"volume": len(columns), "pg_upper": upper, "pg_plus_span_powers": upper, "lower": lower}


def run(src, work):
    data, checks = points()
    interior, all_fields = (bounds(data, free) for free in space(src, work))
    core = interior["pg_upper"]
    full = all_fields["pg_upper"]
    return {
        "modular": checks,
        "interior": interior,
        "global": all_fields,
        "first_strip_internal_remaining": 246 - core,
        "boundary_remaining": 468 - (full - core),
        "pg_remaining": 3 * (4404 - full),
        "with_auxiliary_and_beam": 50892 - 3 * (full + 24),
    }


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1]), Path(sys.argv[2])), indent=2))
