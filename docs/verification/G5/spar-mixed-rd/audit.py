"""Check both orientations and expose scales hidden by the absolute tolerance."""

import json
from pathlib import Path
from unittest.mock import patch

import check


def inspect():
    original = check.run
    captures = []

    def keep(order, direct):
        result = original(order, direct)
        captures.append(result)
        return result

    with patch.object(check, "run", keep):
        result = check.main()
    with Path("result.json").open() as f:
        if result != json.load(f):
            raise ValueError("changed measurement")
    low = captures[0][0]
    high, ref, _ = captures[1]
    keys = ("mass", "tangent", "load_tangent")

    def transposed(data):
        return {k: data[k].T for k in keys}

    q = check.errors(transposed(low), transposed(high), 1e-6)
    independent = check.errors(transposed(high), transposed(ref), 1e-5)

    def relative(data):
        def block(x):
            return dict(check.blocks(x["mass"]))

        m = block(high)
        return {key: check.peak(x - m[key]) / check.peak(m[key]) for key, x in block(data).items()}

    return {
        "quadrature_transposed": q,
        "independent_transposed": independent,
        "mass_quadrature_relative": relative(low),
        "mass_independent_relative": relative(ref),
        "symmetry": {k: check.peak(high[k] - high[k].T) for k in keys},
        "passed": bool(
            result["passed"]
            and max(x for r in (q, independent) for part in r.values() for x in part.values()) <= 1
        ),
    }


if __name__ == "__main__":
    record = inspect()
    print(json.dumps(record, indent=2, allow_nan=False))
    raise SystemExit(not record["passed"])
