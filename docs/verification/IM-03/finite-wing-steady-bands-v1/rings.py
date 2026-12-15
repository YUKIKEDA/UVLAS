"""Restore finite-core straight-wake ring loads at the ten frozen refinement points."""

import ast
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.linalg import solve

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
RD = ROOT / "rd/aero"
RING = RD / "finite-wing/experiments/uvlm_steady_reference.py"
KERNEL = RD / "kernel/experiments/check_vortex_core_load.py"
RECORD = RD / "finite-wing/records/finite-wing-extended-campaign-result.json"
HASHES = {
    KERNEL: "7c139bfb2e239132eb02fa43979b312f4126f44c88bb93a4d32860b5c7b2d616",
    RING: "36c6c6d03b6ef00bfff11697b9036c0130c364b8f9ac4a48534646d3d71e8ad1",
    RECORD: "046bff5c6d808dc130c5bc993b3a0e9f56ae26d48a3e4380edd90c01a11e74bc",
}
GRIDS = ((16, 96), (32, 96), (16, 192), (32, 192), (16, 384))
CORE = 1.114285714285714e-5
LENGTH = 1024.0


def checked(path):
    data = path.read_bytes()
    if sha256(data).hexdigest() != HASHES[path]:
        raise ValueError("Changed frozen input")
    return data


def frozen():
    # Only literal function definitions, without the unrelated shell-model imports.
    scope = {"np": np, "solve": solve}
    for path, names in (
        (KERNEL, {"kernel"}),
        (RING, {"geometry", "endpoints", "matrix", "linear_load", "run"}),
    ):
        defs = [
            v
            for v in ast.parse(checked(path)).body
            if isinstance(v, ast.FunctionDef) and v.name in names
        ]
        if {v.name for v in defs} != names:
            raise ValueError("Missing frozen function")
        exec(compile(ast.Module(body=defs, type_ignores=[]), str(path), "exec"), scope)
    return scope["run"]


def observe(solution):
    f = float(solution["F"][2])
    my = float(solution["M"][1])
    bands = np.asarray(solution["bands"])
    residual = float(solution["residual"])
    if not (
        bands.shape == (20,)
        and np.isfinite(my)
        and np.isfinite(f)
        and np.all(bands > 0)
        and abs(bands.sum() - f) <= 1e-11 * abs(f)
        and np.max(np.abs(bands - bands[::-1])) <= 1e-10 * abs(f)
        and 0 <= residual < 1e-11
    ):
        raise ValueError("Failed signed load, symmetry, band conservation or original residual")
    return {"Fz": f, "My": my, "bands": bands.tolist(), "residual": residual}


def case(m, n, d):
    return f"d{d}-m{m}-n{n}"


def generate():
    run = frozen()
    return {
        case(m, n, d): observe(run(m, n, d, eps=CORE, length=LENGTH))
        for d in (0, 5)
        for m, n in GRIDS
    }


if __name__ == "__main__":
    print(json.dumps(generate(), indent=2, sort_keys=True, allow_nan=False))
