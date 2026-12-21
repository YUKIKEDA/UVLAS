"""Design envelopes, decimal seconds and binary memory. No timing extrapolation from FLOPs."""

import json
from pathlib import Path
from statistics import median

import numpy as np


def check_shift():
    # Test the discrete-delay transfer at one complex mode against an explicit shift.
    z = 1.001 * np.exp(0.31j)
    h = np.array([0.2, -0.3, 0.7, 0.12])
    shift = np.diag(np.ones(len(h) - 1), k=-1)
    source = np.eye(len(h))[:, 0]
    direct = h @ np.linalg.solve(z * np.eye(len(h)) - shift, source)
    lag = h @ z ** (-np.arange(1, len(h) + 1))
    np.testing.assert_allclose(lag, direct, rtol=1e-13, atol=1e-14)
    if abs(z * lag - direct) < 1e-4:
        raise ArithmeticError("lost one time step")


def estimate(rows, build, factor):
    n, te, q, width = 5000, 150, 105000, 512
    vertices = (te + 2) * (rows + 1)
    state = 8 * (te * rows + 3 * vertices)
    # Candidate envelope. The actual sparse row lengths and fill must be measured.
    sizes = {
        "aero_matrix_and_lu": 16 * n**2,
        "three_wakes": 3 * state,
        "structural_csr_shared_pattern": q * width * (4 + 3 * 8) + 8 * (q + 1),
        "complex_basis_96": 16 * 96 * (q * 4 + 2 * n + state // 8),
        "normal_lag_blocks": 8 * n * rows * te,
    }
    cap = 48 * 2**30
    reserve = 24 * 2**30
    footprint = sum(sizes.values())
    # Maximum 48 speeds. Reserve 2 hours globally and half the per-speed slot
    # for stability, equilibrium residuals, structural solves, and checkpoints.
    slot = (12 - 2) * 3600 / 48
    return {
        "rows": rows,
        "bytes": sizes,
        "subtotal_GiB": footprint / 2**30,
        "fits_candidate_allocation": footprint <= cap - reserve,
        "dense_wake_jacobian_GiB": 8 * (state // 8) ** 2 / 2**30,
        "speed_slot_s": slot,
        "full_builds_in_half_slot": int((slot / 2) / (build + factor)),
    }


if __name__ == "__main__":
    check_shift()
    trials = json.loads(Path(__file__).with_name("samples.json").read_text())["wing"]
    if len(trials) != 3 or any(s["panels"] != 5000 for s in trials):
        raise ValueError("three 5000-panel trials required")
    build = median(s["build_s"] for s in trials)
    lu = median(s["lu_s"] for s in trials)
    table = [estimate(r, build, lu) for r in (500, 1000, 2000, 4000)]
    if table[-1]["fits_candidate_allocation"]:
        raise ArithmeticError("large wake should trigger streaming")
    print(json.dumps(table, indent=2))
