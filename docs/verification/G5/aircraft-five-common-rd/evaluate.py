"""Lift supported common traces into the complete volume and check the original seams."""

import json
import sys
from pathlib import Path

import numpy as np
from projected import constraints, entries


def load_strip(folder, base, i):
    keys = set()
    for p in range(5):
        with np.load(folder / f"{base}-{5 * i + p}.npz") as f:
            keys.update(k - 20480 for _, k, _ in entries(base, i, p, f["keys"]) if k >= 20480)
    keys = np.array(sorted(keys))
    a, b = constraints(folder, base, i)
    assert len(keys) == len(b)
    return a, b, keys


def extract(folder, i, order, trace):
    with np.load(folder / f"{i}-{order}.npz") as f:
        target = f["target"]
        rhs = target @ trace[i * 130 : i * 130 + target.shape[1]]
        return f["core"], f["right"] @ (rhs / f["s"][:, None])


def run(strip, folder, traces, base, order):
    main = base == "coupled"
    n = 16 if main else 7
    k = 754 if main else 468
    h = 456 if main else 642
    assert n * h + k == (8050 if main else 4962)
    trace = np.load(traces / f"trace{order}.npy")
    assert trace.shape == ((n + 4) * 130, k)
    x = np.empty((1595 * n, k))
    for i in range(n):
        _, x[1595 * i : 1595 * (i + 1)] = extract(folder, i, order, trace)
    scale = np.linalg.norm(x, axis=0)
    assert np.all(scale > 0)
    x /= scale
    q, r = np.linalg.qr(x, mode="reduced")
    singular = np.linalg.svd(r, compute_uv=False)
    assert np.isfinite(singular).all()
    np.save(traces / f"orthogonal{order}.npy", q)
    errors = {key: {"chord": 0.0, "seam": 0.0} for key in ("raw", "orthogonal")}
    residual = 0.0
    largest = 0.0
    cross = 0.0
    previous = np.zeros((2, 5120, k))
    for i in range(n):
        a, b, keys = load_strip(strip, base, i)
        with np.load(folder / f"{i}-{order}.npz") as f:
            core = f["core"]
        assert core.shape == (1595, h)
        residual = max(residual, np.max(abs(a @ core)), np.max(abs(b @ core)))
        largest = max(largest, np.linalg.norm(core.T @ core - np.eye(h)))
        block = slice(1595 * i, 1595 * (i + 1))
        cross += np.linalg.norm(core.T @ x[block]) ** 2
        for j, (key, m) in enumerate([("raw", x), ("orthogonal", q)]):
            col = m[block]
            y = np.zeros((10240, k))
            y[keys] = b @ col
            errors[key]["chord"] = max(errors[key]["chord"], np.max(abs(a @ col)))
            errors[key]["seam"] = max(errors[key]["seam"], np.max(abs(y[:5120] + previous[j])))
            previous[j] = y[5120:]
    assert not np.any(previous)
    change = largest + np.sqrt(cross)
    lower = min(1.0, singular[-1] ** 2) - change
    condition = np.sqrt((max(1.0, singular[0] ** 2) + change) / lower) if lower > 0 else None
    return {
        "core_residual": residual,
        "s_min": singular[-1],
        "s_max": singular[0],
        "condition": condition,
        "gram_error_bound": change,
        "residual": errors,
    }


def compare(folder, n):
    q, z = (np.load(folder / f"orthogonal{o}.npy", mmap_mode="r") for o in (0, 1))
    common = z.T @ q
    error = np.zeros_like(common)
    for i in range(n):
        rows = slice(1595 * i, 1595 * (i + 1))
        block = q[rows] - z[rows] @ common
        error += block.T @ block
    return np.sqrt(np.linalg.eigvalsh(error)[-1])


if __name__ == "__main__":
    strip, output, support, base = sys.argv[1:]
    folder = Path(output) / base
    traces = Path(support) / base
    results = [run(Path(strip), folder, traces, base, o) for o in (0, 1)]
    sine = compare(traces, 16 if base == "coupled" else 7)
    peak = max(
        max([r["core_residual"], *[v for data in r["residual"].values() for v in data.values()]])
        for r in results
    )
    passed = (
        sine <= 1e-6
        and peak <= 1e-9
        and all(r["condition"] is not None and r["condition"] <= 1e8 for r in results)
    )
    print(
        json.dumps(
            {"pass": bool(passed), "angle": sine, "orders": results}, indent=2, allow_nan=False
        )
    )
