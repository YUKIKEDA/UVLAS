"""Combine the sampled and compressed blocks of a symmetric mass approximation."""

import json
import os
import sys
from pathlib import Path

import numpy as np
from bound import LIMIT
from compare_joint import compare

OUT = Path(os.environ["CLOSURE"])
SOURCE = Path(os.environ["GEOMETRY"])


def norm(a):
    return np.linalg.norm(a, ord=2)


def read_update():
    update = {}

    def hook(frame, event, result):
        if event == "return" and frame.f_code is compare.__code__:
            for k in ("u", "b", "h"):
                update[k] = frame.f_locals[k]

    sys.setprofile(hook)
    try:
        report = compare()
    finally:
        sys.setprofile(None)
    assert report[16]["passed"] and report[18]["passed"]
    return update["u"], update["b"], update["h"]


def bound(n, u, b, h):
    with np.load(SOURCE / f"selected{n}.npz") as f:
        assert np.array_equal(f["basis"], u)
        g = u + f["defect"]
    raw = u.T @ g
    k = (raw + raw.T) / 2
    g0 = g - u @ raw
    b0 = b - u @ (u.T @ b)
    diag = norm(h.T @ k @ h - np.eye(len(k)))
    cross = norm((g0 + b0 @ k) @ h)
    increment = 2 * norm(b0) * norm(g0) + norm(b0) ** 2 * norm(k)
    rest = json.loads((OUT / f"bound{n}.json").read_text())["rest"]
    upper = max(LIMIT + increment, diag) + cross if rest["passed"] else None
    return {
        "symmetric_adjustment": norm(k - raw),
        "selected": diag,
        "cross": cross,
        "complement_change": increment,
        "upper": upper,
        "passed": bool(upper is not None and upper <= 1e-8),
    }


def test_dense():
    i, j = np.indices((24, 24))
    basis = np.linalg.qr(np.cos(i * j + i + j))[0][:, :4]
    mass = np.eye(24) + 1e-7 * np.sin(i + j + i * j)
    correction = 1e-7 * np.cos(i[:, :4] + j[:, :4] ** 2)
    w = np.eye(24) + basis @ correction.T
    e = w.T @ mass @ w - np.eye(24)
    p = np.eye(24) - basis @ basis.T
    g = mass @ basis
    k = basis.T @ g
    h = np.eye(4) + correction.T @ basis
    d = norm(h.T @ k @ h - np.eye(4))
    c = norm(p @ (g + correction @ k) @ h)
    upper = (
        max(
            d,
            norm(p @ (mass - np.eye(24)) @ p)
            + 2 * norm(p @ correction) * norm(p @ g)
            + norm(p @ correction) ** 2 * norm(k),
        )
        + c
    )
    assert norm(e) <= upper
    return {"direct": norm(e), "upper": upper}


if __name__ == "__main__":
    u, b, h = read_update()
    output = {"dense": test_dense(), "orthogonality": norm(u.T @ u - np.eye(u.shape[1]))}
    for n in [16, 18]:
        output[str(n)] = bound(n, u, b, h)
    print(json.dumps(output, indent=2, allow_nan=False))
