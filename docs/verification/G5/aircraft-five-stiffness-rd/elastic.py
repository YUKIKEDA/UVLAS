"""Common scaled PG derivatives and member-wise projected elastic checks."""

import json
import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pullback
from coupled import case
from points import STEPS, extrapolate, integrate

OUT = Path(os.environ["STIFF"])
SOURCE = Path(os.environ["BUILD"]) / "plate-inputs/five"
case(SOURCE)
MODEL = json.loads((SOURCE / "box.json").read_text())["model"]
SKIN, RIB = MODEL["materials"]
assert SKIN["young"] == [135e9, 10e9, 10e9] and SKIN["poisson"] == [0.3, 0.3, 0.35]
assert SKIN["shear"] == [3.8e9, 5e9, 5e9] and RIB["young"] == 70e9 and RIB["poisson"] == 0.33
assert len(MODEL["shells"]) == 115
for sheet in MODEL["shells"]:
    ply = sheet["layers"]
    assert all(
        p["axis"]["direction"]["value"] == [0, 1, 0]
        and p["material"] == "1"
        and p["initial_green"]["value"] == [0] * 6
        for p in ply
    )
    assert [p["axis"]["angle"]["value"][0] for p in ply] == [0, 45, -45, 90, 90, -45, 45, 0]


def basis(keys, coeff, cell, u, v, *, du, dv, g):
    take = keys // 3072 == cell
    terms = keys[take]
    mode = terms // 1024 % 3
    i, j = terms // 32 % 32, terms % 32
    assert max(np.max(abs(u)), np.max(abs(v))) < 1
    s, t = u[:, None], v[:, None]
    a, b = s**i, t**j
    val = a * b
    dx = i * s ** np.maximum(i - 1, 0) * b
    dy = a * j * t ** np.maximum(j - 1, 0)
    grad = [dx * x[:, None] + dy * y[:, None] for x, y in zip(du, dv, strict=True)]
    linear = mode == 1
    nz = g.n[:, 2, None]
    for r, d in zip(grad, (g.nt, g.nw), strict=True):
        r[:, linear] += 3 * val[:, linear] * d[:, 2, None] / nz
    image = np.stack([val, *grad], axis=1)
    image[:, :, linear] *= (nz * nz * nz)[:, None]
    scale = np.array([[1, 0, 0], [-0.5, 1, 0], [0.25, -1, 1]])[mode]
    block = image[:, :, None, :] * scale.T
    return (block.reshape(-1, len(terms)) @ coeff[take]).reshape(len(u), 9, -1) * 0.001


def forces(g, m, x, v):
    _, _, grad, _, k, _, det = pullback.local_tensors(g, m, x)
    kv = (k @ v.reshape(-1, 27, 1)).reshape(v.shape)
    return np.stack([grad, kv], axis=-1), det


def finite(m, at):
    lines = SimpleNamespace(vol=m.vol.ravel())
    energy = {k: integrate(lines, at(k).reshape(1, -1, 3, 3))[0] for k in STEPS}
    return np.array(extrapolate(energy))


def save(name, u, f, reference, det, **extra):
    work = u @ f
    scale = 1e-9 + 1e-5 * abs(reference)
    ratio = abs(work - reference) / scale
    assert u.ndim == 1 and f.shape == (len(u), 2)
    np.savez(OUT / (name + ".npz"), u=u, f=f)
    record = {
        "components": len(u),
        "work": work,
        "direct": reference,
        "ratio": ratio,
        "omitted": abs(reference) / scale,
        "min_det": det,
        "passed": bool(max(ratio) <= 1 and (det is None or det > 0)),
        **extra,
    }
    print(json.dumps(record, indent=2, allow_nan=False, default=lambda a: a.tolist()))
    return record["passed"]
