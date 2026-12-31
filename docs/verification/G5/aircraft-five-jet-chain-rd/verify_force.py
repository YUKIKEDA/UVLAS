"""Integrate both forces independently, accepting only binary64 geometry."""

import ctypes as ct
import json
import os
import sys
from pathlib import Path

import horizontal
import jets
import numpy as np
import tail
from assemble import spaces
from elastic import basis
from material import ROT, D, W
from pressure import LOAD
from tangent import GRAD, H

RUN = Path(os.environ["JET_CHAIN"])
ref = ct.CDLL(str(RUN / "ref.so"))
fp = np.ctypeslib.ndpointer(dtype=np.float64, flags=("C_CONTIGUOUS", "ALIGNED"))
raw = np.ctypeslib.ndpointer(dtype=np.dtype("V16"), flags="C_CONTIGUOUS")
ref.expand.argtypes = [fp, fp, raw]
ref.cell.argtypes = [ct.c_size_t] + [fp] * 8 + [raw, raw]
ref.collect.argtypes = [fp, raw, raw, raw]
ref.finish.argtypes = [raw, fp, ct.c_double, fp, fp]
for fn in [ref.expand, ref.cell, ref.collect, ref.finish]:
    fn.restype = None


def zeros(n):
    a = np.zeros(n, dtype="V16")
    assert a.ctypes.data % 16 == 0
    return a


def geometry(g):
    base = np.stack([g.pt, g.pw, g.n], axis=-1).astype(float)
    rate = np.stack([g.nt, g.nw, 0 * g.n], axis=-1).astype(float)
    jac = base[:, None] + H * D[:, None, None] * rate[:, None]
    span = np.array([0.0, 1.0, 0.0]) - base[:, :, 2] * base[:, 1, 2, None]
    span /= np.linalg.norm(span, axis=1)[:, None]
    frame = np.stack([span, np.cross(base[:, :, 2], span), base[:, :, 2]], axis=-1)[:, None] @ ROT
    grad = GRAD @ (np.linalg.inv(jac) @ frame)
    weights = np.asarray(g.area[:, None] * np.linalg.det(jac) * (1000 * H * W), float)
    assert frame.shape == (256, 56, 3, 3) and grad.shape == (256, 56, 9, 3)
    assert weights.shape == (256, 56) and jets.LAW.shape == (6, 6) and g.area.shape == (256,)
    return frame, grad, weights, jets.LAW, (base + H * rate)[:, :, :2], g.area


def run(step):
    u = np.load(
        Path(os.environ["JET_PAIR"]) / "state0.npy" if step == 4 else RUN / f"state{step}.npy"
    )
    assert u.shape == (14886, 2)
    total = zeros(14886 * 2)
    coords, _ = horizontal.kernels(16)
    for i in reversed(range(7)):
        lo = 1404 + 1926 * i
        mat = np.ascontiguousarray(np.column_stack(spaces(tail.COMMON, "tail", i, 0)))
        assert mat.shape == (1595, 1110)
        state = zeros(1595 * 3)
        force = zeros(1595 * 6)
        ref.expand(mat, np.r_[u[lo : lo + 1926], u[:1404]], state)
        pos = 0
        for p in range(5):
            with np.load(tail.STRIP / f"tail-{i * 5 + p}.npz") as data:
                keys, q = data["keys"], data["q"]
            length = q.shape[1]
            assert 0 < length <= 1595 - pos
            for k in reversed(range(16)):
                g, x, y, dx, dy, _ = coords(i, p, k)
                phi = basis(keys, q, k, x, y, du=dx, dv=dy, g=g)
                assert phi.shape == (256, 9, length)
                data = (phi, phi[:, :3].sum(axis=1), *geometry(g))
                ref.cell(
                    length, *map(np.ascontiguousarray, data), state[3 * pos :], force[6 * pos :]
                )
            pos += length
        assert pos == 1595
        ref.collect(mat, force, total, total[lo * 2 :])
        print(i, file=sys.stderr, flush=True)
    rhs = np.empty(len(u))
    r = np.empty_like(rhs)
    g = np.ascontiguousarray(np.load(LOAD / "solution.npz")["rhs"][84051:, 0], dtype=float)
    assert g.shape == rhs.shape
    ref.finish(total, g, step / 128, rhs, r)
    print(
        json.dumps(
            {
                "step": step,
                "load_norm": float(np.linalg.norm(rhs)),
                "residual_norm": float(np.linalg.norm(r)),
                "relative": float(np.linalg.norm(r) / np.linalg.norm(rhs)),
            },
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    run(int(sys.argv[-1]))
