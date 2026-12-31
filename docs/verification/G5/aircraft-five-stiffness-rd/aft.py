"""Recover the tail material frames and compare work and curvature to finite motion."""

import inspect
from types import SimpleNamespace

import numpy as np
import pullback
import tail
from assemble import spaces
from elastic import basis, finite, forces, save


def material():
    code = inspect.getsource(pullback.material)
    for a, b in [
        ("0.001 * d", "0.0006 * d"),
        ("0.0000625", "0.0000375"),
        ("= 1000", "= 1 / 0.0006"),
        ("= 2000", "= 2 / 0.0006"),
    ]:
        assert code.count(a) == 1
        code = code.replace(a, b)
    scope = vars(pullback).copy()
    exec(code, scope)
    return scope["material"]


MATERIAL = material()


def coordinates(i, p, cell):
    x, w = tail.X, tail.W
    h, k = divmod(cell, 4)
    t = np.repeat((x + 1 + 2 * k) / 8, 8)
    y = (i + t) / 14
    c = 0.16 - 0.096 * y
    width = 0.16 - 0.096 * i / 14
    lo = (p * c + h * width / 4) / 5
    hi = np.minimum((p + 1) * c, p * c + (h + 1) * width / 4) / 5
    a = lo + (hi - lo) * np.tile((1 + x) / 2, 8)
    area = (hi - lo) * np.outer(w, w).ravel() / (16 * 14)
    one = np.ones_like(a)
    pos = np.column_stack([1.2 + tail.K * y + a, y, 0.15 + 0.1 * a * (c - a)])
    r = np.column_stack([one, 0 * one, 0.1 * (c - 2 * a)])
    s = np.column_stack([one * tail.K, one, -0.0096 * a])
    n = np.cross(r, s)
    norm = np.linalg.norm(n, axis=1)[:, None]
    n /= norm

    def change(da, dy):
        v = np.cross([0, 0, da], s) + np.cross(r, [0, 0, dy])
        return (v - n * np.sum(n * v, axis=1)[:, None]) / norm

    nt, nw = change(-0.2, -0.0096), change(-0.0096, 0)
    axis = np.array([0, 1, 0]) - n * n[:, 1, None]
    axis /= np.linalg.norm(axis, axis=1)[:, None]
    axes = np.stack([axis, np.cross(n, axis), n], axis=-1)
    g = SimpleNamespace(
        n=n, nt=nt, nw=nw, axes=axes, area=area, pt=r - 0.0003 * nt, pw=s - 0.0003 * nw
    )
    u = 8 * (5 * a - p * c) / width - 2 * h - 1
    v = 8 * t - 2 * k - 1
    du = (40 * one / width, 0.096 * p * 8 * one / width)
    dv = (0 * one, 112 * one)
    zero = n * 0
    origin = np.stack(
        [pos - 0.0003 * n, 0.0006 * n, zero, g.pt, 0.0006 * nt, zero, g.pw, 0.0006 * nw, zero],
        axis=-1,
    )
    return g, u, v, du, dv, origin


def sample(i, p, cell, local, q):
    g, u, v, du, dv, origin = coordinates(i, p, cell)
    phi = basis(*local, cell, u, v, du=du, dv=dv, g=g)
    m = MATERIAL(g)
    state = (phi @ q).reshape(len(u), 9, 2, 3).transpose(0, 3, 1, 2)
    loads, det = forces(g, m, origin + state[..., 0], state[..., 1])
    f = phi.reshape(-1, len(q)).T @ loads.transpose(0, 2, 1, 3).reshape(-1, 6)

    def perturbed(k):
        return m.frame + (state[..., 0] + 0.0005 * k * state[..., 1])[:, None] @ m.grad

    return f, finite(m, perturbed), det


def run():
    x = tail.states()
    x[:, :3] *= 0.0002
    f = np.zeros_like(x)
    minimum = np.inf
    expected = np.zeros(2)
    for i in range(7):
        core, bound = spaces(tail.COMMON, "tail", i, 0)
        q = core @ x[tail.inside(i)] + bound @ x[:468]
        out = np.zeros_like(q)
        start = 0
        for p in range(5):
            with np.load(tail.STRIP / f"tail-{5 * i + p}.npz") as src:
                local = src["keys"], src["q"]
            block = slice(start, start + local[1].shape[1])
            start = block.stop
            for cell in range(16):
                loads, direct, det = sample(i, p, cell, local, q[block])
                out[block] += loads
                expected += direct
                minimum = min(minimum, det)
        assert start == 1595
        f[:468] += bound.T @ out
        f[tail.inside(i)] = core.T @ out
    return save("aft", x[:, 3:].ravel(), f.reshape(-1, 2), expected, minimum)


if __name__ == "__main__":
    raise SystemExit(not run())
