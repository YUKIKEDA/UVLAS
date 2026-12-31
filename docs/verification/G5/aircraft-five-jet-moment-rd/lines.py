"""Check both cross terms after reducing the depth integral on material lines."""

import json
import os
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

import join
import mapped
import mesh
import numpy as np
import upper
from cardinal_basis import cardinal
from domain import HEIGHT, RADIUS, REAR, D, G, gauss, web_end
from geometry import NODES, SCALE, B
from moments import integrate
from scipy.optimize import brentq
from tensor import slots
from web_action import stress
from web_transfer import displacement


def samples(m):
    bounds = [-1.0, 1.0]
    if m.mid:
        bounds.insert(1, REAR * RADIUS / G / 0.0004)
    else:
        bounds.insert(1, brentq(lambda w: web_end(0.0, np.array([-RADIUS * w]))[0], -1.0, 1.0))
    for a, b in pairwise(bounds):
        ws = gauss(a, b, 7)[0]
        lower, h = m.bounds(ws)
        for x, y in pairwise(np.linspace(*m.knots[:2], 5)):
            pos = gauss(np.maximum(x, lower)[:, None], np.minimum(y, h)[:, None], 16)[0]
            assert np.min(np.diff(pos, axis=1)) > 0
            yield pos.ravel(), np.repeat(ws, 16)


def intervals(m, x, w):
    def cuts(part, i, a, b):
        s = part.local(i, a, b, 0.0)[0]
        return HEIGHT * (s[:, None] - np.array([0.25, 0.5, 0.75]))

    ends = [cuts(m, 0, x, w)]
    if m.mid:
        y = m.horizontal(x, w)[1] - REAR * RADIUS / G
        i = np.searchsorted(mapped.WEB.knots[1:-1], y)
        assert min(i) == max(i)
        ends.append(cuts(mapped.WEB, i[0], y, np.ones_like(w)))
    points = np.column_stack([0 * w, *ends, 0 * w + D])
    return np.sort(points, axis=1)


def compare(a, b):
    x, y = (p.reshape(len(p), -1) for p in (a, b))
    return np.linalg.norm(x - y, axis=1) / np.linalg.norm(y, axis=1)


def elastic(x):
    return stress(x, np.full(len(x), 2700.0))[0][..., 0]


def direct(m, x, w, *, n, z, t):
    knots = intervals(m, x, w)
    d, wt = gauss(knots[:, :-1, None], knots[:, 1:, None], n)
    size = d.size // len(x)
    loads = 0
    traces = []
    gradients = []
    for a in range(0, len(x), 10):
        sl = slice(a, a + 10)
        pos = np.repeat(x[sl], size)
        width = np.repeat(w[sl], size)
        dep = d[sl].ravel()
        basis = mapped.mapped(m, 0, pos, width, dep)
        phi = np.concatenate([b[:, 1:] for _, b in basis], axis=2)
        v = phi @ z
        if t is not None:
            v += np.repeat(t[sl, 0], size, axis=0) + dep[:, None, None] * np.repeat(
                t[sl, 1], size, axis=0
            )
        state = elastic(v) * wt[sl].reshape(-1, 1, 1)
        raw = phi.swapaxes(1, 2) @ state
        values = raw.reshape(-1, size, len(z), 3).sum(axis=1)
        loads = values if a == 0 else np.vstack([loads, values])
        if t is not None:
            coeff = np.stack([np.ones_like(dep), dep], axis=1)
            traces.append(
                np.einsum(
                    "nli,nljk->nijk", coeff.reshape(-1, size, 2), state.reshape(-1, size, 3, 3)
                )
            )
            gradients.append(
                np.einsum(
                    "nli,nljk->nijk",
                    coeff.reshape(-1, size, 2) * wt[sl].reshape(-1, size, 1),
                    phi.reshape(-1, size, 3, len(z)),
                )
            )
    return (loads, np.concatenate(traces), np.concatenate(gradients)) if t is not None else loads


def trial(m, x, w, q, inner):
    a, b = m.horizontal(x, w)
    top, _ = displacement(a, b, q)
    t = np.zeros((len(x), 2, 3, 3))
    t[:, 0, :2] = top[:, 1:]
    if m.mid:
        arm, _ = displacement(0.1 + B * b + 0.002 * SCALE, b, q, arm=True)
        part = upper.offset(m, a, b, w * 0)[:, 1:]
        t[:, 0] += part @ arm
        t[:, 1] = (upper.offset(m, a, b, w * 0 + 1)[:, 1:] - part) @ arm
    blocks = integrate(m, 0, x, w)
    z = np.vstack([inner[ids] for ids, _ in blocks])
    phi = np.concatenate([p for _, p in blocks], axis=3)
    tau = elastic(t.reshape(-1, 3, 3)).reshape(t.shape)
    mass = np.array([[D, D**2 / 2], [D**2 / 2, D**3 / 3]])
    edge = np.einsum("ij,njkl->nikl", mass, tau)
    core = direct(m, x, w, n=11, z=z, t=None)
    right = core + np.einsum("nijk,nijl->nkl", phi, tau)
    left = edge + elastic((phi @ z).reshape(-1, 3, 3)).reshape(t.shape)
    internal, surface, reference = direct(m, x, w, n=18, z=z, t=t)
    return np.column_stack(
        [
            compare(phi, reference),
            compare(left[:, 0], surface[:, 0]),
            compare(left[:, 1], surface[:, 1]),
            compare(right, internal),
            compare(edge, surface),
            compare(core, internal),
        ]
    )


def run():
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as data:
        skin = join.Skin(data)
    q = np.vstack([skin.nodes, *skin.coeff])
    z = 1e-4 * np.cos(np.arange(1, 22429).reshape(-1, 3))
    table = {}
    count = 0
    for m in join.members():
        table[m] = count + slots(m.count)
        count = table[m].max() + 1
    left, log = upper.pullback.element.interpolate(NODES)
    report = []
    with (
        patch.object(upper, "LEFT", left[:, :12]),
        patch.object(upper, "LOG", log[:, :12]),
        patch.object(mesh, "basis", cardinal),
        patch.object(mapped, "numbering", lambda: table),
    ):
        for m in [next(iter(table)), list(table)[2]]:
            tests = np.vstack([trial(m, x, w, q, z) for x, w in samples(m)])
            err = tests[:, :4].max(axis=0)
            omitted = tests[:, 4:].max(axis=0)
            report.append(
                {
                    "mid": m.mid,
                    "points": len(tests),
                    "errors": err.tolist(),
                    "omitted": omitted.tolist(),
                    "passed": bool(max(err) <= 1e-12 and min(omitted) > 1e-12),
                }
            )
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
