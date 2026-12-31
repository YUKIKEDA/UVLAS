"""Thin weighted evaluation on each trimmed panel including its web trace."""

import os
from pathlib import Path

import numpy as np
from domain import RADIUS, REAR, G, quadrature
from join import members
from tensor import modes, slots

DIR = Path(os.environ["RANKDIR"])
MEMBERS = list(members())
WEB = MEMBERS[0]
IDS = {}
START = [0]
for entry in MEMBERS:
    IDS[entry] = slots(entry.count) + START[-1]
    START.append(int(IDS[entry].max() + 1))
assert START[-1] == 7476


def columns(member, i):
    ids = IDS[member][i]
    if not member.mid or not member.part:
        return ids
    part = np.searchsorted(WEB.knots[1:-1], member.mid)
    return np.r_[ids, IDS[WEB][part]]


def evaluate(member, i):
    s, t, w, x, d, dm = quadrature(member, i)
    assert dm.min() > 0
    raw = modes(s, t, w) * member.factor(x, w, d)[:, None]
    if member.mid and member.part:
        sign = 2 * member.part - 3
        length = member.horizontal(x, w)[1] + REAR * RADIUS * sign / G
        part = np.searchsorted(WEB.knots[1:-1], length)
        assert np.all(part == np.searchsorted(WEB.knots[1:-1], member.mid))
        width = np.full_like(w, -sign)
        a, b = WEB.local(part[0], length, width, d)
        low, high = member.bounds(w)
        coeff = (x - low) / (high - low) if sign < 0 else np.ones_like(x)
        edge = modes(a, b, width) * (coeff * WEB.factor(length, width, d))[:, None]
        raw = np.column_stack([raw, edge])
    return raw * np.sqrt(dm)[:, None]


PANELS = [(m, j) for m in MEMBERS for j in range(m.count)]
LIST = [columns(*p) for p in PANELS]
HITS = np.bincount(np.concatenate(LIST))
assert len(LIST) == 44 and HITS.min() == 1
SHARED = np.flatnonzero(HITS > 1)


def metric(a):
    b = a / np.linalg.norm(a, axis=0)
    values = np.linalg.svd(b, compute_uv=False)
    ratio = values[-1] / values[0]
    ranks = [int(sum(values > tol * values[0])) for tol in (1e-9, 1e-10, 1e-11)]
    try:
        np.linalg.cholesky(b.T @ b)
        chol = True
    except np.linalg.LinAlgError:
        chol = False
    return {
        "columns": len(values),
        "ranks": ranks,
        "ratio": ratio,
        "mass_min": values[-1] ** 2,
        "condition": ratio**-2,
        "cholesky": chol,
        "passes": bool(min(ranks) == len(values) and values[-1] ** 2 > 1e-10),
    }
