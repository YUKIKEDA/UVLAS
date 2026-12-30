"""Evaluate shared material points for every web and rib panel in SI units."""

import json
from functools import lru_cache

import numpy as np
from domain import RADIUS, REAR, D, G, members
from edge import STEP, error, invert, matrix, move, pg
from geometry import ROT, SHIFT, E
from lift import weight
from tensor import modes, slots

WEB, *RIBS = members()
LOWER = E[2]
AFFINE = np.array([[1.0, 0.02, -0.03], [0.04, 0.95, 0.02], [0.03, 0.05, 1.04]])


@lru_cache
def positions(member):
    ids = slots(member.count)
    seed = 1000 * member.mid + 17 * member.part + 1
    origin = np.arange((ids.max() + 1) * 3).reshape(-1, 3)
    return 0.000001 * np.sin(seed + origin)[ids]


def motion(member, i, long, w, d, *, broken=False):
    s, t = member.local(i, long, w, d)
    weights = positions(member)[i]
    if broken:
        weights = np.roll(weights, 1, axis=0)
    return member.factor(long, w, d)[:, None] * (modes(s, t, w) @ weights)


def web(x, y, d):
    r = x - 0.26 - REAR * y
    long = y + REAR * r / G
    w = -r / RADIUS
    indices = np.searchsorted(WEB.knots[1:-1], long)
    data = np.zeros((len(x), 3))
    for j in np.unique(indices):
        selected = indices == j
        data[selected] = motion(WEB, j, long[selected], w[selected], d[selected])
    return data


def jump(x, y, d, front):
    if front:
        s, _, v = invert(x, y)
        return move(s - d[:, None] * LOWER, v) - move(s, v)
    return web(x, y, d) - d[:, None] * LOWER


def current(member, i, long, w, d, *, affine=None, broken=False):
    x, y = member.horizontal(long, w)
    s, a, v = invert(x, y)
    if affine is None:
        current_beam = move(s, np.clip(v, 0.0, np.nextafter(16 * STEP, 0.0)))
        top = s + (1 - weight(s, v)) * (current_beam - s) + pg(a, np.maximum(v - STEP, 0.0))
        inner = motion(member, i, long, w, d, broken=broken)
    else:
        top = s @ affine.T + SHIFT
        inner = np.zeros_like(top)
    if not member.mid:
        anchor = E if affine is None else affine
        return top - d[:, None] * anchor[:, 2] + inner
    left, right = member.bounds(w)

    def side(u, front):
        if affine is not None:
            return -d[:, None] * affine[:, 2]
        return jump(u, y, d, front)

    if member.part == 0:
        offset = side(right, True)
    elif member.part == 2:
        offset = side(left, False)
    else:
        ratio = ((long - left) / (right - left))[:, None]
        offset = (1 - ratio) * side(left, True) + ratio * side(right, False)
    return top + offset + inner


def inspect():
    w, d = np.meshgrid(np.linspace(-1, 1, 7), np.linspace(0.0, D, 5))
    w, d = w.ravel(), d.ravel()
    residuals = []
    dropped = []
    edges = []
    upper = []
    rigid = []
    lost = []
    for member in [WEB, *RIBS]:
        left, right = member.bounds(w)
        for i in range(member.count):
            long = np.full_like(w, (member.knots[i] + member.knots[i + 1]) / 2)
            x, y = member.horizontal(long, w)
            s, a, v = invert(x, y)
            skin = move(s, v, matrix)
            skin += weight(s, v) * (s - skin) + pg(a, np.maximum(v - STEP, 0.0))
            upper.append(error(current(member, i, long, w, d * 0), skin))
            for test in (ROT, AFFINE):
                rigid.append(
                    error(
                        current(member, i, long, w, d, affine=test),
                        (s - d[:, None] * LOWER) @ test.T + SHIFT,
                    )
                )
            if i:
                seam = np.full_like(w, member.knots[i])
                prev = current(member, i - 1, seam, w, d)
                residuals.append(error(prev, current(member, i, seam, w, d)))
                dropped.append(error(prev, current(member, i, seam, w, d, broken=True)))
        for i, long in ((0, left), (member.count - 1, right)):
            at_left = long is left
            if (
                (not member.mid and not at_left)
                or (member.mid and member.part == 0 and at_left)
                or (member.part == 2 and not at_left)
            ):
                continue
            x, y = member.horizontal(long, w)
            s, a, v = invert(x, y)
            p = s - d[:, None] * LOWER
            if not member.mid:
                target = p
            elif member.part == 0 or (member.part == 1 and at_left):
                target = move(p, v, matrix)
            else:
                target = (
                    move(s, v, matrix)
                    + pg(a, np.maximum(v - STEP, 0.0))
                    + web(x, y, d)
                    - d[:, None] * LOWER
                )
            actual = current(member, i, long, w, d)
            edges.append(error(actual, target))
            if member.mid:
                lost.append(error(actual, current(member, i, long, w, d * 0) - d[:, None] * LOWER))
    assert len(residuals) == 29 and len(edges) == 13
    return {
        "seams": max(residuals),
        "upper": max(upper),
        "root": edges[0],
        "rib_edges": max(edges[1:]),
        "affine": max(rigid),
        "broken_seams": min(dropped),
        "omitted_jump": min(lost),
        "passed": bool(max(residuals + edges + upper + rigid) <= 1e-12 < min(dropped + lost)),
    }


if __name__ == "__main__":
    result = inspect()
    print(json.dumps(result, indent=2))
    raise SystemExit(not result["passed"])
