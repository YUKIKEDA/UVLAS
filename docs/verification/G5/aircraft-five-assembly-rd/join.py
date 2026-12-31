"""Transfer the bonded verticals to the reduced coordinates of the second wing."""

import json
import os
from functools import lru_cache
from pathlib import Path
from unittest.mock import patch

import cells
import direct_field
import mapped
import numpy as np
import upper
from assemble import spaces
from capture import cubic, paths
from domain import HALF, Member, quadrature, rib_limits
from edge import invert
from geometry import SCALE, B, generators, initialize, mv, tr
from motion import closed
from points import STEPS, extrapolate
from prepare import scatter
from tensor import slots

FIELD = cubic()
STRIP, COMMON, WHOLE, RETAIN = paths()


def members():
    yield mapped.WEB
    for mid, n in ((0.3, 8), (0.6, 7), (0.9, 6)):
        b = rib_limits(mid + HALF * np.array([-1.0, 1.0]), mid)
        cuts = np.linspace(b[0][0], b[-1][0], n + 1)[1:-1]
        for k in range(3):
            low, high = b[2 * k : 2 * k + 2]
            yield Member(
                mid, k, (min(low), *(x for x in cuts if max(low) < x < min(high)), max(high))
            )


@lru_cache(maxsize=6)
def local(row, p):
    with np.load(STRIP / f"coupled-{5 * row + p}.npz") as src:
        return src["keys"], src["q"]


class Skin:
    def __init__(self, data):
        self.nodes = data["nodes"]
        self.free = data["free"]
        self.fixed = data["fixed"]
        self.f = np.zeros_like(self.nodes)
        self.vol = np.zeros((16, 1595, 3))
        self.coeff = [scatter(data["x"], i, COMMON, WHOLE, RETAIN, order=0) for i in range(16)]

    def reduce(self):
        first = np.load(RETAIN / "first0.npy")
        f = np.zeros((8009, 3))
        f[:1169] = first[:1595].T @ self.vol[0] + first[1595:].T @ self.f[self.fixed]
        with np.load(WHOLE / "early/projection0.npz") as src:
            shared = src["keep"][456:1210]
        for i in range(1, 16):
            core, bound = spaces(COMMON, "coupled", i, 0)
            pos = 1169 + 456 * (i - 1)
            f[pos : pos + 456] = core.T @ self.vol[i]
            f[:1169] += shared.T @ (bound.T @ self.vol[i])
        return np.concatenate([self.f[:32].ravel(), f.ravel(), self.f[self.free].ravel()])

    def surface(self, x, y, *, arm=False):
        s, a, v = invert(x, y)
        row = (v / 0.075).astype(int)
        t = v / 0.075 - row
        width = (0.1 + B * y - x) / SCALE
        c = 0.4 - v / 6
        p = (5 * a / c).astype(int)
        i = (4 * (5 * a - p * c) / (0.4 - row * 0.0125)).astype(int)
        j = (4 * t).astype(int)
        col = np.sum(width >= cells.transverse(t, row)[0], axis=0) - 1
        keys = np.column_stack([row] if arm else [row, p, i, j, col])
        values = np.zeros((len(x), 3))
        direct = np.zeros_like(values)
        loads = []
        for key in np.unique(keys, axis=0):
            ids = np.where(np.all(keys == key, axis=1))[0]
            r = key[0]
            g = initialize(row[ids], t[ids], width[ids])
            assert np.max(abs(g.p - s[ids])) < 1e-12
            g.station = np.arange(len(ids))
            base, _ = closed(g, np.zeros(3))
            inv = tr(base[:, :3, :3])
            spin = generators(np.zeros(3), 1)[r]
            if arm:
                g.arm = -inv[:, :, 2]
                g.at = -g.arm @ spin[:3, :3].T
            else:
                g.arm = mv(inv, g.p - base[:, :3, 3])
                g.at = mv(inv, g.pt) - g.arm @ spin[:3, :3].T - spin[:3, 3]
                g.aw = mv(inv, g.pw)
                g.inv = np.linalg.inv(np.stack([g.pt[:, :2], g.pw[:, :2]], axis=1))
                _, panel, h, k, b = key
                cuts, speed = cells.transverse(g.t, r)
                g.span = cuts[b + 1] - cuts[b]
                g.v = (g.w - cuts[b]) / g.span
                g.speed = speed[b] + g.v * (speed[b + 1] - speed[b])
                g.u = 2 * g.t - k // 2
                g.sector = (2 * r + k // 2, b)
                n, basis = cells.auxiliary(g)
                labels, coeff = local(r, panel)
                take = labels // 3072 == 4 * h + k
                phi = FIELD(g, panel, h, k, labels[take])[:, 0] @ coeff[take]
                start = max(0, 325 * panel - 30)
                block = slice(start, start + coeff.shape[1])
                values[ids] = basis[:, 0] @ self.nodes[n] + phi @ self.coeff[r][block]
                direct[ids] = values[ids]
                loads.append((ids, n, basis[:, 0], r, block, phi))
            dofs = slice(max(0, 6 * (r - 1)), 6 * (r + 1))
            delta = self.nodes.ravel()[dofs]
            jac = upper.analytic(g, arm)[1][-len(delta) :, :, 0]
            values[ids] += np.einsum("j,jni->ni", delta, jac)
            motions = upper.paths(g, delta, arm)[:, 0]
            direct[ids] += extrapolate({k: motions[..., idx] for idx, k in enumerate(STEPS)})[0]
            loads.append((ids, dofs, jac))

        def apply(f):
            for entry in loads:
                if len(entry) == 3:
                    ids, dofs, jac = entry
                    self.f.ravel()[dofs] += np.einsum("jni,ni->j", jac, f[ids])
                else:
                    ids, n, basis, r, block, phi = entry
                    self.f[n] += basis.T @ f[ids]
                    self.vol[r, block] += phi.T @ f[ids]

        return values, direct, apply


def panel(m, i, skin, z, inner):
    grid = quadrature(m, i)
    xy, back = np.unique(
        np.column_stack(m.horizontal(grid[3], grid[2])), axis=0, return_inverse=True
    )
    x, y = xy.T
    top, actual, collect = skin.surface(x, y)
    loads = np.zeros_like(top)
    front = m.mid and m.part < 2
    if front:
        xb = 0.1 + B * y + (2 * m.part - 1) * 0.002 * SCALE
        arm, raw, transfer = skin.surface(xb, y, arm=True)
        side = np.zeros_like(arm)
    direct = 0.0
    for start in range(0, len(back), 2048):
        sl = slice(start, start + 2048)
        _, _, w, long, d, dm = grid[:, sl]
        idx = back[sl]
        basis = mapped.mapped(m, i, long, w, d)
        velocity = top[idx] + sum(phi[:, 0] @ z[ids] for ids, phi in basis)
        xyz = invert(x[idx], y[idx])[0]
        xyz[:, 2] -= d
        trial = actual[idx] + direct_field.sample(m, i, xyz, z)
        if front:
            factor = upper.offset(m, x[idx], y[idx], d)[:, 0, 0, None]
            velocity += factor * arm[idx]
            a, b = m.bounds(w)
            depth = invert(x[idx], y[idx])[0][:, 2] - xyz[:, 2]
            trial += (depth * ((b - long) / (b - a) if m.part else 1.0))[:, None] * raw[idx]
        f = dm[:, None] * velocity
        for ids, phi in basis:
            inner[ids] += phi[:, 0].T @ f
        np.add.at(loads, idx, f)
        if front:
            np.add.at(side, idx, factor * f)
        direct += dm @ np.sum(trial**2, axis=1)
    collect(loads)
    if front:
        transfer(side)
    return grid[5].sum(), direct


def run(folder):
    with np.load(folder / "fields.npz") as data:
        skin = Skin(data)
        u, v, spar = data["u"], data["v"], data["spar"]
    table = {}
    count = 0
    for m in members():
        table[m] = slots(m.count) + count
        count = table[m].max() + 1
    assert count == 7476
    z = 1e-4 * np.cos(np.arange(1, 3 * count + 1).reshape(-1, 3))
    inner = np.zeros_like(z)
    with (
        patch.object(mapped, "numbering", lambda: table),
        patch.object(direct_field, "numbering", lambda: table),
    ):
        pieces = [panel(m, i, skin, z, inner) for m in table for i in range(m.count)]
    kg, direct = np.sum(pieces, axis=0)
    src = json.loads((folder / "fields.json").read_text())
    ref = np.array([np.sum(src["skin"]["direct"]), src["beam"]["direct"][3], direct])
    ext = skin.reduce()
    parts = np.array([u @ v, u[:96] @ spar, u @ ext + z.ravel() @ inner.ravel()])
    force = v + ext
    force[:96] += spar
    total = np.r_[u, z.ravel()] @ np.r_[force, inner.ravel()]
    ratio = abs(parts - ref) / (1e-9 + 1e-5 * abs(ref))
    scale = 1e-9 + 1e-5 * abs(ref.sum())
    gap = abs(total - ref.sum()) / scale
    missing = abs(total - parts[1:] - ref.sum()) / scale
    passed = (
        len(pieces) == 44
        and abs(kg / 0.10494637345693472 - 1) <= 1e-8
        and max(gap, *ratio) <= 1
        and min(missing) > 1
    )
    return {
        "count": int(len(u) + z.size),
        "panels": len(pieces),
        "kg": kg + src["skin"]["kg"] + src["beam"]["mass"],
        "vertical_mass": kg,
        "actual": parts,
        "reference": ref,
        "ratio": ratio,
        "total": total,
        "total_ratio": gap,
        "missing": missing,
        "passed": bool(passed),
    }


if __name__ == "__main__":
    result = run(Path(os.environ["ASSEMBLY"]))
    print(json.dumps(result, indent=2, allow_nan=False, default=lambda a: a.tolist()))
    raise SystemExit(not result["passed"])
