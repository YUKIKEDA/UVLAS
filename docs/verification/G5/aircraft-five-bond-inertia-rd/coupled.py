"""Transfer a prescribed beam motion, PG and auxiliary fields to the second skin."""

import hashlib
import json
import sys
from pathlib import Path
from unittest.mock import patch

import action
import blend
import cells
import mass
import mesh
import numpy as np
import pullback
import reference
from assemble import spaces
from geometry import HALF, LENGTH, NODES, SCALE, B, K, mv, normal, tr
from motion import closed
from points import extrapolate
from prepare import scatter, states


def case(root):
    raw = (root / "box.json").read_bytes()
    assert (
        hashlib.sha256(raw).hexdigest()
        == "b0554e476927e3f5c1faefe5039a0e3860bbb907c55de01a5f421d1082860136"
    )
    assert (
        hashlib.sha256((root / "box.si").read_bytes()).hexdigest()
        == "abab71d98c8626bf16cbd20055dd117538d7d93537447623340d70ad6fcc34a5"
    )
    model = json.loads(raw)["model"]
    beams = sorted(model["beams"], key=lambda x: int(x["id"]))
    chain = [b["nodes"][0] for b in beams] + [beams[-1]["nodes"][1]]
    gap = max(
        np.max(abs(NODES[:, :3, 3] - [n["origin"] for n in chain])),
        np.max(abs(NODES[:, :3, :3] - [n["rotation"] for n in chain])),
        np.max(abs(LENGTH - [b["coordinate"]["length"] for b in beams])),
    )
    assert gap < 1e-12
    assert model["materials"][0]["density"] == 1600
    return gap


def projected(t, row, p, s):
    y = 0.075 * (row + t)
    c = 0.4 - y / 6
    a = (p * c + s * (0.4 - row * 0.075 / 6)) / 5
    n = normal(a, y)
    return (c / 4 - a + HALF * (n[:, 0] - B * n[:, 1])) / SCALE


def stations(row):
    return np.unique(
        np.concatenate(
            [
                cells.times(a, b)
                for p in range(5)
                for i in range(4)
                for j in range(4)
                for a, b in cells.strips(row, p, i, j)
            ]
        )
    )


def field(g, p, i, j, terms):
    y = 0.075 * (g.row + g.t)
    a = g.p[:, 0] + HALF * g.n[:, 0] - K * y
    u = 8 * (5 * a - p * (0.4 - y / 6)) / (0.4 - g.row * 0.075 / 6) - 2 * i - 1
    v = 8 * g.t - 2 * j - 1
    assert max(abs(u).max(), abs(v).max()) < 1
    base = u[:, None] ** (terms // 32 % 32) * v[:, None] ** (terms % 32)
    component = terms // 1024 % 3
    base[:, component == 1] *= g.n[:, 2, None] ** 3
    depth = np.array([[1.0, 0, 0], [-0.5, 1, 0], [0.25, -1, 1]])[component]
    return 0.001 * base[:, None, :] * depth.T


def beam_velocity(g, m, paths):
    row = g.row[0]
    points = g.p[:, None] + 0.001 * m.d[:, None] * g.n[:, None]
    base, _ = closed(g, np.zeros(3))
    local = mv(tr(base[:, :3, :3])[:, None], points - base[:, None, :3, 3])
    weight = 0 if row else blend.independent(g, m)[0]
    moved = {}
    for k, (_, _, x, rot) in paths.items():
        pose = x[row, g.station, None] + mv(rot[row, g.station, None], local)
        moved[k] = pose + weight * (points - pose)
    return extrapolate(moved)[0]


def sample(g, mode, velocities, series, paths):
    m = pullback.material(g)
    num = 6 if not g.row[0] else 12
    dx = pullback.linearize(g, series)[1][-num:, :, :3, :3]
    raw = np.einsum("knij,k->nji", dx, velocities).reshape(-1, 3, 3)
    if not g.row[0]:
        dx *= 1 - blend.gradient(g)[0][None, :, None, None]
    mode[:, :, :, 0] = np.einsum("knij,k->nji", dx, velocities)
    values = np.einsum("dj,njca->ndca", m.basis, mode)
    dm = 1600 * m.vol
    f = np.einsum("nd,ndca,dj->njca", dm, values, m.basis)
    result = np.einsum("knij,njia->ka", dx, f)
    values[:, :, :, 0] = beam_velocity(g, m, paths)
    direct = np.einsum("nd,ndca,ndcb->ab", dm, values, values)
    omitted = 0.0
    if not g.row[0]:
        omitted = (
            np.sum(dm[:, :, None] * np.einsum("dj,njc->ndc", m.basis, raw) ** 2) - direct[0, 0]
        )
    return f, result, direct, omitted, dm.sum(), dm.size


def action_test(strip, common, whole, retain, order):
    q = action.states()
    chain = mass.frames(1)
    left, log = pullback.element.interpolate(chain)
    nodes = q[:37728].reshape(12576, 3, 4)
    x = states()[:, 3:]
    first = np.load(retain / f"first{order}.npy")
    fixed = mesh.SKIN[1:5, :7, 0].ravel()
    nodes[fixed] = 0
    nodes[fixed, :, 1] = first[1595:] @ x[:1169]
    free = np.setdiff1d(mesh.SKIN[mesh.SKIN >= 0], np.r_[fixed, mesh.MISSING])
    assert len(free) == 12500
    forces = np.zeros((12576, 3, 3))
    projected_pg = np.zeros((8009, 3, 3))
    direct = np.zeros((3, 3))
    omitted = kg = 0.0
    points = 0
    with np.load(whole / "early" / f"projection{order}.npz") as src:
        shared = src["keep"][456:1210]
    for row in range(16):
        ts = stations(row)
        paths = reference.paths(chain, q, ts)
        initial = left[:, :, row : row + 1]
        twist = log[:, :, row : row + 1]
        pose = pullback.element.pose(initial, twist, ts)
        series = tuple(
            np.broadcast_to(y, (*y.shape[:2], 16, *y.shape[3:]))
            for y in (pose, pullback.product(pose, twist[:, :, :, None]))
        )
        coeff = scatter(x, row, common, whole, retain, order=order)
        force = np.zeros((1595, 9))
        pos = 0
        for p in range(5):
            with np.load(strip / f"coupled-{5 * row + p}.npz") as data:
                keys, local = data["keys"], data["q"]
            block = slice(pos, pos + local.shape[1])
            pos += local.shape[1]
            polynomial = local @ coeff[block]
            y = np.zeros((len(keys), 9))
            for i, j, g in cells.regions(row, p, ts):
                ids, aux = cells.auxiliary(g)
                a = aux[:, :3]
                take = keys // 3072 == (4 * i + j)
                phi = field(g, p, i, j, keys[take])
                mode = (a @ nodes[ids, :, :3].reshape(-1, 9)).reshape(-1, 3, 3, 3)
                mode[:, :, :, 1] += phi @ polynomial[take]
                beam = slice(max(0, row - 1) * 2, (row + 1) * 2)
                f, r, d, b, w, n = sample(g, mode, nodes[beam, :, 0].ravel(), series, paths)
                forces[beam] += r.reshape(-1, 3, 3)
                forces[ids] += (a.reshape(-1, len(ids)).T @ f.reshape(-1, 9)).reshape(-1, 3, 3)
                y[take] += phi.reshape(-1, take.sum()).T @ f.reshape(-1, 9)
                direct += d
                omitted += b
                kg += w
                points += n
            force[block] = local.T @ y
        assert pos == 1595
        z = projected_pg.reshape(-1, 9)
        if not row:
            z[:1169] += first[:1595].T @ force + first[1595:].T @ forces[fixed].reshape(28, 9)
        else:
            core, bound = spaces(common, "coupled", row, order)
            start = 1169 + 456 * (row - 1)
            z[start : start + 456] = core.T @ force
            z[:1169] += shared.T @ (bound.T @ force)
    matrix = np.stack(
        [
            nodes[:32, :, 0].ravel() @ forces[:32].reshape(-1, 3),
            x.ravel() @ projected_pg.reshape(-1, 3),
            nodes[free, :, 2].ravel() @ forces[free].reshape(-1, 3),
        ]
    )
    tolerance = 1e-9 + 1e-5 * abs(direct)
    error = np.max(abs(matrix - direct) / tolerance)
    drop = np.max(abs(direct - np.diag(np.diag(direct))) / tolerance)
    root = abs(omitted) / tolerance[0, 0]
    passed = error <= 1 and min(drop, root) > 1 and abs(kg / mass.REFERENCE - 1) <= 1e-8
    return {
        "points": points,
        "kg": kg,
        "assembled": matrix.tolist(),
        "direct": direct.tolist(),
        "error": error,
        "no_cross": drop,
        "no_root": root,
        "pass": bool(passed),
    }


if __name__ == "__main__":
    root, strip, common, whole, retain = map(Path, sys.argv[1:6])
    order = int(sys.argv[6])
    with patch.object(cells, "projected", projected):
        data = {
            "pose_error": case(root),
            "order": order,
            **action_test(strip, common, whole, retain, order),
        }
    print(json.dumps(data, indent=2, allow_nan=False))
    if not data["pass"]:
        raise SystemExit(1)
