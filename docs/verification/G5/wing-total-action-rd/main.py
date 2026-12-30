"""Gather vertical, skin and beam actions before evaluating virtual work."""

import json
import sys
from pathlib import Path

import numpy as np
from assemble import LAMBDA, MU, response, state
from direct_field import reference
from domain import HALF, quadrature
from mapped import RIBS, WEB, mapped
from points import STEPS, extrapolate
from upper import SCALE, B, invert, offset, surface, transform


def independent(master, inner, dm):
    totals = []
    minimum = np.inf
    for top, core in ((1, 0), (0, 1), (1, 1)):
        energy = {}
        points = {}
        for j, k in enumerate(STEPS):
            motion = (
                master[..., j if top else 3] + inner[..., :3] + (0.0005 * k * core) * inner[..., 3:]
            )
            points[k] = motion[:, 0]
            f = np.eye(3) + motion[:, 1:].transpose(0, 2, 1)
            minimum = min(minimum, np.linalg.det(f).min())
            strain = (np.einsum("nji,njk->nik", f, f) - np.eye(3)) * 0.5
            density = (
                MU * np.sum(strain**2, axis=(1, 2))
                + 0.5 * LAMBDA * np.trace(strain, axis1=1, axis2=2) ** 2
            )
            energy[k] = dm @ density / 2700
        v = extrapolate(points)[0]
        totals.append([dm @ np.sum(v**2, axis=1), *extrapolate(energy)])
    return np.array(totals), minimum


def arm_reference(m, xyz, section):
    # Evaluate the side displacement itself before taking its spatial derivatives.
    def value(r):
        x, y, z = r.T
        depth = invert(x, y)[0][:, 2] - z
        if m.part == 1:
            left, right = m.bounds((y - m.mid) / HALF)
            depth = depth * (right - x) / (right - left)
        return depth[:, None, None] * (
            section[:, 0] + (y - xyz[:, 1])[:, None, None] * section[:, 1]
        )

    step = 1e-20
    return np.stack(
        [value(xyz), *(value(xyz + axis * step * 1j).imag / step for axis in np.eye(3))], axis=1
    )


def panel(m, i, work, q, z, *, external, internal):
    grid = quadrature(m, i)
    xy, back = np.unique(
        np.column_stack(m.horizontal(grid[3], grid[2])), axis=0, return_inverse=True
    )
    x, y = xy.T
    top, ref, scatter = surface(x, y, q, work)
    load = np.zeros((*top.shape[:-1], 5))
    front = m.mid and m.part < 2
    if front:
        xb = 0.1 + B * y + (2 * m.part - 1) * 0.002 * SCALE
        arm, ref_arm, transfer = surface(xb, y, q, work, arm=True)
        side = np.zeros((*arm.shape[:-1], 5))
    expected = np.zeros((3, 3))
    minimum = np.inf
    for start in range(0, len(back), 2048):
        sl = slice(start, start + 2048)
        _, _, w, long, d, dm = grid[:, sl]
        idx = back[sl]
        basis = mapped(m, i, long, w, d)
        inner = sum(phi @ z[ids] for ids, phi in basis)
        fields = np.zeros((len(d), 4, 3, 3))
        fields[..., 0] = inner[..., :3]
        fields[..., 2] = inner[..., 3:]
        fields[:, :3, :, :2] += top[idx]
        direct = np.zeros((len(d), 4, 3, len(STEPS)))
        direct[:, :3] = ref[idx]
        xyz = invert(x[idx], y[idx])[0]
        xyz[:, 2] -= d
        if front:
            lmap = offset(m, x[idx], y[idx], d)
            fields[..., :2] += np.einsum("nij,njkl->nikl", lmap, arm[idx])
            direct += arm_reference(m, xyz, ref_arm[idx])
        force, det = response(fields.transpose(0, 1, 3, 2).reshape(len(d), 4, 9), dm)
        loads = np.zeros((len(d), 4, 3, 5))
        loads[:, 1:, :, :3] = force.reshape(-1, 3, 3, 3).transpose(0, 1, 3, 2)
        loads[:, 0, :, 3:] = fields[:, 0, :, 1:] * dm[:, None, None]
        for ids, phi in basis:
            internal[ids] += phi.reshape(-1, 224).T @ loads.reshape(-1, 15)
        np.add.at(load, idx, loads[:, :3])
        if front:
            np.add.at(side, idx, np.einsum("nij,nikl->njkl", lmap, loads))
        trial, low = independent(direct, reference(m, i, xyz, z), dm)
        minimum = min(minimum, low, det)
        expected += trial
    geom = scatter(load, external)
    if front:
        geom += transfer(side, external)
    return expected, geom, minimum, grid[5].sum()


def project(u, vectors):
    work = u.T @ vectors
    return np.array(
        [
            [a @ work[:, 3:] @ a, a @ work[:, 0], a @ work[:, 1:3] @ a]
            for a in np.array([[1, 0], [0, 1], [1, 1]])
        ]
    )


def compare(actual, expected):
    ratio = abs(actual - expected) / (1e-9 + 1e-5 * abs(expected))
    return {"projected": actual, "reference": expected, "ratio": ratio}


def run(work, out):
    q, reduce = transform(out)
    base = state()
    z = np.column_stack([base[:, :3], base[:, 3:6] + base[:, 6:]])
    internal = np.zeros((6706, 15))
    external = np.zeros((50940, 5))
    expected = np.zeros((3, 3))
    minimum = []
    second = kg = 0.0
    for m in [WEB, *RIBS]:
        for i in range(m.count):
            trial, geom, det, mass = panel(m, i, work, q, z, external=external, internal=internal)
            expected += trial
            second += geom
            kg += mass
            minimum.append(det)
    with np.load(out / "main.npz") as data:
        u = np.zeros((70809, 2))
        u[:50691, 0] = data["u"]
        u[50691:, 1] = z[:, 3:].ravel()
        vectors = np.vstack([reduce(external), internal.reshape(-1, 5)])
        vertical = project(u, vectors)
        part = compare(vertical, expected)
        scale = 1e-9 + 1e-5 * abs(expected)
        missing = abs(project(u[50691:], vectors[50691:])[0] - expected[0]) / scale[0]
        cross = abs(vertical[:2].sum(axis=0) - expected[2]) / scale[2]
        absent = abs(vertical[0, 2] - second - expected[0, 2]) / scale[0, 2]
        vectors[:50691, [0, 1, 3]] += data["vectors"]
        only = np.zeros_like(vectors)
        only[:50691, [0, 1, 3]] = data["vectors"]
        kg += float(data["kg"])
    previous = json.loads(Path("../wing-root-beam-rd/result.json").read_text())["reference"]
    target = expected.copy()
    target[[0, 2]] += [np.sum(previous[k]) for k in ("mass", "internal", "tangent")]
    full = compare(project(u, vectors), target)
    omitted = abs(target[2] - project(u, only)[2]) / (1e-9 + 1e-5 * abs(target[2]))
    return {
        "count": len(u),
        "panels": len(minimum),
        "kg": kg,
        "minimum": min(minimum),
        "vertical": part,
        "combined": full,
        "second": second,
        "missing": missing,
        "cross": cross[[0, 2]],
        "absent_second": absent,
        "omitted": omitted,
        "detected": bool(min(missing.min(), cross[0], cross[2], absent, omitted.min()) > 1),
        "verified": bool(
            len(minimum) == 39
            and min(minimum) > 0
            and abs(kg / 1.0223259527509772 - 1) <= 1e-8
            and max(full["ratio"].max(), part["ratio"].max()) <= 1
        ),
    }


if __name__ == "__main__":
    result = run(*map(Path, sys.argv[1:]))
    print(json.dumps(result, indent=2, allow_nan=False, default=lambda a: a.tolist()))
    raise SystemExit(not result["verified"] or not result["detected"])
