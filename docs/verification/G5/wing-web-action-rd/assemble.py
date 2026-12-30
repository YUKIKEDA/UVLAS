"""Assemble all 20,118 web and rib components before projection."""

import json

import numpy as np
from direct_field import reference
from domain import quadrature
from edge import invert
from mapped import RIBS, WEB, mapped, numbering
from points import STEPS, extrapolate

MU = 70.0e9 / 2.66
LAMBDA = 2 * MU * 0.33 / 0.34
IDENTITY = np.eye(3)


def state():
    k = np.arange(1, 20119).reshape(-1, 3)
    on_web = k <= 3 * (numbering()[WEB].max() + 1)
    direction = 1.0e-4 * np.cos(k)
    return np.column_stack([1.0e-9 * np.sin(k), on_web * direction, (~on_web) * direction])


def law(strain):
    return 2 * MU * strain + LAMBDA * np.trace(strain, axis1=1, axis2=2)[:, None, None] * IDENTITY


def response(fields, dm):
    f = IDENTITY + fields[:, 1:, :3].transpose(0, 2, 1)
    stress = law((f.transpose(0, 2, 1) @ f - IDENTITY) / 2)
    terms = [f @ stress]
    for j in (3, 6):
        delta = fields[:, 1:, j : j + 3].transpose(0, 2, 1)
        b = f.transpose(0, 2, 1) @ delta
        terms.append(delta @ stress + f @ law((b + b.transpose(0, 2, 1)) / 2))
    return np.concatenate(terms, axis=1).transpose(0, 2, 1) * (dm / 2700)[:, None, None], np.min(
        np.linalg.det(f)
    )


def compare(data, dm):
    f = IDENTITY + data[:, 1:, :3].transpose(0, 2, 1)
    v = data[:, :, 3:6]
    u = data[:, :, 6:]
    totals = []
    for field in (v, u, v + u):
        powers = {}
        for k in STEPS:
            image = f + k * 0.0005 * field[:, 1:].transpose(0, 2, 1)
            strain = (np.einsum("nji,njk->nik", image, image) - IDENTITY) * 0.5
            density = (
                MU * np.sum(strain**2, axis=(1, 2))
                + 0.5 * LAMBDA * np.trace(strain, axis1=1, axis2=2) ** 2
            )
            powers[k] = dm @ density / 2700
        totals.append([dm @ np.sum(field[:, 0] ** 2, axis=1), *extrapolate(powers)])
    return np.array(totals)


def project(q, out):
    a = out.reshape(len(q), 5, 3).transpose(0, 2, 1).reshape(-1, 5)
    tests = q[:, 3:].reshape(len(q), 2, 3).transpose(0, 2, 1).reshape(-1, 2)
    v = tests.T @ a
    return np.array(
        [
            [axis @ v[:, 3:] @ axis, axis @ v[:, 0], axis @ v[:, 1:3] @ axis]
            for axis in np.array([[1, 0], [0, 1], [1, 1]])
        ]
    )


def run():
    q = state()
    out = np.zeros((6706, 15))
    missing = np.zeros_like(out)
    expected = np.zeros((3, 3))
    touched = np.zeros(len(q), dtype=bool)
    minimum = []
    for m in [WEB, *RIBS]:
        for i in range(m.count):
            grid = quadrature(m, i)
            low = np.inf
            for start in range(0, grid.shape[1], 2048):
                _, _, w, long, d, dm = grid[:, start : start + 2048]
                basis = mapped(m, i, long, w, d)
                fields = sum(phi @ q[idx] for idx, phi in basis)
                force, det = response(fields, dm)
                low = min(low, det)
                velocity = fields[:, 0, 3:] * dm[:, None]
                for j, (idx, phi) in enumerate(basis):
                    touched[idx] = True
                    action = phi[:, 1:].reshape(-1, 224).T @ force.reshape(-1, 9)
                    out[idx, :9] += action
                    out[idx, 9:] += phi[:, 0].T @ velocity
                    if j:
                        missing[idx, :9] += action
                        missing[idx, 9:] += phi[:, 0].T @ velocity
                xyz = invert(*m.horizontal(long, w))[0]
                xyz[:, 2] -= d
                expected += compare(reference(m, i, xyz, q), dm)
            minimum.append(low)
    actual = project(q, out)
    scale = 1e-9 + 1e-5 * abs(expected)
    error = abs(actual - expected) / scale
    removed = abs(actual[:2].sum(axis=0) - expected[2]) / scale[2]
    drop = abs(project(q, out - missing) - expected) / scale
    return {
        "components": int(touched.sum() * 3),
        "minimum": minimum,
        "projected": actual,
        "reference": expected,
        "ratio": error,
        "omitted_cross": removed[[0, 2]],
        "omitted_return": drop,
        "verified": bool(touched.all() and min(minimum) > 0 and error.max() <= 1),
        "detected": bool(min(removed[[0, 2]]) > 1 and np.min(drop[0]) > 1),
    }


if __name__ == "__main__":
    result = run()
    print(json.dumps(result, indent=2, allow_nan=False, default=lambda a: a.tolist()))
    raise SystemExit(not result["verified"] or not result["detected"])
