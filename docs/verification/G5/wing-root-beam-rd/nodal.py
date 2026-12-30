"""Gather both ends, then compare all active components to finite SE(3) motions."""

import io
import json
import subprocess
import sys
from pathlib import Path

import action
import mass
import numpy as np
from check import case, reference, relative
from nodes import jacobian
from numpy.polynomial.legendre import leggauss
from points import STEPS, extrapolate
from scipy.spatial.transform import Rotation

SCALE = np.array([0.075] * 3 + [1.0] * 3)


def evaluate(executable, ref, chain, length, section, *, v, a):
    t, w = leggauss(8)
    rows = [
        [
            *section["sides"],
            section["density"],
            section["young"],
            section["poisson"],
            *section["effective_shear"],
        ],
        (1 + t) / 2,
        w / 2,
    ]
    for i, arc in enumerate(length):
        rows.append([arc])
        for nodes in [ref, chain]:
            for frame in nodes[i : i + 2]:
                rows.append(frame[:3, 3])
                rows.append(Rotation.from_matrix(frame[:3, :3]).as_rotvec())
        rows.extend([v[i : i + 2].ravel(), a[i : i + 2].ravel()])
    raw = "\n".join(" ".join(map(str, row)) for row in rows) + "\n"
    data = subprocess.run([executable], input=raw, text=True, capture_output=True, check=True)
    values = np.loadtxt(io.StringIO(data.stdout))
    if values.shape != (16, 63) or not np.isfinite(values).all():
        raise ValueError("beam output")
    totals = values[:, :3].sum(axis=0)
    ends = values[:, 3:].reshape(16, 2, 6, 5) * SCALE[None, None, :, None]
    right = ends[:, 1].copy()
    both = right.copy()
    both[:-1] += ends[1:, 0]
    return totals, both.reshape(96, 5), right.reshape(96, 5)


def columns(ref, chain, length, s, *, v, a):
    b, h = s["sides"]
    e = s["young"]
    g = e / (2 * (1 + s["poisson"]))
    y, z = s["effective_shear"]
    k = np.array([e * b * h, g * y, g * z, g * s["torsion"], e * b * h**3 / 12, e * h * b**3 / 12])
    t, w = leggauss(10)
    dm = length[:, None, None] * w[None, :, None] * s["density"] * b * h / 8
    arm = np.array([[0, i * b, j * h] for i in (-1, 1) for j in (-1, 1)]) / (2 * np.sqrt(3))
    u0, w0 = relative(ref[:, :3, 3], ref[:, :3, :3])

    def sample(change):
        nodes = chain[:, :3, 3] + change[:, :3]
        r = chain[:, :3, :3] @ Rotation.from_rotvec(change[:, 3:]).as_matrix()
        u, spin = relative(nodes, r)
        eps = np.hstack([u - u0, spin - w0]) / length[:, None]
        energy = np.sum(length * (eps**2 @ k)) / 2
        tau = (1 + t[None, :, None]) / 2
        theta = spin[:, None] * tau
        local = Rotation.from_rotvec(theta.reshape(-1, 3)).as_matrix().reshape(16, 10, 3, 3)
        center = (
            nodes[:-1, None]
            + (r[:-1, None] @ jacobian(theta) @ (tau * u[:, None])[:, :, :, None])[:, :, :, 0]
        )
        return energy, center[:, :, None] + arm @ (r[:-1, None] @ local).transpose(0, 1, 3, 2)

    def motion(path):
        return {j: sample(j * 0.0005 * path) for j in STEPS}

    curved = motion(v)
    velocity, bias = extrapolate({j: x[1] for j, x in curved.items()})
    change, _ = extrapolate({j: x[1] for j, x in motion(a).items()})

    def curvature(path):
        return extrapolate({j: x[0] for j, x in motion(path).items()})[1]

    def component(unit):
        raw = motion(unit)
        virtual = extrapolate({j: x[1] for j, x in raw.items()})[0]

        def dot(delta):
            return np.sum(dm * np.sum(virtual * delta, axis=-1))

        gradient = extrapolate({j: x[0] for j, x in raw.items()})[0]
        tangent = (curvature(v + unit) - curvature(v - unit)) / 4
        return [gradient, tangent, dot(velocity), dot(change), dot(bias)]

    tests = np.zeros((96, 17, 6))
    tests[:, 1:] = np.eye(96).reshape(96, 16, 6) * SCALE
    return np.array([component(test) for test in tests])


def assess(root, exe):
    ref, length, section, delta = case(root)
    args = (ref, mass.frames(1), length, section)
    v = np.zeros((17, 6))
    a = np.zeros_like(v)
    v[1:] = action.states()[:96, 0].reshape(16, 6) * SCALE
    a[1:] = np.sin(np.arange(1, 97)).reshape(16, 6) * SCALE
    totals, actual, broken = evaluate(exe, *args, v=v, a=a)
    expected = columns(*args, v=v, a=a)
    direct = reference(*args, v=v, a=a)
    norm = np.linalg.norm(expected, axis=0)

    def ratios(field):
        return np.linalg.norm(field - expected, axis=0) / (1e-9 + 1e-5 * norm)

    speed = (v[1:] / SCALE).ravel()
    f, k, p, acc, bias = speed @ actual
    summed = np.array([totals[1], f, k, p, bias, bias + acc, totals[2]])
    relative_mass = abs(totals[0] / 0.3406166907660034 - 1)
    solo = abs(summed - direct) / (1e-9 + 1e-5 * abs(direct))
    info = {
        "geometry": delta,
        "mass": totals[0],
        "mass_error": relative_mass,
        "projected": summed,
        "direct": direct,
        "scalar_error": solo,
        "nodal_norm": norm,
        "nodal_error": ratios(actual),
        "dropped_left": ratios(broken),
    }
    info["passed"] = bool(
        max(solo) <= 1
        and max(ratios(actual)) <= 1
        and relative_mass <= 1e-8
        and min(ratios(broken)) > 1
    )
    return info, actual


if __name__ == "__main__":
    result, _ = assess(Path(sys.argv[1]), sys.argv[2])
    print(json.dumps(result, indent=2, allow_nan=False, default=lambda a: a.tolist()))
    raise SystemExit(not result["passed"])
