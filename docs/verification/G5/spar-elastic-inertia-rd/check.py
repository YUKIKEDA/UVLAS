"""Compare SE(3) beam projections with finite changes of material point positions."""

import hashlib
import io
import json
import subprocess
import sys
from pathlib import Path

import action
import mass
import numpy as np
from geometry import LENGTH, NODES
from nodes import jacobian
from numpy.polynomial.legendre import leggauss
from points import STEPS, extrapolate
from scipy.spatial.transform import Rotation

EXPECTED = {
    "spar.json": "4c4bb4ad6741352d3111d06b4cf70c1ada106047319b23e96d262c5952ca8b65",
    "spar.si": "f72e57fe07bb30ec6eaac2e15557de476618225955547f2103509576219aea8f",
}


def case(root):
    for name, digest in EXPECTED.items():
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    beams = sorted(
        json.loads((root / "spar.json").read_bytes())["model"]["beams"], key=lambda b: int(b["id"])
    )
    for beam in beams:
        section = beam["section"]
        if section["sides"] != [0.004, 0.025] or section["effective_shear"] != [1 / 12000] * 2:
            raise ValueError("A5-04 front spar section")
    nodes = [b["nodes"][0] for b in beams] + [beams[-1]["nodes"][1]]
    ref = NODES.copy()
    ref[:, :3, 3] = [n["origin"] for n in nodes]
    ref[:, :3, :3] = [n["rotation"] for n in nodes]
    length = np.array([b["coordinate"]["length"] for b in beams])
    delta = float(max(np.max(abs(NODES - ref)), np.max(abs(LENGTH - length))))
    if delta > 1e-12:
        raise ValueError("reference mismatch")
    return ref, length, beams[0]["section"], delta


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
    if values.shape != (16, 8) or not np.isfinite(values).all():
        raise ValueError("element output")
    return values.sum(axis=0)


def relative(p, r):
    a = r[:-1].transpose(0, 2, 1)
    w = Rotation.from_matrix(a @ r[1:]).as_rotvec()
    u = np.linalg.solve(jacobian(w), a @ np.diff(p, axis=0)[:, :, None])[:, :, 0]
    return u, w


def reference(ref, chain, length, s, *, v, a):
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

    energy, positions, accelerated = {}, {}, {}
    for j in STEPS:
        dt = j * 0.0005
        energy[j], positions[j] = sample(dt * v)
        accelerated[j] = sample(dt * (v + dt * a / 2))[1]
    force, tangent = extrapolate(energy)
    vel, conv = extrapolate(positions)
    _, acc = extrapolate(accelerated)

    def dot(q):
        return np.sum(dm * np.sum(vel * q, axis=-1))

    return np.array([energy[0], force, tangent, dot(vel), dot(conv), dot(acc), dot(vel) / 2])


def skin(values, power):
    m = values["mass"][0][0]
    return np.array(
        [
            values["energy"],
            values["internal"][0],
            values["tangent"][0][0],
            m,
            values["bias"][0],
            power[0],
            m / 2,
        ]
    )


def run(root, executable):
    ref, length, section, delta = case(root)
    v = np.zeros((17, 6))
    a = np.zeros_like(v)
    v[1:] = action.states()[:96, 0].reshape(16, 6)
    a[1:] = np.sin(np.arange(1, 97)).reshape(16, 6)
    v[:, :3] *= 0.075
    a[:, :3] *= 0.075
    chain = mass.frames(1)
    data = evaluate(executable, ref, chain, length, section, v=v, a=a)
    actual = data[:7]
    expected = reference(ref, chain, length, section, v=v, a=a)
    old = json.loads(Path("../spar-shared-trace-rd/action.json").read_text())
    if not old["verified"] or not old["detected"]:
        raise ValueError("skin projection")
    left = skin(old["projected"], old["power"])
    right = skin(old["reference"], old["direct_power"])

    def ratios(x, y):
        return abs(x - y) / (1e-9 + 1e-5 * abs(y))

    solo = ratios(actual, expected)
    combined = ratios(left + actual, right + expected)
    omitted = ratios(left, right + expected)[[3, 2, 4]]
    error = abs(data[-1] / 0.3406166907660034 - 1)
    return {
        "geometry": delta,
        "mass_kg": data[-1],
        "mass_error": error,
        "combined_kg": data[-1] + old["weight"],
        "beam": actual.tolist(),
        "direct": expected.tolist(),
        "combined": (left + actual).tolist(),
        "combined_direct": (right + expected).tolist(),
        "ratios": solo.tolist(),
        "combined_ratios": combined.tolist(),
        "omitted": omitted.tolist(),
        "verified": bool(
            np.isfinite(expected).all()
            and error <= 1e-8
            and np.max(solo) <= 1
            and np.max(combined) <= 1
        ),
        "detected": bool(np.min(omitted) > 1),
    }


if __name__ == "__main__":
    result = run(Path(sys.argv[1]), sys.argv[2])
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not (result["verified"] and result["detected"]))
