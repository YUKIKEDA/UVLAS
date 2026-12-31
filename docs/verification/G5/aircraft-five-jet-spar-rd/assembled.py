"""Compare C++ reference tangents to a linearization of the matrix exponential."""

import io
import itertools
import json
import os
import subprocess
from pathlib import Path

import numpy as np
from scipy.linalg import expm_frechet, logm
from scipy.spatial.transform import Rotation

SCALE = np.array([0.075] * 3 + [1.0] * 3)
OUTPUT = Path(os.environ["JET_SPAR"])


def cpp(nodes, length, s):
    rows = [[*s["sides"], s["density"], s["young"], s["poisson"], *s["effective_shear"]]]
    for i, h in enumerate(length):
        rows.append([h])
        for f in nodes[i : i + 2]:
            rows.extend([f[:3, 3], Rotation.from_matrix(f[:3, :3]).as_rotvec()])
    text = "".join(" ".join(map(str, r)) + "\n" for r in rows)
    result = subprocess.run(
        [OUTPUT / "stiffness"], input=text, text=True, capture_output=True, check=True
    )
    raw = np.loadtxt(io.StringIO(result.stdout)).reshape(16, 12, 12)
    axes = np.tile(SCALE, 2)
    return raw * axes[None, :] * axes[:, None]


def directions():
    basis = np.zeros((6, 4, 4))
    basis[:3, :3, 3] = np.eye(3)
    for j, x in enumerate(np.eye(3)):
        basis[3 + j, :3, :3] = np.cross(x, np.eye(3)).T
    return basis


def differential(left, right):
    relative = np.linalg.solve(left, right)
    twist = logm(relative)
    assert np.isrealobj(twist)
    basis = directions()
    jac = np.stack([expm_frechet(twist, x, compute_expm=False) for x in basis])
    a, b = (basis.copy() for _ in range(2))
    a[3:] = left @ a[3:]
    b[3:] = right @ b[3:]
    derivatives = np.linalg.inv(left) @ np.concatenate([-a @ relative, b], axis=0)
    matrix = jac.reshape(6, -1).T
    rhs = derivatives.reshape(12, -1).T
    cols, _, rank, _ = np.linalg.lstsq(matrix, rhs, rcond=None)
    assert rank == 6
    return cols * np.tile(SCALE, 2), float(relative_error(matrix @ cols, rhs))


def relative_error(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def column_error(a, b):
    return float(np.max(np.linalg.norm(a - b, axis=-2) / np.linalg.norm(b, axis=-2)))


def reference(nodes, length, s, u, operator):
    b, h = s["sides"]
    e = s["young"]
    g = e / (2 * (1 + s["poisson"]))
    y, z = s["effective_shear"]
    k = np.array([e * b * h, g * y, g * z, g * s["torsion"], e * b * h**3 / 12, e * h * b**3 / 12])
    full = np.r_[np.zeros(6), u]
    matrices = []
    residual = []
    work = 0.0
    for i, arc in enumerate(length):
        grad, error = operator(nodes[i], nodes[i + 1])
        residual.append(error)
        strain = grad @ full[6 * i : 6 * i + 12] / arc
        work += arc * (k @ strain**2)
        matrices.append(grad.T @ (k[:, None] * grad) / arc)
    return np.array(matrices), work, max(residual)


def assemble(blocks):
    matrix = np.zeros((102, 102))
    for i, k in enumerate(blocks):
        sl = slice(6 * i, 6 * i + 12)
        matrix[sl, sl] += k
    return matrix[6:, 6:]


def skin(n):
    f = np.zeros(61623, dtype=np.longdouble)
    w = 0.0
    for row in range(16):
        with np.load(Path(os.environ["JET_BOND"]) / "split" / f"{row}-{n}.npz") as data:
            f += data["load"]
            w += data["work"]
    return f, w


def test(operator, label):
    source = Path(os.environ["BUILD"]) / "plate-inputs/five/box.json"
    beams = sorted(json.loads(source.read_text())["model"]["beams"], key=lambda x: int(x["id"]))
    assert len(beams) == 16
    s = beams[0]["section"]
    assert all(
        b["section"] == s and b["initial_strain"] == [0] * 6 and b["residual_energy"] == 0
        for b in beams
    )
    assert all(b["nodes"][1] == c["nodes"][0] for b, c in itertools.pairwise(beams))
    assert s["effective_shear"] == [1 / 12000] * 2
    nodes = np.tile(np.eye(4), (17, 1, 1))
    for i, node in enumerate([b["nodes"][0] for b in beams] + [beams[-1]["nodes"][1]]):
        nodes[i, :3, 3] = node["origin"]
        nodes[i, :3, :3] = node["rotation"]
    length = [b["coordinate"]["length"] for b in beams]
    u = np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz")["u"]
    v = u[:96]
    actual = cpp(nodes, length, s)
    expected, w, residual = reference(nodes, length, s, v, operator)
    ka, kb = assemble(actual), assemble(expected)
    np.linalg.cholesky(ka)
    fa, fb = ka @ v, kb @ v
    a, x = skin(16)
    b, y = skin(18)
    total = a.copy()
    total[:96] += fa
    b[:96] += fb
    first = float(v @ fa)
    errors = {
        label: residual,
        "element_column": column_error(actual, expected),
        "assembled_column": column_error(ka, kb),
        "symmetry": relative_error(ka, ka.T),
        "spar_load": relative_error(fa, fb),
        "spar_energy": abs(first / w - 1),
        "joint": relative_error(total[:96], b[:96]),
        "all": relative_error(total, b),
        "energy": float(abs((first + x) / (w + y) - 1)),
        "work_main": float(abs(u @ total / (first + x) - 1)),
        "work_other": float(abs(u @ b / (w + y) - 1)),
    }
    half = actual.copy()
    half[:, :6] = 0
    omit = total.copy()
    omit[:96] = a[:96] + assemble(half) @ v
    controls = {"spar": relative_error(a, b), "left": relative_error(omit, b)}
    passed = max(errors.values()) <= 1e-12 and min(controls.values()) > 1e-12
    return {
        "errors": errors,
        "omitted": controls,
        "energy_J": {
            "spar": first / 2,
            "spar_reference": w / 2,
            "both": float((first + x) / 2),
            "both_reference": float((w + y) / 2),
        },
        "passed": bool(passed),
    }


if __name__ == "__main__":
    from functools import partial

    from logarithm import precise

    tests = {
        "double": test(differential, "frechet"),
        "matrix": test(partial(precise, vector=False), "spin_symmetry"),
        "vector": test(partial(precise, vector=True), "spin_symmetry"),
    }
    print(json.dumps(tests, indent=2, allow_nan=False))
    assert tests["matrix"]["passed"] and tests["vector"]["passed"]
