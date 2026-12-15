"""Initial rate for two translating wings with prescribed wake convection."""

import json
import runpy
import sys
from pathlib import Path

import numpy as np

base = Path(sys.argv[1]) / "docs/verification/IM-03"
ref = runpy.run_path(str(base / "vmulti-harmonic-v1/reference.py"))
grids, p, n, _, _ = ref["received_context"](0, 2, 8)


def dot(a, b):
    return np.sum(a * b, axis=-1)


def segment(q, start, end):
    left = q[:, None, :] - start
    right = q[:, None, :] - end
    a = np.sqrt(dot(left, left) + 1e-10)
    b = np.sqrt(dot(right, right) + 1e-10)
    factor = (1 / a + 1 / b) / (4 * np.pi * (a * b + dot(left, right) + 1e-10))
    return np.cross(end - start, left) * factor[:, :, None]


def panels(q, quads):
    return sum(segment(q, quads[:, i], quads[:, (i + 1) % 4]) for i in range(4))


def flatten(items):
    return np.concatenate([ref["quads"](wing) for wing in items])


def moved(t):
    grids1 = [grids[0] + [0.0, 0.0, t / 16], grids[1]]
    q = p.astype(np.result_type(t, float))
    q[:16, 2] += t / 16
    rear = [g[-1] + [20 * t, 0.0, 0.0] for g in grids]
    wake = flatten(
        [np.stack([g[-1], end]) for g, end in zip(grids1, rear, strict=True)]
    )
    return q, flatten(grids1), wake


def matrices(t):
    q, bound, wake = moved(t)
    return tuple(dot(panels(q, quads), n[:, None, :]) for quads in [bound, wake])


step = 1e-20
a, w = matrices(1j * step)
rhs = np.r_[np.full(16, 1 / 16), np.zeros(16)]
te = np.r_[8:16, 24:32]
gamma = np.linalg.solve(a.real, rhs)
motion = a.imag / step @ gamma
birth = w.imag / step @ gamma[te]
rate = np.linalg.solve(a.real, -motion - birth)
without_birth = np.linalg.solve(a.real, -motion)
if len(sys.argv) == 3 and sys.argv[2] == "--omit-birth":
    print(json.dumps(without_birth.tolist(), indent=2))
    sys.exit()
if len(sys.argv) == 2:
    print(json.dumps(rate.tolist(), indent=2))
    sys.exit()

data = json.loads(Path(sys.argv[2]).read_bytes())


# Use a real-axis panel integral on each finite wake row.
def march(t):
    q, bl, wake = moved(t)

    def projected(corners):
        return ref["ring_projection"](q, n, corners, 1e-5)

    op = projected(bl)
    if t == 0:
        return np.linalg.solve(op, rhs)

    def suffix(s):
        quad = wake.copy()
        quad[:, :2] += s * (quad[:, 3:1:-1] - quad[:, :2])
        return projected(quad)

    nodes, weights = np.polynomial.legendre.leggauss(12)
    hist = sum(
        weight / 2 * suffix((x + 1) / 2)
        for x, weight in zip(nodes, weights, strict=True)
    )
    op[:, te] += projected(wake) - hist
    return np.linalg.solve(op, rhs - hist @ bare[te])


bare = march(0)


def forward(h):
    return sum(
        c * (march(h * i) - bare) for i, c in enumerate((300, -300, 200, -75, 12), 1)
    ) / (60 * h)


sample = [forward(2.0**-k) for k in (14, 15, 16, 17)]


def key(index):
    wing, local = divmod(index - 1, 30)
    side, vertex = divmod(local, 15)
    chord, span = divmod(vertex, 5)
    return wing, chord, 4 * side + span


def xyz(v):
    wing, chord, span = v
    return grids[wing][chord, span]


strength = {}
for row, g in enumerate(gamma):
    wing, cell = divmod(row, 16)
    chord, span = divmod(cell, 8)
    corners = [(wing, chord + i, span + j) for i, j in [(0, 0), (0, 1), (1, 1), (1, 0)]]
    for u, v in zip(corners, corners[1:] + corners[:1], strict=True):
        pair = (min(u, v), max(u, v))
        strength[pair] = strength.get(pair, 0.0) + (g if u < v else -g)


def load_on_edge(pair):
    x, y = map(xyz, pair)
    midpoint = (x + y) / 2
    relative = np.array([20.0, 0.0, 0.0 if pair[0][0] else -1 / 16])
    for other, value in strength.items():
        if other == pair:
            continue
        i, j = map(xyz, other)
        relative += value * segment(midpoint[None, :], i[None, :], j[None, :])[0, 0]
    return midpoint, 1.2 * strength[pair] * np.cross(relative, y - x)


edges = {
    pair: load_on_edge(pair) for pair in strength if pair[0][1] != 2 or pair[1][1] != 2
}


def diff(v, nominal):
    v = np.array(v)
    assert v.shape == (3, 2) and np.all(np.isfinite(v)) and np.all(v[:, 1] >= 0)
    return np.max(abs(v[:, 0] - nominal) + v[:, 1])


def compare(rows, expected, edge):
    seen = set()
    coord = error = 0.0
    for i, j, point, force in rows:
        pair = tuple(sorted([key(i), key(j)])) if edge else (i, j)
        assert pair in expected and pair not in seen
        seen.add(pair)
        x, f = expected[pair]
        coord = max(coord, diff(point, x))
        error = max(error, diff(force, f))
    assert seen == set(expected)
    return coord, error


errors = [max(abs(x - rate)) for x in sample]
assert errors[-1] < 1e-8 and errors[-2] < 1e-8 and errors[-1] < errors[0] / 100


def verify(result, rates):
    stored = np.array(result["rates"])
    assert stored.shape == (32,) and max(abs(stored - rates)) < 1e-12
    values = np.array(result["gamma"])
    assert values.shape == (32, 2)
    gamma_error = max(abs(values.sum(axis=1) - gamma))
    assert gamma_error < 1e-12
    faces = {}
    for i, quad in enumerate(flatten(grids)):
        for j, ids in enumerate(([0, 2, 1], [0, 3, 2])):
            x, y, z = quad[ids]
            faces[i, j] = ((x + y + z) / 3, 1.2 * rates[i] * np.cross(y - x, z - x) / 2)
    edge_point, edge_force = compare(result["edge"], edges, True)
    area_point, area_force = compare(result["area"], faces, False)
    positions, forces = zip(*list(edges.values()), *list(faces.values()), strict=True)
    force = diff(result["force"], np.sum(forces, axis=0))
    moment = diff(result["moment"], np.cross(positions, forces).sum(axis=0))
    assert max(edge_point, area_point) < 1e-12
    assert max(edge_force, area_force, force, moment) < 1e-10
    return {
        "gamma_m2_s": gamma_error,
        "midpoint_m": edge_point,
        "centroid_m": area_point,
        "edge_force_N": edge_force,
        "area_force_N": area_force,
        "force_N": force,
        "moment_N_m": moment,
    }


omitted = json.loads(Path(sys.argv[3]).read_bytes())
assert data["edge"] == omitted["edge"] and data["gamma"] == omitted["gamma"]
metrics = {
    "forward_rate_error_m2_s2": errors,
    "motion_m_s2": max(abs(motion)),
    "birth_m_s2": max(abs(birth)),
    "rate_m2_s2": max(abs(rate)),
    "max_error": verify(data, rate),
    "omitted_max_error": verify(omitted, without_birth),
}
for name in ["force", "moment"]:
    metrics["delta_" + name] = (
        np.array(data[name])[:, 0] - np.array(omitted[name])[:, 0]
    ).tolist()
assert abs(metrics["delta_force"][2]) > 1 and abs(metrics["delta_moment"][1]) > 1
for bad in [omitted, {**data, "area": omitted["area"]}]:
    try:
        verify(bad, rate)
    except AssertionError:
        continue
    raise RuntimeError("Missed the omitted birth term")
print(json.dumps(metrics, indent=2))
