"""Full welded nodal increments on the A5-04 bond, before support."""

import json

import numpy as np
from geometry import E, initialize, mv, tr
from motion import closed, prepare, product
from scipy.spatial.transform import Rotation

DOF = 102
TIMES = np.array([0.0, 1 / 3, 2 / 3, 1.0])
DIRECTIONS = np.vstack([np.eye(DOF), 0.1 * np.sin(np.arange(1, DOF + 1))]).reshape(-1, 17, 6)


def skew(x):
    a, b, c = np.moveaxis(x, -1, 0)
    z = np.zeros_like(a)
    return np.stack([z, -c, b, c, z, -a, -b, a, z], axis=-1).reshape(*x.shape, 3)


def expansion(nodes):
    initial = np.broadcast_to(nodes, (len(DIRECTIONS), 17, 4, 4))
    spin = skew(DIRECTIONS[:, :, 3:])
    first = np.zeros_like(initial)
    first[:, :, :3, :3] = nodes[:, :3, :3] @ spin
    first[:, :, :3, 3] = DIRECTIONS[:, :, :3]
    second = np.zeros_like(first)
    second[:, :, :3, :3] = first[:, :, :3, :3] @ spin
    pose = np.stack((initial, first, second))
    left = pose[:, :, :-1]
    inv = np.zeros_like(left)
    inv[0] = np.linalg.inv(left[0])
    inv[1] = -inv[0] @ left[1] @ inv[0]
    inv[2] = -inv[0] @ (left[2] @ inv[0] + 2 * left[1] @ inv[1])
    rel = product(inv, pose[:, :, 1:])
    rel[0] -= np.eye(4)
    power = rel
    log = rel.copy()
    for j in range(2, 25):
        power = product(power, rel)
        log += (-1) ** (j + 1) * power / j
    result = []
    for t in TIMES:
        term = left
        out = term.copy()
        for j in range(1, 25):
            term = product(term, log) * t / j
            out += term
        result.append(out)
    return np.stack(result, axis=3)


def rotate(x):
    return Rotation.from_rotvec(x.reshape(-1, 3)).as_matrix().reshape(*x.shape, 3)


def jacobian(x):
    angle = np.linalg.norm(x, axis=-1)[..., None, None]
    u = skew(x)
    # Integral from zero to one of the rotating local translation rate.
    a = np.sinc(angle / (2 * np.pi)) ** 2 / 2
    b = np.divide(
        1 - np.sinc(angle / np.pi), angle**2, out=np.full_like(angle, 1 / 6), where=angle != 0
    )
    return E + a * u + b * (u @ u)


def compare_pose(nodes, step):
    p = nodes[:, :3, 3] + step * DIRECTIONS[:, :, :3]
    rotations = nodes[:, :3, :3] @ rotate(step * DIRECTIONS[:, :, 3:])
    left = rotations[:, :-1]
    rel = tr(left) @ rotations[:, 1:]
    angle = Rotation.from_matrix(rel.reshape(-1, 3, 3)).as_rotvec().reshape(*rel.shape[:-1])
    body = mv(tr(left), np.diff(p, axis=1))
    vel = np.linalg.solve(jacobian(angle), body[..., None])[..., 0]
    frames = []
    for t in TIMES:
        origin = p[:, :-1] + mv(left, mv(jacobian(t * angle), t * vel))
        frames.append(np.concatenate([left @ rotate(t * angle), origin[..., None]], axis=-1))
    return np.stack(frames, axis=2)


def points():
    r, t, w = np.meshgrid(np.arange(16), TIMES, np.array([-0.002, 0, 0.002]), indexing="ij")
    g = prepare(initialize(r.ravel(), t.ravel(), w.ravel()))
    eta = np.column_stack((g.eta, np.ones(len(g.t))))
    nominal = np.column_stack((g.w * 0, g.w, g.w * 0 + 0.0125, np.ones(len(g.t))))
    return g, eta.reshape(16, 4, 3, 4), nominal.reshape(16, 4, 3, 4)


def maximum(x):
    return float(np.max(abs(x)))


def observed(jac):
    # Only the 17 physical nodal sections. Duplicated endpoints count once.
    first = jac[:DOF, :, 0]
    tip = jac[:DOF, -1:, -1]
    matrix = np.concatenate([first, tip], axis=1).reshape(DOF, -1).T
    values = np.linalg.svd(matrix, compute_uv=False)
    return int(sum(values > values[0] * 1e-11)), float(values[-1]), float(values[0])


def check(state):
    g, eta, nominal = points()
    pose, _ = closed(g, np.full(3, state))
    nodes = np.concatenate((pose.reshape(16, 4, 3, 4, 4)[:, 0, 0], pose[-1:]))
    frames = expansion(nodes)[..., :3, :]
    actual = frames @ tr(eta)
    # Three point-arm observations per station, including both width edges.
    rank = observed(actual[1])
    negative = observed(frames[1] @ tr(nominal))
    arm = eta[:, :, :, :3]
    area = np.linalg.norm(
        np.cross(arm[:, :, 1] - arm[:, :, 0], arm[:, :, 2] - arm[:, :, 0]), axis=-1
    )
    jumps = [maximum(x[:, :-1, -1] - x[:, 1:, 0]) for x in actual]
    dense = actual[1, -1]
    linearity = maximum(dense - np.einsum("i,ijklz->jklz", DIRECTIONS[-1].ravel(), actual[1, :DOF]))
    baseline = compare_pose(nodes, 0) @ tr(eta)
    position = maximum(actual[0] - baseline)
    errors = []
    for h in (0.002, 0.001):
        a, b, c, d = [compare_pose(nodes, h * k) @ tr(eta) for k in (-2, -1, 1, 2)]
        first = (8 * (c - b) - (d - a)) / (12 * h)
        second = (16 * ((c - baseline) + (b - baseline)) - ((d - baseline) + (a - baseline))) / (
            12 * h * h
        )
        errors.append([maximum(first - actual[1]), maximum(second - actual[2])])
    ok = (
        rank[0] == 102
        and negative[0] < 102
        and area.min() > 0
        and max(jumps) <= 1e-11
        and position <= 1e-11
    )
    ok = ok and linearity <= 1e-11 and all(u <= 1e-8 and v <= 1e-7 for u, v in errors)
    return {
        "state": state,
        "rank": rank,
        "nominal": negative,
        "min_area": float(np.min(area)),
        "jumps": jumps,
        "linearity": linearity,
        "position": position,
        "errors": errors,
        "passed": bool(ok),
    }


if __name__ == "__main__":
    results = [check(i) for i in range(2)]
    print(json.dumps(results, indent=2, allow_nan=False))
    raise SystemExit(not all(r["passed"] for r in results))
