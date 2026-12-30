"""Trace identity at the three boundaries, arbitrary affine fields and rigid motion."""

import json
import sys
from pathlib import Path

import numpy as np
from material_lines import position
from shape import HALF, D, basis, corrected, geometry, limits, points, top


def verify(path):
    pg = basis(path)
    y, t = np.meshgrid(np.linspace(0.6 - HALF, 0.6 + HALF, 5), np.linspace(0, 1, 13))
    y, t = y.ravel(), t.ravel()
    left, right = limits(y)
    x = left + t * (right - left)
    pairs = ((x, np.zeros_like(t)), (left, D * t), (right, D * t))
    pts = np.vstack([np.column_stack([a, y, top(a, y)[0] - d]) for a, d in pairs])
    phi = float(np.max(abs(corrected(pts, pg)[:, 0])))
    s, d, g, _, _, _ = geometry(pts)
    theta = 0.12
    c, h = np.cos(theta), np.sin(theta)
    r = np.array([[1, 0, 0], [0, c, -h], [0, h, c]])
    state = np.r_[theta, 0.0004, -0.0003, 1e-8 * np.sin(np.arange(1, 673))]
    target = pts @ r.T
    target[:, 1] += state[2] * g
    target[:, 2] += state[1] * (pts[:, 0] - limits(pts[:, 1])[0])
    face_error = float(np.max(abs(position(pts, pg, state) - target)))
    # Dropping the depth-dependent rotated arm at the front junction.
    omitted = float(np.linalg.norm((r - np.eye(3))[:, 2]) * D)
    grid = np.array(list(points()))[:, :3]
    rigid = np.r_[theta, np.zeros(674)]
    rigid_error = float(np.max(abs(position(grid, pg, rigid) - grid @ r.T)))
    s, d, _, _, _, _ = geometry(grid)
    a, b = limits(grid[:, 1])

    def affine(x, y, z):
        return np.column_stack([x, y, z]) @ np.arange(9).reshape(3, 3) + np.array([0.2, -0.3, 0.4])

    def change(x):
        z = top(x, grid[:, 1])[0]
        return affine(x, grid[:, 1], z - d) - affine(x, grid[:, 1], z)

    expected = affine(*grid.T)
    actual = (
        affine(grid[:, 0], grid[:, 1], grid[:, 2] + d)
        + (1 - s[:, None]) * change(a)
        + s[:, None] * change(b)
    )
    affine_error = float(np.max(abs(actual - expected)))
    verified = max(phi, face_error, rigid_error, affine_error) <= 1e-12 and omitted > 1e-12
    return {
        "points": len(pts),
        "trace": phi,
        "boundary": face_error,
        "without_rotating_arm": omitted,
        "rigid": rigid_error,
        "affine": affine_error,
        "verified": verified,
    }


if __name__ == "__main__":
    data = verify(Path(sys.argv[1]))
    print(json.dumps(data, indent=2, allow_nan=False))
    raise SystemExit(not data["verified"])
