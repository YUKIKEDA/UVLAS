"""A40: check a bare two-wing solve and construct the candidate first wake row."""

import json
import runpy
import sys
from copy import deepcopy
from pathlib import Path

import numpy as np

base = Path(sys.argv[1]) / "docs/verification/IM-03"
source = (
    Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).with_name("stage.json")
)
stage = json.loads(source.read_bytes())
reference = runpy.run_path(str(base / "vmulti-harmonic-v1/reference.py"))
grids, points, normals, _, _ = reference["received_context"](0, 2, 8)
# Omit the long closure used by the frequency test.
corners = np.concatenate([reference["quads"](wing) for wing in grids])
matrix = reference["ring_projection"](points, normals, corners, 1e-5)
rhs = np.r_[np.full(16, 1 / 16), np.zeros(16)]
expected = np.linalg.solve(matrix, rhs)


def check(data):
    gamma = np.asarray(data["gamma"])
    assert gamma.shape == (32, 3) and np.isfinite(gamma).all()
    assert np.all((gamma[:, 2] >= 0) & (gamma[:, 2] < 1e-11))
    values = gamma[:, 0] + gamma[:, 1]
    residual = max(abs(matrix @ values - rhs))
    diff = max(abs(expected - values))
    assert residual < 1e-12 and diff < 1e-12
    velocities = np.array(data["velocity"])
    assert np.array_equal(velocities, [[20.0, 20.0], [0.0, 0.0], [0.0, 0.0]])
    displacement = velocities.mean(axis=1) / 64
    by_key = {}
    for p in data["trailing"]:
        wing, side = divmod(p["surface"] - 1, 2)
        index = side * 4 + p["span"]
        key = wing, index
        pos = grids[wing][-1, index]
        np.testing.assert_allclose(p["before"], pos, rtol=0, atol=1e-13)
        np.testing.assert_allclose(
            p["after"], pos + [0, 0, 0 if wing else 1 / 1024], rtol=0, atol=1e-13
        )
        record = {
            "id": p["id"],
            "attached": p["after"],
            "detached": (np.array(p["before"]) + displacement).tolist(),
        }
        if key in by_key:
            assert index == 4 and by_key[key] == record
        by_key[key] = record
    assert (
        len(data["trailing"]) == 20
        and len(by_key) == len({p["id"] for p in by_key.values()}) == 18
    )
    links = []
    for band, history in zip(data["bands"], data["signed_history"], strict=True):
        surface, span, row, sign, wake_sign = band
        wing, side = divmod(surface - 1, 2)
        i = side * 4 + span
        assert sign == wake_sign == 1 and row == 16 * wing + 8 + i
        assert history == list(sign * gamma[row, :2]) and history[1] != 0
        edge = [by_key[wing, i + k]["id"] for k in (0, 1)]
        links.append(
            {
                "strip": [wing, i],
                "source_points": edge,
                "gamma_row": row,
                "strength": history,
            }
        )
    assert len(links) == len({tuple(p["strip"]) for p in links}) == 16
    return {
        "gamma_max_abs_m2_s": diff,
        "residual_max_abs_m_s": residual,
        "native_bound_max_m_s": max(gamma[:, 2]),
        "points": list(by_key.values()),
        "bands": links,
    }


result = check(stage)
for mode in ("other-wing", "lost-low", "wrong-axis", "other-root"):
    bad = deepcopy(stage)
    if mode == "other-wing":
        bad["bands"][0][2] += 16
    elif mode == "lost-low":
        bad["signed_history"][0][1] = 0
    elif mode == "wrong-axis":
        bad["velocity"].reverse()
    else:
        bad["trailing"][5]["id"] = bad["trailing"][15]["id"]
    try:
        check(bad)
    except AssertionError:
        continue
    raise RuntimeError(f"Failed to detect {mode}")
print(json.dumps(result, indent=2))
