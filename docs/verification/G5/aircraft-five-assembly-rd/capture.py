"""Access the unprojected skin vectors and add the beam at the 96 common DOFs."""

import inspect
import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

import cells
import coupled
import nodal
import numpy as np
from geometry import NODES


def paths():
    strip, common, whole, retain = [
        Path(os.environ[k]) for k in ("strip", "common", "whole", "retain")
    ]
    return strip, common, whole, retain / "joint"


def cubic():
    src = inspect.getsource(coupled.field)
    assert src.count("g.n[:, 2, None] ** 3") == 1
    stable = src.replace(
        "g.n[:, 2, None] ** 3", "(g.n[:, 2, None] * g.n[:, 2, None] * g.n[:, 2, None])"
    )
    scope = vars(coupled).copy()
    exec(stable, scope)
    return scope["field"]


def skin():
    saved = {}

    def tap(frame, event, value):
        if event == "return" and frame.f_code is coupled.action_test.__code__ and value is not None:
            entries = frame.f_locals
            for name in ("nodes", "x", "free", "fixed", "forces", "projected_pg"):
                saved[name] = entries[name]

    sys.setprofile(tap)
    try:
        with (
            patch.object(cells, "projected", coupled.projected),
            patch.object(coupled, "field", cubic()),
        ):
            result = coupled.action_test(*paths(), 0)
    finally:
        sys.setprofile(None)
    assert result["pass"]
    free = saved["free"]
    nodes = saved["nodes"]
    test = np.concatenate([nodes[:32, :, 0].ravel(), saved["x"].ravel(), nodes[free, :, 2].ravel()])
    f = saved["forces"]
    vector = np.vstack([f[:32], saved["projected_pg"], f[free]]).reshape(61623, 3).sum(axis=1)
    assert test.shape == vector.shape
    return result, test, vector, saved


def beam(casepath):
    gap = coupled.case(casepath)
    beams = sorted(
        json.loads((casepath / "box.json").read_text())["model"]["beams"],
        key=lambda b: int(b["id"]),
    )
    section = beams[0]["section"]
    assert all(b["section"] == section for b in beams)
    assert section["sides"] == [0.004, 0.025] and section["effective_shear"] == [1 / 12000] * 2
    nodes = [b["nodes"][0] for b in beams] + [beams[-1]["nodes"][1]]
    ref = NODES.copy()
    ref[:, :3, 3] = [n["origin"] for n in nodes]
    ref[:, :3, :3] = [n["rotation"] for n in nodes]
    return ref, np.array([b["coordinate"]["length"] for b in beams]), section, gap


def capture(folder):
    root = Path(os.environ["BUILD"]) / "plate-inputs/five"
    with patch.object(nodal, "case", beam):
        info, p = nodal.assess(root, folder / "nodal")
    assert info["passed"]
    result, u, v, saved = skin()
    np.savez(
        folder / "fields.npz",
        u=u,
        v=v,
        spar=p[:, 2],
        nodes=saved["nodes"][:, :, :3].sum(axis=2),
        free=saved["free"],
        fixed=saved["fixed"],
        x=saved["x"],
    )
    return {"skin": result, "beam": info}


if __name__ == "__main__":
    print(
        json.dumps(
            capture(Path(os.environ["ASSEMBLY"])),
            indent=2,
            allow_nan=False,
            default=lambda a: a.tolist(),
        )
    )
