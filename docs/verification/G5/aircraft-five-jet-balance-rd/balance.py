"""Gather the finite-strain residual and its action in all active coordinates."""

import json

import numpy as np
from gravity_current import OUT
from material import OUT as SHELL
from measure import rel
from panels import OUT as VERTICAL
from pressure import LOAD
from pressure import OUT as PRESSURE
from spar import spar


def errors(a):
    return {"value": rel(a[:, 0], a[:, 2]), "derivative": rel(a[:, 1], a[:, 3])}


def read():
    internal = np.zeros((98937, 4))
    pressure = np.zeros_like(internal)
    for row in range(16):
        with np.load(SHELL / f"wing{row}.npz") as s, np.load(PRESSURE / f"wing{row}.npz") as p:
            assert np.array_equal(s["idx"], p["idx"])
            internal[s["idx"]] += s["load"][:, :4]
            pressure[p["idx"]] += p["out"][:, 1:5]
    internal[84051:] = np.load(SHELL / "tail.npz")["load"][:, :4]
    pressure[84051:] = np.load(PRESSURE / "tail.npz")["out"][:, 1:5]
    internal[:84051] += np.load(VERTICAL / "combined.npy")[:, :4]
    return internal, pressure


def run():
    with np.load(LOAD / "solution.npz") as src:
        u = src["q"][:, [4, 0]]
        gravity = src["rhs"][:, 0].astype(float)
    beam, weight = spar(u)
    report = {"spar": errors(beam), "gravity_spar": errors(weight)}
    internal, pressure = read()
    internal[:96] += beam
    for part in ("skin", "web", "ribs"):
        value = np.zeros((96, 4))
        for worker in range(4):
            with np.load(OUT / f"gravity{worker}.npz") as saved:
                value += saved[part]
        report["gravity_" + part] = errors(value)
        weight += value
    updated = np.zeros_like(internal)
    updated[:, 0] = updated[:, 2] = gravity
    updated[:96] = weight
    load = updated + pressure
    residual = internal - load
    for label, rows in [
        ("main", slice(0, 84051)),
        ("tail", slice(84051, None)),
        ("total", slice(None)),
    ]:
        a = residual[rows]
        ext = load[rows]
        rec = errors(a)
        rec["relative_residual"] = float(np.linalg.norm(a[:, 0]) / np.linalg.norm(ext[:, 0]))
        rec["reverse_pressure"] = rel(a[:, 0] + 2 * pressure[rows, 0], a[:, 2])
        rec["residual_work_J"] = float(a[:, 0] @ u[rows, 1])
        report[label] = rec
    report["main"]["omit_spar"] = rel(residual[:96, 0] - beam[:, 0], residual[:96, 2])
    report["main"]["freeze_gravity"] = rel(
        residual[:96, 0] + weight[:, 0] - gravity[:96], residual[:96, 2]
    )
    report["main"]["freeze_gravity_tangent"] = rel(
        residual[:96, 1] + weight[:, 1], residual[:96, 3]
    )
    np.savez(OUT / "state.npz", internal=internal, load=load, residual=residual)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
