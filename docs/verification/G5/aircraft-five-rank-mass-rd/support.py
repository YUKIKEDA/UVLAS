"""Test support-preserving groups and a full shared transformation at the same points."""

import json
import sys

import numpy as np
import transform
from maps import DIR, HITS, LIST, PANELS, SHARED, evaluate, metric
from scipy.linalg import solve_triangular


def data():
    items = {}

    def save(frame, event, value):
        if frame.f_code is transform.inspect.__code__ and event == "return":
            for key in ("b", "root", "diagonal", "interactions", "velocity"):
                items[key] = frame.f_locals[key]

    sys.setprofile(save)
    try:
        transform.inspect()
    finally:
        sys.setprofile(None)
    return items


def groups():
    same = {}
    for i, k in enumerate(SHARED):
        signature = tuple(j for j, row in enumerate(LIST) if k in row)
        same.setdefault(signature, []).append(i)
    return [np.array(group) for group in same.values()]


def factors(source, groups):
    root = source["root"]
    factor = np.zeros_like(root)
    size = 0
    for group in groups:
        a = np.linalg.qr(root[:, group], mode="r")
        factor[np.ix_(group, group)] = a
        size += a.nbytes
    reduced = solve_triangular(factor, root.T, trans="T").T
    norm = np.linalg.norm(reduced, axis=0)
    edges = solve_triangular(factor, np.vstack(source["interactions"]).T, trans="T").T / norm
    info = metric(reduced)
    error = np.sqrt(source["diagonal"] + 2 * np.linalg.norm(edges, "fro") ** 2)
    lower = (min(info["mass_min"], 1.0) - error) / (1 + error)
    return factor, {
        "groups": len(groups),
        "storage": size,
        "shared": info,
        "deviation": error,
        "mass_bound": lower,
    }


def verify(velocity, factor):
    us = velocity[SHARED]
    ys = factor @ us
    recovered = solve_triangular(factor, ys)
    shared_force = np.zeros_like(us)
    energy = delta = local = 0.0
    for k, ids in enumerate(LIST):
        sequence = np.argsort(HITS[ids] > 1, kind="stable")
        keys = ids[sequence]
        n = sum(HITS[keys] == 1)
        ix = np.searchsorted(SHARED, keys[n:])
        r = np.load(DIR / f"r{k}.npy")[:n]
        load = evaluate(*PANELS[k])[:, sequence]
        old = velocity[keys]
        sampled = load @ old
        energy += np.sum(sampled**2)
        y = r @ old
        x = recovered[ix]
        u = solve_triangular(r[:, :n], y - r[:, n:] @ x) if n else old[:0]
        delta += np.sum((load @ np.vstack([u, x]) - sampled) ** 2)
        f = load.T @ sampled
        z = solve_triangular(r[:, :n], f[:n], trans="T") if n else f[:0]
        local += np.sum(y * z)
        shared_force[ix] += f[n:] - r[:, n:].T @ z
    power = local + np.sum(ys * solve_triangular(factor, shared_force, trans="T"))
    return {
        "old_work": energy,
        "new_work": power,
        "work_error": abs(power / energy - 1),
        "speed_error": np.sqrt(delta / energy),
    }


def run():
    source = data()
    result = {}
    for name, batches in [("whole", [np.arange(len(SHARED))]), ("support", groups())]:
        factor, summary = factors(source, batches)
        summary.update(verify(source["velocity"], factor))
        summary["passed"] = bool(
            summary["mass_bound"] > 1e-10
            and max(summary["work_error"], summary["speed_error"]) <= 1e-8
        )
        result[name] = summary
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
