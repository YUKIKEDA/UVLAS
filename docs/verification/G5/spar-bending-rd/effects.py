"""Matched comparisons across three nested restrictions of the reference solve."""

import json
from itertools import combinations, product
from pathlib import Path

import numpy as np
from compare import difference, maximum

NAMES = ("bond", "plies", "mesh")


def vector(row):
    return np.column_stack((row["stiffness"], row["tip"]))


def evaluate(rows, reference):
    target = vector(reference["rows"][-1])
    data = {
        (int(r["bond_free_above"]), int(r["layerwise"]), r["scale"] - 1): vector(r) for r in rows
    }

    def observations(change):
        return {
            "stiffness": (abs(change[:, 0]) / target[:, 0]).tolist(),
            "tip": (
                np.linalg.norm(change[:, 1:], axis=1) / np.linalg.norm(target[:, 1:], axis=1)
            ).tolist(),
        }

    def key(i):
        return "".join(map(str, i))

    def step(i, j):
        out = list(i)
        out[j] = 1
        return tuple(out)

    effects = {}
    monotone = True
    for j, name in enumerate(NAMES):
        group = {}
        for i, state in data.items():
            if i[j]:
                continue
            new = data[step(i, j)]
            group[key(i)] = observations(new - state)
            monotone = monotone and np.all(new[:, 0] <= 1.0001 * state[:, 0])
        effects[name] = group
    interactions = {}
    for j, k in combinations(range(3), 2):
        name = f"{NAMES[j]}_{NAMES[k]}"
        interactions[name] = {
            key(i): observations(
                data[step(step(i, j), k)] - data[step(i, j)] - data[step(i, k)] + v
            )
            for i, v in data.items()
            if i[j] == i[k] == 0
        }
    prior = difference(
        next(r for r in rows if r["bond_free_above"] and r["layerwise"] and r["scale"] == 2),
        reference["rows"][4],
    )
    deviations = {key(i): observations(v - target) for i, v in data.items()}
    residual = max(max(r["residual"]) for r in rows)
    valid = bool(residual <= 1 and monotone and maximum(prior) <= 1e-5 and len(data) == 8)
    dominant = {}
    for label in ("stiffness", "tip"):
        dominant[label] = []
        for q in range(2):
            ranges = {
                name: [row[label][q] for row in group.values()] for name, group in effects.items()
            }
            dominant[label].append(
                [
                    n
                    for n, values in ranges.items()
                    if min(values) > max(max(v) for k, v in ranges.items() if k != n)
                ]
            )
    paired = []
    for layer, mesh in product((0, 1), repeat=2):
        a = effects["bond"][key((0, layer, mesh))]["stiffness"][1]
        b = effects["plies"][key((layer, 0, mesh))]["stiffness"][1]
        paired.append(a > b)
    return {
        "verified": valid,
        "residual": residual,
        "previous": prior,
        "monotone": bool(monotone),
        "deviations": deviations,
        "effects": effects,
        "interactions": interactions,
        "dominant": dominant,
        "bond_larger_than_plies": all(paired),
    }


if __name__ == "__main__":
    rows = [
        row for name in ("coarse", "fine") for row in json.loads(Path(name + ".json").read_text())
    ]
    comparison = evaluate(rows, json.loads(Path("../spar-bay-rd/reference.json").read_text()))
    print(json.dumps(comparison, indent=2, allow_nan=False))
    raise SystemExit(not comparison["verified"])
