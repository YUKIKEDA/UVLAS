"""Restrict exact conditioning witnesses to single panels."""

import json

import numpy as np
from diagnose import norm, witness
from probe import WORK, load


def run(base, method):
    a, _, selected = load(base)
    panel = np.where(selected >= 2**40, 3, selected // 1024).astype(int)
    assert np.array_equal(np.unique(panel), np.arange(80 if base == "coupled" else 35))
    scale = (
        np.maximum.reduceat(abs(a.data), a.indptr[:-1])
        if method == "scale"
        else np.ones(a.shape[1])
    )
    a.data /= np.repeat(scale, np.diff(a.indptr))
    norm_a = norm(a)
    lower = []
    for i in np.unique(panel):
        matrix = a[:, panel == i]
        matrix = matrix[np.unique(matrix.indices), :].tocsc()
        assert matrix.shape[0] >= matrix.shape[1]
        _, _, v = np.linalg.svd(matrix.toarray(), full_matrices=False)
        lower.append(witness(matrix, v[-1], norm_a))
    summary = {"lower": lower, "failed": sum(v > 10**8 for v in lower)}
    for name in ["scale"] if method == "scale" else ["col", "mmd"]:
        if not json.loads((WORK / f"{base}-{name}.json").read_text()).get("finite"):
            continue
        with np.load(WORK / f"{base}-{name}.npz") as data:
            error = data["z"][:, 0] - data["x"] * scale
        weight = np.bincount(panel, weights=abs(error))
        peak = int(np.argmax(weight))
        loc = panel == peak
        summary[name] = {
            "panel": peak,
            "fraction": weight[peak] / sum(weight),
            "lower": witness(a[:, loc], error[loc], norm_a),
        }
    return summary


if __name__ == "__main__":
    out = {b: {m: run(b, m) for m in ["col", "scale"]} for b in ["tail", "coupled"]}
    (WORK / "isolation.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
