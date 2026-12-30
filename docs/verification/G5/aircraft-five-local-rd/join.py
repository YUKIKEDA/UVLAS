"""Probe assembly after each panel trace has been orthogonalized."""

import json
import resource
import sys

import numpy as np
from diagnose import relative, witness
from probe import WORK, load
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu


def assemble(base, selected):
    rank = len(selected)
    ptr = np.zeros(rank + 1, dtype=np.int32)
    columns = []
    for i in range(35 if base == "tail" else 80):
        with (WORK / f"{base}.bin-{i}.link").open() as stream:
            slot = np.array([int(line.split(maxsplit=1)[0]) for line in stream])
        marker = selected[slot]
        assert np.all(np.where(marker >= 2**40, 3, marker // 1024) == i)
        columns.append(slot)
        with np.load(WORK / f"{base}.bin-{i}.trace.npz") as f:
            ptr[slot + 1] = np.count_nonzero(f["q"], axis=0)
    assert np.array_equal(np.sort(np.concatenate(columns)), np.arange(rank))
    assert np.all(ptr[1:] > 0) and np.sum(ptr) < 2**31
    np.cumsum(ptr, out=ptr)
    nodes = np.empty(ptr[-1], dtype=np.int32)
    values = np.empty(ptr[-1])
    for i, slot in enumerate(columns):
        with np.load(WORK / f"{base}.bin-{i}.trace.npz") as f:
            keys, q = f["keys"], f["q"]
        for j, x in zip(slot, q.T, strict=True):
            pos = slice(ptr[j], ptr[j + 1])
            active = x != 0
            nodes[pos] = keys[active]
            values[pos] = x[active]
    return csc_matrix((values, nodes, ptr), shape=(rank, rank))


def run(base):
    a, b, selected = load(base)
    m = assemble(base, selected)
    assert a.shape == m.shape
    result = {"nnz": m.nnz, "bytes": sum(x.nbytes for x in [m.indptr, m.indices, m.data])}
    stage = "factor"
    try:
        factor = splu(m, permc_spec="COLAMD", diag_pivot_thresh=1.0, options={"Equil": False})
        result["factor_nnz"] = factor.nnz
        x = np.cos(np.arange(1, a.shape[1] + 1))
        u = np.sin(np.arange(1, b.shape[1] + 1))
        rhs = np.column_stack((m @ x, -(b @ u)))
        stage = "solve"
        y = factor.solve(rhs)
        del factor
        result["finite"] = bool(np.isfinite(y).all())
        if result["finite"]:
            result["known_error"] = relative(y[:, 0], x)
            stage = "check"
            for j, name in enumerate(["known", "free"]):
                diff = abs(m @ y[:, j] - rhs[:, j])
                total = abs(m) @ abs(y[:, j]) + abs(rhs[:, j])
                back = np.divide(diff, total, out=np.zeros_like(diff), where=total != 0)
                result[name] = {
                    "peak": np.max(abs(y[:, j])),
                    "absolute": np.max(diff),
                    "backward": np.max(back),
                }
            result["lower"] = witness(m, y[:, 0])
    except (MemoryError, RuntimeError) as error:
        result.update(error=type(error).__name__, detail=str(error), stage=stage)
    result["peak_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return result


if __name__ == "__main__":
    name = sys.argv[1]
    (WORK / f"{name}-join.json").write_text(json.dumps(run(name), indent=2, allow_nan=False) + "\n")
