"""Measure sparse factors and probe a prescribed and a free-coordinate solve."""

import hashlib
import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu

BASE = Path("../aircraft-five-rank-rd")
WORK = Path(os.environ["WORK"])


def load(base):
    data = json.loads((BASE / f"{base}.json").read_text())
    n, r, z = data["local"], data["rank"], data["active"]
    raw = (Path(os.environ["TRIAL"]) / f"{base}.bin").read_bytes()
    assert (
        hashlib.sha256(raw).hexdigest()
        == json.loads((BASE / "storage.json").read_text())["layouts"][base]["sha256"]
    )
    items = np.frombuffer(raw, dtype="<u8")
    selected, order = items[:n], items[n : 2 * n]
    ptr = items[2 * n : 2 * n + r + 1].astype(np.int64)
    cols = items[-2 * z : -z].astype(np.int64)
    values = items[-z:].view("<f8")
    c = csr_matrix((values, cols, ptr), shape=(r, n))
    return c[:, :r].tocsc(), c[:, r:].tocsc(), selected[order[:r]]


def factor(base, method):
    a, b, _ = load(base)
    order = "MMD_AT_PLUS_A" if method == "mmd" else "COLAMD"
    scale = (
        np.maximum.reduceat(abs(a.data), a.indptr[:-1])
        if method == "scale"
        else np.ones(a.shape[1])
    )
    matrix = a.copy()
    matrix.data /= np.repeat(scale, np.diff(a.indptr))
    t = time.monotonic()
    result = {
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "order": order,
        "scaled": method == "scale",
        "a_nnz": a.nnz,
    }
    try:
        lu = splu(matrix, permc_spec=order, diag_pivot_thresh=1.0, options={"Equil": False})
    except (MemoryError, RuntimeError) as error:
        return {
            **result,
            "error": type(error).__name__,
            "detail": str(error),
            "peak_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        }
    result["seconds"] = time.monotonic() - t
    lower, upper = lu.L, lu.U
    arrays = [lu.perm_r, lu.perm_c]
    for fac in (lower, upper):
        assert np.isfinite(fac.data).all()
        arrays.extend([fac.data, fac.indices, fac.indptr])
    result.update(
        l=lower.nnz,
        u=upper.nnz,
        bytes=sum(v.nbytes for v in arrays),
        wide=sum(v.size * 8 for v in arrays),
        peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    x = np.cos(np.arange(1, a.shape[1] + 1))
    u = np.sin(np.arange(1, b.shape[1] + 1))
    rhs = np.column_stack((a @ x, -(b @ u)))
    recovered = lu.solve(rhs)
    y = recovered / scale[:, None]
    result["finite"] = bool(all(np.isfinite(q).all() for q in (rhs, recovered, y)))
    if result["finite"]:
        np.savez(WORK / f"{base}-{method}.npz", rhs=rhs, z=recovered, y=y, x=x, u=u)
    return result


if __name__ == "__main__":
    print(json.dumps(factor(*sys.argv[1:]), indent=2, allow_nan=False))
