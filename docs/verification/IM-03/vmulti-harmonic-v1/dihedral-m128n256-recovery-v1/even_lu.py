"""Left-looking complex LU with immutable pivot panels and inverse column slabs."""
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import tempfile

import numpy as np
import scipy
from scipy.linalg import solve_triangular
from scipy.linalg.lapack import zgetrf

import recover

PANEL = 64
SLAB = 128
TILE = 1024


def staged(path, values):
    # A receipt is the publication boundary. An interrupted unsealed array may
    # be regenerated, but never overwrite a sealed array.
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        temp = Path(tmp.name)
    try:
        with temp.open("wb") as stream:
            np.save(stream, np.ascontiguousarray(values, dtype="<c16"), allow_pickle=False)
            stream.flush()
            os.fsync(stream.fileno())
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def array(path, n, width):
    data = np.load(path, mmap_mode="r", allow_pickle=False)
    if (data.shape != (n, width) or data.dtype != np.dtype("<c16")
            or not data.flags.c_contiguous or not np.isfinite(data).all()):
        raise ValueError(f"Invalid array: {path.name}")
    return data


def check_pivots(pivots, begin, width, n):
    if len(pivots) != width or not all(type(p) is int and begin + j <= p < n
                                      for j, p in enumerate(pivots)):
        raise ValueError("Invalid pivot sequence")


def permute(x, begin, pivots, reverse=False):
    indices = range(len(pivots))
    for i in reversed(indices) if reverse else indices:
        j, k = i + begin, pivots[i]
        if j != k:
            x[[j, k]] = x[[k, j]]


def update(target, left, right):
    for i in range(0, len(target), TILE):
        target[i:i+TILE] -= left[i:i+TILE] @ right


def eliminate(x, begin, p, pivots):
    permute(x, begin, pivots)
    end = begin + len(pivots)
    x[begin:end] = solve_triangular(p[begin:end], x[begin:end], lower=True,
                                    unit_diagonal=True, check_finite=False)
    update(x[end:], p[end:], x[begin:end])


def solve(panels, rhs, transpose=False):
    # Panels store the row order at the end of their own pivot step.
    # Reverse the transformations in transpose order without conjugating.
    x = np.array(rhs, dtype="<c16", order="C", copy=True)
    if transpose:
        for begin, p, _ in panels:
            end = begin + p.shape[1]
            for i in range(0, begin, TILE):
                rows = slice(i, min(begin, i + TILE))
                x[begin:end] -= p[rows].T @ x[rows]
            x[begin:end] = solve_triangular(p[begin:end], x[begin:end], trans="T",
                                            check_finite=False)
        for begin, p, pivots in reversed(panels):
            end = begin + p.shape[1]
            for i in range(end, len(x), TILE):
                x[begin:end] -= p[i:i+TILE].T @ x[i:i+TILE]
            x[begin:end] = solve_triangular(p[begin:end], x[begin:end], lower=True,
                                            unit_diagonal=True, trans="T", check_finite=False)
            permute(x, begin, pivots, reverse=True)
    else:
        for begin, p, pivots in panels:
            eliminate(x, begin, p, pivots)
        for begin, p, _ in reversed(panels):
            end = begin + p.shape[1]
            x[begin:end] = solve_triangular(p[begin:end], x[begin:end], check_finite=False)
            update(x[:begin], p[:begin], x[begin:end])
    if not np.isfinite(x).all():
        raise ValueError("Nonfinite solution")
    return x


def require_space(out, count):
    if shutil.disk_usage(out).free < count + 2**26:
        raise ValueError("Insufficient space for stage")


def run(out, owner, n, columns, rhs, loads, max_panels, max_slabs):
    if n < 1 or n > recover.ROWS or max_panels < 0 or max_slabs < 0:
        raise ValueError("Invalid stage extent")
    if rhs.shape != (n, 4) or loads.shape != (n, 4):
        raise ValueError("Expected four drives and four duals")
    ticket = out / "system.json"
    if not ticket.exists() and any(out.iterdir()):
        raise ValueError("Unowned stage files")
    identity = dict(source=owner, n=n, panel=PANEL, slab=SLAB,
                    implementation=recover.digest(Path(__file__)), numpy=np.__version__,
                    scipy=scipy.__version__, inputs=sha256(rhs.tobytes()+loads.tobytes()).hexdigest())
    recover.publish(ticket, identity)
    parent = recover.digest(ticket)
    panels = []
    for begin in range(0, n, PANEL):
        end = min(n, begin + PANEL)
        path = out / f"lu-{begin:05}.npy"
        card = path.with_suffix(".json")
        meta = dict(parent=parent, begin=begin, end=end)
        if card.exists():
            record = json.loads(card.read_bytes())
            pivots = record["pivots"]
            check_pivots(pivots, begin, end - begin, n)
            if record != dict(**meta, pivots=pivots, sha256=recover.digest(path)):
                raise ValueError("Invalid LU panel or parent")
        else:
            if (out / "lu.json").exists() or any(out.glob("inverse-*.json")):
                raise ValueError("Missing committed LU panel")
            if not max_panels:
                return dict(phase="lu", next_column=begin)
            require_space(out, n * (end-begin) * 16)
            x = np.array(columns(begin, end), dtype="<c16", order="C", copy=True)
            if x.shape != (n, end - begin) or not np.isfinite(x).all():
                raise ValueError("Invalid even panel")
            for start, previous, prior in panels:
                eliminate(x, start, previous, prior)
            # Never present a full 32768-square matrix to the BLAS implementation.
            lu, local, info = zgetrf(np.asfortranarray(x[begin:]), overwrite_a=True)
            if info or not np.isfinite(lu).all() or not np.isfinite(x[:begin]).all():
                raise ValueError("Unresolved LU pivot")
            x[begin:] = lu
            pivots = (local + begin).tolist()
            check_pivots(pivots, begin, end - begin, n)
            staged(path, x)
            recover.publish(card, dict(**meta, pivots=pivots, sha256=recover.digest(path)))
            max_panels -= 1
        parent = recover.digest(card)
        panels.append((begin, array(path, n, end-begin), pivots))

    lu_card = out / "lu.json"
    if not lu_card.exists():
        if any(out.glob("inverse-*.json")):
            raise ValueError("Inverse without LU owner")
        staged(out / "primal.npy", solve(panels, rhs))
        staged(out / "dual.npy", solve(panels, loads, transpose=True))
    solution = {}
    for key in ("primal", "dual"):
        path = out / f"{key}.npy"
        array(path, n, 4)
        solution[key] = recover.digest(path)
    recover.publish(lu_card, dict(parent=parent, **solution))
    owner = recover.digest(lu_card)
    records = []
    for begin in range(0, n, SLAB):
        end = min(begin + SLAB, n)
        path = out / f"inverse-{begin:05}.npy"
        card = path.with_suffix(".json")
        if not card.exists():
            if (out / "columns-complete.json").exists():
                raise ValueError("Incomplete sealed inverse")
            if not max_slabs:
                return dict(phase="inverse", next_column=begin)
            require_space(out, n * (end-begin) * 16)
            units = np.zeros((n, end-begin), dtype="<c16")
            units[np.arange(begin, end), np.arange(end-begin)] = 1.
            staged(path, solve(panels, units))
            max_slabs -= 1
        array(path, n, end-begin)
        record = dict(owner=owner, begin=begin, end=end, sha256=recover.digest(path))
        recover.publish(card, record)
        records.append(record)
    if len(list(out.glob("inverse-*.json"))) != len(records):
        raise ValueError("Unexpected inverse column range")
    recover.publish(out / "columns-complete.json", dict(owner=owner, records=records))
    return dict(phase="columns-complete", n=n, digest=recover.digest(out / "columns-complete.json"))
