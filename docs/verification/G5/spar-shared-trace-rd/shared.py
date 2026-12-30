"""Construct an independent basis of global traces before lifting into the PG space."""

import json
import sys
from pathlib import Path

import numpy as np
from angle import remove
from assembled import verify
from interface import cancel, read


def eliminate(work, reverse):
    pivots = {}
    groups = [(i, n) for n in (1, 2, 3) for i in range(17 - n)]
    for i, n in groups[::-1] if reverse else groups:
        for col in read(work / f"{i}-{n}-{reverse}.common"):
            x = {k + 104 * i: val for k, val in col.items()}
            while x:
                j = max(x) if reverse else min(x)
                if j not in pivots:
                    pivots[j] = x
                    break
                x = cancel(x, pivots[j], j)
    if len(pivots) != 468:
        raise ValueError("unexpected dimension")
    # Reduce in reverse pivot order, retaining exact signed integers.
    reduced = {}
    for j, vector in reversed(pivots.items()):
        x = vector
        for k, old in reduced.items():
            if k in x:
                x = cancel(x, old, k)
        reduced[j] = x
    matrix = np.zeros((15 * 104 + 416, 468))
    for idx, x in enumerate(reduced.values()):
        scale = max(map(abs, x.values()))
        for j, val in x.items():
            matrix[j, idx] = val / scale
    q, r = np.linalg.qr(matrix, mode="reduced")
    stats = {
        "rank": len(pivots),
        "entries": sum(map(len, reduced.values())),
        "bits": max(abs(z).bit_length() for x in reduced.values() for z in x.values()),
        "condition": float(np.linalg.cond(r)),
    }
    return np.vstack([np.zeros((104, 468)), q]), stats


def lift(work, direction, method):
    trace, stats = method(work, direction)
    cores = []
    values = []
    for i in range(16):
        with np.load(work / f"{i}-{direction}.lift.npz") as data:
            cores.append(data["core"])
            target = data["target"]
            rhs = target @ trace[104 * i : 104 * i + target.shape[1]]
            values.append(data["right"] @ (rhs / data["s"][:, None]))
    x = np.vstack(values)
    x /= np.linalg.norm(x, axis=0)
    return np.stack(cores), x, stats


def blocks(cores, x, output):
    for i, core in enumerate(cores):
        ids = np.r_[246 * i : 246 * (i + 1), 3936:4404]
        t = np.column_stack([core, x[1270 * i : 1270 * (i + 1)]])
        if output is not None:
            np.savez(output / f"map{i}.npz", ids=ids, transform=t)
        yield ids, t


def trial(src, work, output, direction, method=eliminate):
    core, x, data = lift(work, direction, method)
    print(data, file=sys.stderr, flush=True)
    data["raw"] = verify(src, blocks(core, x, None))
    q, r = np.linalg.qr(remove(x, core), mode="reduced")
    data["shared_condition"] = float(np.linalg.cond(r))
    q = np.linalg.qr(remove(q, core), mode="reduced")[0]
    data["orthogonal"] = verify(src, blocks(core, q, output if not direction else None))
    return data


def compare(output, work, method=eliminate):
    def load(direction):
        if direction:
            core, x, _ = lift(work, direction, method)
            q = np.linalg.qr(remove(x, core), mode="reduced")[0]
            q = np.linalg.qr(remove(q, core), mode="reduced")[0]
            return core, q
        cores, qs = [], []
        for i in range(16):
            with np.load(output / f"map{i}.npz") as data:
                u = data["transform"]
                cores.append(u[:, :246])
                qs.append(u[:, 246:])
        return np.stack(cores), np.vstack(qs)

    a, x = load(0)
    b, y = load(1)
    e = remove(y, a)
    e -= x @ (x.T @ e)
    lower = float(np.linalg.norm(e, ord=2))
    separate = float(
        max(np.linalg.norm(v - u @ (u.T @ v), ord=2) for u, v in zip(a, b, strict=True))
    )
    return {"lower": lower, "upper": lower + separate, "separate": separate}


if __name__ == "__main__":
    src, work, output = map(Path, sys.argv[1:])
    results = [trial(src, work, output, i) for i in (0, 1)]
    angle = compare(output, work)
    verified = angle["upper"] <= 1e-6 and all(
        rec["raw"]["verified"] and rec["orthogonal"]["verified"] for rec in results
    )
    print(
        json.dumps(
            {"results": results, "angle": angle, "verified": verified}, indent=2, allow_nan=False
        )
    )
    raise SystemExit(not verified)
