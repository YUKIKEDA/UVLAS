"""Compare direct, reversed and split dot products along the displacement chain only."""

import inspect
import json
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal, localcontext
from time import perf_counter

import actual
import numpy as np
from actual import R
from diagnose import OUT, STEP
from measure import rel
from pressure import LOAD
from recover import INSIDE, S, local


def exact(v):
    return Decimal(np.format_float_scientific(R(v), precision=45, unique=False))


def audit(a, b, c):
    with localcontext() as ctx:
        ctx.prec = 80
        worst = 0.0
        for i in (0, len(a) // 2, len(a) - 1):
            x = [exact(t) for t in a[i]]
            for j, y in enumerate(b.T):
                terms = [w * exact(v) for w, v in zip(x, y, strict=True)]
                scale = sum(map(abs, terms))
                diff = abs(sum(terms) - exact(c[i, j]))
                if scale:
                    worst = max(worst, float(diff / scale))
                else:
                    assert diff == 0
        return worst


@np.errstate(under="raise", over="raise", invalid="raise")
def parts(a, axis):
    r = a.astype(R)
    level = np.frexp(np.max(abs(r), axis=axis, keepdims=True))[1]
    result = []
    for _ in range(5):
        level -= 20
        integer = np.rint(np.ldexp(r, -level))
        assert np.max(abs(integer)) <= 2**20
        piece = np.ldexp(integer, level)
        r -= piece
        result.append(piece.astype(float))
    return result, float(np.max(abs(r))), int(level.min()), int(level.max()) + 80


def evaluate(job):
    row, u, mode = job
    stats = [0.0, 0.0]

    def multiply(a, b, *, test):
        shape = (*a.shape[:-1], b.shape[1])
        a = a.reshape(-1, len(b))
        assert len(b) <= 1110
        if mode == "split":
            x, r, lo_a, hi_a = parts(a, 1)
            y, s, lo_b, hi_b = parts(b, 0)
            if len(stats) == 2:
                stats.extend([lo_a + lo_b, hi_a + hi_b + 51])
            stats[2] = min(stats[2], lo_a + lo_b)
            stats[3] = max(stats[3], hi_a + hi_b + 51)
            assert stats[2] >= -1022 and stats[3] < 1024
            stats[1] = max(stats[1], r, s)
            acc = np.zeros((len(a), b.shape[1]), dtype=R)
            for order in range(8, -1, -1):
                for j in range(max(0, order - 4), min(order + 1, 5)):
                    acc += x[j] @ y[order - j]
        elif mode == "reverse":
            acc = a[:, ::-1] @ b[::-1]
        else:
            acc = a @ b
        if test:
            stats[0] = max(stats[0], audit(a, b, acc))
        return acc.reshape(shape)

    # Keep the geometry, constitutive law and entire adjoint exactly as evaluated before.
    text = inspect.getsource(actual.strip)
    expr = "t @ np.r_[u[local(row)], u[:S]].reshape(-1, 3).astype(R)"
    assert text.count(expr) == 1 and text.count("phi @ state[sl]") == 1
    text = text.replace(expr, "multiply(t," + expr[4:] + ",test=True)")
    text = text.replace("phi @ state[sl]", "multiply(phi,state[sl],test=(p==0 and cell==0))")
    scope = dict(vars(actual), multiply=multiply)
    exec(text, scope)
    f, d, o = scope["strip"]((row, u))
    assert min(d, o) > 0
    return f, stats


def run(pool):
    history = json.loads((OUT / "result.json").read_text())
    k = sum("alpha" in r for r in history["steps"]) - 1
    u = np.load(OUT / f"state{k}.npy")
    gravity = np.load(LOAD / "solution.npz")["rhs"][84051:, 0].astype(float)
    records = {}
    saved = {}
    for mode in ("direct", "reverse", "split"):
        f = np.zeros((len(u), 2), dtype=R)
        start = perf_counter()
        stat = []
        for i, (part, stats) in enumerate(pool.map(evaluate, [(j, u, mode) for j in range(7)])):
            f[local(i)] = part[:INSIDE]
            f[:S] += part[INSIDE:]
            stat.append(stats)
        load = STEP * (gravity + f[:, 1])
        saved[mode] = f[:, 0] - load
        records[mode] = {
            "checks": stat,
            "relative": rel(f[:, 0], load),
            "elapsed_s": perf_counter() - start,
        }
    for key in ("direct", "reverse"):
        records[key]["difference_from_split"] = float(
            np.linalg.norm(saved[key] - saved["split"]) / np.linalg.norm(load)
        )
    records["direct"]["difference_from_reverse"] = float(
        np.linalg.norm(saved["direct"] - saved["reverse"]) / np.linalg.norm(load)
    )
    print(json.dumps(records, indent=2, allow_nan=False))


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as workers:
        run(workers)
