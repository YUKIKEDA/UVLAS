"""Eliminate interface equality on one to three strips before global selection."""

import hashlib
import json
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from interface import cancel, read
from volume import extract

P = 2147483647
WIDTH = 130
MARK = 4096


@lru_cache
def data(path):
    return read(path)


def system(folder, start, n, last, reverse):
    bank = {}
    expressions = []
    for i in range(n):
        tip = start + i == last
        for column in data(folder / f"{start + i}.basis"):
            x = {}
            for key, value in column.items():
                if key < WIDTH:
                    x[WIDTH * i + key] = value
                else:
                    if not tip:
                        x[WIDTH * i + key] = -value
                    x[MARK + WIDTH * (i - 1) + key] = value
            while True:
                active = [k for k in x if k < MARK]
                if not active:
                    assert x
                    expressions.append({k - MARK: v for k, v in x.items()})
                    break
                k = max(active) if reverse else min(active)
                if k not in bank:
                    bank[k] = x
                    break
                x = cancel(x, bank[k], k)
    return expressions


def accept(bank, terms, reverse):
    x = {k: v % P for k, v in terms.items() if v % P}
    while x:
        k = max(x) if reverse else min(x)
        if k not in bank:
            inverse = pow(x[k], -1, P)
            bank[k] = {j: v * inverse % P for j, v in x.items()}
            return True
        v = x[k]
        for j, w in bank[k].items():
            value = (x.get(j, 0) - v * w) % P
            if value:
                x[j] = value
            else:
                x.pop(j, None)
    return False


def run(folder, n, order):
    sys.set_int_max_str_digits(100000)
    path = folder / f"chosen{order}.txt"
    bank = {}
    spans = []
    groups = [(i, m) for m in (1, 2, 3) for i in range(n + 1 - m)]
    with path.open("w") as f:
        for start, m in groups[::-1] if order else groups:
            expressions = system(folder, start, m, n - 1, order)
            before = len(bank)
            for terms in expressions:
                column = {k + WIDTH * start: v for k, v in sorted(terms.items())}
                if accept(bank, column, order):
                    print(" ".join(f"{k} {v}" for k, v in column.items()), file=f)
            spans.append([start, m, len(expressions), len(bank) - before])
            print(*spans[-1], flush=True)
    summary = {
        "rank": len(bank),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "spans": spans,
    }
    if len(bank) == (754 if n == 16 else 468):
        keys, mat = extract(path, 768)
        full = np.zeros((WIDTH * (n + 3), len(bank)))
        full[keys] = mat
        q, r = np.linalg.qr(full, mode="reduced")
        summary["condition"] = np.linalg.cond(r)
        np.save(folder / f"trace{order}.npy", np.vstack((np.zeros((WIDTH, len(bank))), q)))
    (folder / f"support{order}.json").write_text(
        json.dumps(summary, allow_nan=False, indent=2) + "\n"
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
