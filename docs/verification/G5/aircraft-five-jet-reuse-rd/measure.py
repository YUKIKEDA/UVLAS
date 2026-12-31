"""Check each wing separately against the original action at both orders."""

import json
import os
from pathlib import Path

import numpy as np

OUT = Path(os.environ["JET_REUSE"])
TAIL = Path(os.environ["JET_TAIL"])
WING = Path(os.environ["JET_BOND"]) / "split"


def rel(x, y):
    return float(np.linalg.norm(x - y) / np.linalg.norm(y))


def assess(name, n):
    times = np.zeros(3)
    storage = 0
    f = 0
    w = 0
    same = True
    for i in range(n):
        with np.load(OUT / f"{name}{i}.npz") as data:
            times += np.r_[data["prepare"], data["times"]]
            storage += int(data["storage"])
            for kind in ("load", "work"):
                a, b = data[kind]

                # x87 long doubles have six bytes of indeterminate padding.
                def bits(z):
                    raw = np.asarray(z).tobytes()
                    if z.dtype.itemsize == 16:
                        return np.frombuffer(raw, dtype=np.uint8).reshape(-1, 16)[:, :10].tobytes()
                    return raw

                same = same and bits(a) == bits(b)
            f += data["load"][0]
            w += data["work"][0]
    assert storage == (410624 if name == "wing" else 143360) * 2400
    result = {"storage": storage, "components": len(f), "same": same, "seconds": times.tolist()}
    for order in (16, 18):
        refs = (
            [WING / f"{i}-{order}.npz" for i in range(n)]
            if name == "wing"
            else [TAIL / f"tail{order}.npz"]
        )
        force = 0
        work = 0
        for path in refs:
            with np.load(path) as data:
                force += data["load"]
                work += data["work"]
        result[order] = {"load": rel(f, force), "work": rel(w, work)}
    return result


if __name__ == "__main__":
    print(
        json.dumps(
            {"wing": assess("wing", 16), "tail": assess("tail", 7)}, indent=2, allow_nan=False
        )
    )
