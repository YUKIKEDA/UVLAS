"""Apply the earlier fixed-point basis construction to selected local columns."""

import json
import sys
import time

import numpy as np
from probe import WORK
from volume import extract


def basis(path):
    k, a = extract(path, 256)
    second_keys, b = extract(path, 448)
    assert np.array_equal(k, second_keys)
    assert np.isfinite(a).all() and np.isfinite(b).all()
    low, r = np.linalg.qr(a)
    high, s = np.linalg.qr(b)
    assert r.shape == s.shape == (a.shape[1], a.shape[1])
    coefficient = low.T @ high
    left = np.linalg.norm(low - high @ coefficient.T) / np.linalg.norm(low)
    right = np.linalg.norm(high - low @ coefficient) / np.linalg.norm(high)
    gram = np.max(abs(high.T @ high - np.eye(s.shape[0])))
    rec = {
        "rows": len(k),
        "cols": a.shape[1],
        "condition256": np.linalg.cond(r),
        "condition448": np.linalg.cond(s),
        "error256": left,
        "error448": right,
        "gram": gram,
    }
    np.savez(path.with_suffix(path.suffix + ".npz"), keys=k, q=high, r=s)
    return rec


if __name__ == "__main__":
    sys.set_int_max_str_digits(100000)
    base, part, start, step = sys.argv[1:]
    if part == "trace":
        while not (WORK / f"{base}-meta.json").read_text():
            time.sleep(5)
    for i in range(int(start), 80 if base == "coupled" else 35, int(step)):
        path = WORK / f"{base}.bin-{i}.{part}"
        result = basis(path)
        path.with_suffix("." + part + ".json").write_text(json.dumps(result, allow_nan=False))
        print(i, *result.values(), flush=True)
