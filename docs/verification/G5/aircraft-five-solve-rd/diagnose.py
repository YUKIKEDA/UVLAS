"""Diagnose reconstruction failure with an exact witness for the stored floats."""

import json

import numpy as np
from probe import WORK, load


def integer(v):
    # Every finite binary64 number times 2**1074 is an integer.
    p, q = float(v).as_integer_ratio()
    return p << (1075 - q.bit_length())


def norm(a):
    return max(
        sum(map(integer, abs(a.data[i:j])))
        for i, j in zip(a.indptr[:-1], a.indptr[1:], strict=True)
    )


def witness(a, z, norm_a=None):

    numerator = list(map(integer, z))
    rows = [0] * a.shape[0]
    max_sum = 0
    for j, x in enumerate(numerator):
        total = 0
        for k in range(a.indptr[j], a.indptr[j + 1]):
            y = integer(a.data[k])
            rows[a.indices[k]] += x * y
            total += abs(y)
        max_sum = max(max_sum, total)
    return (max_sum if norm_a is None else norm_a) * sum(map(abs, numerator)) // sum(map(abs, rows))


def row_type(key, base):
    if base == "coupled":
        if key >= 2**21:
            return "web"
        if key < 80 * 16384:
            return "bond"
        key -= 81 * 16384
    assert key >= 0
    side = key // 1024
    if side % 2:
        return "chord"
    return "fixed" if side < 10 else "span"


def relative(x, y):
    return np.max(abs(x - y)) / max(np.max(abs(x)), np.max(abs(y)))


def diagnose(base):
    a, b, selected = load(base)
    index, keys = np.loadtxt(WORK / f"{base}.keys", dtype=int).T
    assert np.array_equal(index, np.arange(a.shape[0]))
    groups = np.array([row_type(k, base) for k in keys])
    scale = np.maximum.reduceat(abs(a.data), a.indptr[:-1])
    result = {
        "min_col_max": scale.min(),
        "max_col_max": scale.max(),
        "row_groups": {s: int(sum(groups == s)) for s in np.unique(groups)},
    }
    reference = None
    for method in ["col", "mmd", "scale"]:
        case = WORK / f"{base}-{method}"
        record = json.loads(case.with_suffix(".json").read_text())
        result[method] = record
        if not record.get("finite"):
            continue
        with np.load(case.with_suffix(".npz")) as data:
            y, rhs, z, x, u = (data[k] for k in ("y", "rhs", "z", "x", "u"))
        if reference is None:
            reference = y
        m = a.copy()
        if method == "scale":
            m.data /= np.repeat(scale, np.diff(m.indptr))
        record["condition_lower"] = witness(m, z[:, 0])
        record["known_error"] = relative(x, y[:, 0])
        for j, name in enumerate(["known", "free"]):
            solution = y[:, j]
            diff = abs(a @ solution - rhs[:, j])
            total = abs(a) @ abs(solution) + abs(rhs[:, j])
            back = np.divide(diff, total, out=np.zeros_like(diff), where=total != 0)
            k = int(np.argmax(abs(solution)))
            record[name] = {
                "peak": abs(solution[k]),
                "column_id": int(selected[k]),
                "peak_scale": scale[k],
                "vs_col": relative(reference[:, j], solution),
                "absolute": diff.max(),
                "backward": back.max(),
                "row": int(keys[np.argmax(diff)]),
                "group_max": {s: diff[groups == s].max() for s in np.unique(groups)},
            }
        assert np.array_equal(np.column_stack((a @ x, -(b @ u))), rhs)
    return result


if __name__ == "__main__":
    for component in ["tail", "coupled"]:
        (WORK / f"{component}.json").write_text(
            json.dumps(diagnose(component), indent=2, allow_nan=False) + "\n"
        )
