"""Build the shared row intervals in the same column order as the factor plan."""

import json
from pathlib import Path

import numpy as np
from storage import strips


def decode(pairs):
    return np.concatenate([np.arange(a, b, dtype=np.int64) for a, b in pairs])


def count():
    data = json.loads(Path("result.json").read_text())
    n = data["n"]
    group = np.empty(n, dtype=np.int64)
    columns = np.zeros((3, n + 1), dtype=np.int64)
    intervals = []
    offsets = [0]
    i = 0
    for sizes in strips():
        order = sorted(sizes, key=lambda a: (a[1], -a[0]))
        # Independently expand each wing's strip incidences into scalar ordinals.
        masks = np.repeat(
            [sum(1 << j for j in range(a, b + 1)) for a, b in order], [sizes[p] for p in order]
        )
        base = i
        for key in order:
            a, b = key
            row = base
            pairs = []
            for x, y in order:
                stop = row + sizes[x, y]
                if not (y < a or b < x):
                    if pairs and pairs[-1][1] == row:
                        pairs[-1][1] = stop
                    else:
                        pairs.append([row, stop])
                row = stop
            group[i : i + sizes[key]] = len(offsets) - 1
            intervals.extend(pairs)
            offsets.append(len(intervals))
            for j in range(i, i + sizes[key]):
                # Count complete column, lower part and upper part, including both diagonals.
                full = sum(v - u for u, v in pairs)
                lower = sum(max(0, v - max(j, u)) for u, v in pairs)
                upper = sum(max(0, min(j + 1, v) - u) for u, v in pairs)
                columns[:, j + 1] = columns[:, j] + [full, lower, upper]
            i += sizes[key]
        assert i == base + len(masks)
        # Reuse one independent list for consecutive identical masks.
        begin = base
        while begin < i:
            mask = masks[begin - base]
            end = begin + 1
            while end < i and masks[end - base] == mask:
                end += 1
            ref = base + np.flatnonzero(masks & mask)
            idx = group[begin]
            assert np.all(group[begin:end] == idx)
            pairs = intervals[offsets[idx] : offsets[idx + 1]]
            assert np.array_equal(decode(pairs), ref)
            if begin == 0:
                assert not np.array_equal(decode([[pairs[0][0] + 1, pairs[0][1]], *pairs[1:]]), ref)
            ids = np.arange(begin, end)
            split = np.searchsorted(ref, ids)
            assert np.array_equal(ref[split], ids)
            sizes_check = np.stack([np.full(len(ids), len(ref)), len(ref) - split, split + 1])
            assert np.array_equal(np.diff(columns[:, begin : end + 1]), sizes_check)
            begin = end
    assert i == n and columns[0, -1] == data["entries"]
    assert columns[1, -1] == columns[2, -1] and columns[1, -1] * 2 == data["entries"] + n
    sizes = {
        "group": group.nbytes,
        "starts": columns.nbytes,
        "ranges": np.array(intervals, dtype=np.int64).nbytes,
        "offsets": np.array(offsets, dtype=np.int64).nbytes,
        "permutations": 2 * 8 * n,
    }
    values = 8 * (4 * data["entries"] + n)
    lift = data["filled"]["lift"]
    total = sum(sizes.values()) + values + lift
    return {
        "groups": len(offsets) - 1,
        "intervals": len(intervals),
        "entries": columns[:, -1].tolist(),
        "indices": sizes,
        "values": values,
        "lift": lift,
        "total": total,
        "left48": 48 * 2**30 - total,
        "left24": 24 * 2**30 - total,
    }


if __name__ == "__main__":
    print(json.dumps(count(), indent=2, allow_nan=False))
