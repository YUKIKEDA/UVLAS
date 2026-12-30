"""Exact rank by eliminating internal constraints before cutting any span interface."""

import json
import sys
from heapq import heappop, heappush
from pathlib import Path

from interface import cancel, read


def eliminate(columns, active):
    cols = list(columns)
    incidence = {}
    queue = []

    def attach(j):
        col = cols[j]
        if not col:
            return
        heappush(queue, (len(col), j))
        for k in col:
            incidence.setdefault(k, set()).add(j)

    def detach(j):
        for k in cols[j]:
            incidence[k].remove(j)

    for j in range(len(cols)):
        attach(j)
    rank = 0
    while queue:
        size, j = heappop(queue)
        col = cols[j]
        if len(col) != size:
            continue
        keys = [key for key in col if active(key)]
        if not keys:
            continue
        k = min(keys, key=lambda i: (len(incidence[i]), abs(col[i]).bit_length(), i))
        detach(j)
        cols[j] = {}
        for i in list(incidence[k]):
            detach(i)
            cols[i] = cancel(cols[i], col, k)
            attach(i)
        rank += 1
    return rank, [col for col in cols if col]


def rank(cols):
    return eliminate(cols, lambda _: True)[0]


def strip(folder, base, i):
    source = read(folder / f"{base}-{i}.full")
    assert len(source) == 1595
    offset = 81 * 16384 if base == "coupled" else 0

    def span(k):
        return k >= offset and (k - offset) // 1024 % 2 == 0

    internal, seams = eliminate(source, lambda k: not span(k))

    def side(k):
        return (k - offset) // 10240

    assert all(span(k) and side(k) in (i, i + 1) for col in seams for k in col)
    start, end = (
        rank([{k: x for k, x in col.items() if side(k) == p} for col in seams]) for p in (i, i + 1)
    )
    both = rank(seams)
    assert max(start, end) <= both <= start + end
    data = {
        "internal_rank": internal,
        "start_rank": start,
        "end_rank": end,
        "both_rank": both,
        "inside": 1595 - internal - both,
    }
    print(i, *data.values(), flush=True)
    return data, seams


def run(folder, base):
    bands = []
    edges = []
    for i in range(7 if base == "tail" else 16):
        record, cols = strip(folder, base, i)
        bands.append(record)
        edges.extend(cols)
    connected = rank(edges)
    free = sum(item["both_rank"] for item in bands) - connected
    inside = sum(item["inside"] for item in bands)
    result = {
        "bands": bands,
        "edge_rank": connected,
        "shared": free,
        "inside": inside,
        "total": free + inside,
    }
    assert result["total"] == (4962 if base == "tail" else 8050)
    (folder / f"{base}.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2])
