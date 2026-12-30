"""Restrict the panel kernel to its web-root cell with either far condition."""

import sys
from heapq import heappop, heappush

from interface import cancel

CELL = 1 << 24


def run(free):
    boundary = 81 * 16384 + 30 * 1024
    heap = []
    rows = {}
    basis = []
    cols = []
    seen = []

    def attach(j):
        x = cols[j]
        active = False
        for k in x:
            if k < CELL:
                active = True
                rows.setdefault(k, set()).add(j)
        if active:
            heappush(heap, (len(x), j))
        elif x:
            basis.append({k - CELL: v for k, v in x.items()})
            cols[j] = {}

    def detach(j):
        for k in cols[j]:
            if k < CELL:
                rows[k].remove(j)

    for line in sys.stdin:
        if line.startswith("panel"):
            seen.append(int(line.split()[1]))
        else:
            words = iter(map(int, line.split()))
            cols.append(
                {
                    k: v
                    for k, v in zip(words, words, strict=True)
                    if not free or not boundary <= k < CELL
                }
            )
            attach(len(cols) - 1)
    assert seen == list(range(15))
    while heap:
        size, j = heappop(heap)
        x = cols[j]
        if size != len(x):
            continue
        k = min((i for i in x if i < CELL), key=lambda i: (len(rows[i]), abs(x[i]).bit_length(), i))
        detach(j)
        cols[j] = {}
        for i in tuple(rows[k]):
            detach(i)
            cols[i] = cancel(cols[i], x, k)
            attach(i)
    bank = {}
    for original in sorted(basis, key=len):
        x = original
        while x:
            k = min(x)
            if k not in bank:
                bank[k] = x
                break
            x = cancel(x, bank[k], k)
    for x in bank.values():
        print(*(s for p in x.items() for s in p))


if __name__ == "__main__":
    run(bool(int(sys.argv[1])))
