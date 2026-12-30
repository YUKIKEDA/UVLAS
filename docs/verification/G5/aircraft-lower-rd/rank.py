"""Sparse integer elimination; no numerical threshold is used."""

import sys
from heapq import heappop, heappush

from interface import cancel


def rank(cols):
    byrow = {}
    heap = []

    def add(j, x):
        if x:
            heappush(heap, (len(x), j))
            for k in x:
                byrow.setdefault(k, set()).add(j)

    for j, x in enumerate(cols):
        add(j, x)
    count = 0
    while heap:
        size, i = heappop(heap)
        col = cols[i]
        if size != len(col):
            continue
        k = min(col, key=lambda key: (len(byrow[key]), abs(col[key]).bit_length(), key))
        for r in col:
            byrow[r].remove(i)
        cols[i] = {}
        count += 1
        for j in tuple(byrow[k]):
            x = cols[j]
            for r in x:
                byrow[r].remove(j)
            cols[j] = cancel(x, col, k)
            add(j, cols[j])
    return count


def run():
    cols = []
    local = []
    for line in sys.stdin:
        if line.startswith("panel"):
            _, j, n = line.split()
            local.append((int(j), int(n)))
        elif line.startswith("end"):
            _, *case = line.split()
            r = rank(cols)
            print(*case, sum(v for _, v in local), r, sep=",", flush=True)
            cols = []
            local = []
        else:
            words = iter(map(int, line.split()))
            cols.append(dict(zip(words, words, strict=True)))
    assert not cols and not local


if __name__ == "__main__":
    run()
