"""Eliminate sparse columns of twenty patches, with all cut seams still present."""

import sys
from heapq import heappop, heappush

from interface import cancel


def run(start):
    cols = []
    seen = []
    for line in sys.stdin:
        if line.startswith("panel"):
            seen.append(int(line.split()[1]))
        else:
            words = iter(map(int, line.split()))
            cols.append(dict(zip(words, words, strict=True)))
    assert seen == list(range(start, start + 20))
    heap = []
    rows = {}

    def attach(j):
        if cols[j]:
            heappush(heap, (len(cols[j]), j))
            for k in cols[j]:
                rows.setdefault(k, set()).add(j)

    def detach(j):
        for k in cols[j]:
            rows[k].remove(j)

    for j in range(len(cols)):
        attach(j)
    rank = 0
    while heap:
        size, j = heappop(heap)
        x = cols[j]
        if len(x) != size:
            continue
        k = min(x, key=lambda i: (len(rows[i]), abs(x[i]).bit_length(), i))
        detach(j)
        cols[j] = {}
        for i in list(rows[k]):
            detach(i)
            cols[i] = cancel(cols[i], x, k)
            attach(i)
        rank += 1
    print(start, rank, sep=",")


if __name__ == "__main__":
    run(int(sys.argv[1]))
