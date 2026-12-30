"""Reduce the selected volume and injected boundary columns by sparsity."""

import json
import sys
from pathlib import Path

import numpy as np
from interface import read
from match import accept
from reduce_strip import eliminate, rank


def words(row):
    items = iter(map(int, row.split()))
    return dict(zip(items, items, strict=True))


def run(trial, common, base, i):
    folder = common / "sparse" / base
    main = base == "coupled"
    tip = i == (15 if main else 6)
    counts = np.loadtxt(common / f"{base}.count", dtype=int)
    selected = np.fromfile(trial / f"{base}.bin", dtype="<u8", count=25520 if main else 11165)
    data, ends = (folder / f"{i}.raw").read_text().split("trace\n")
    rows = data.splitlines()
    start = 0
    keep = []
    for j in range(5 * i, 5 * i + 5):
        ids = selected[selected // 1024 == j] % 1024
        assert ids.max() < counts[j]
        keep.extend(words(rows[start + int(k)]) for k in ids)
        start += counts[j]
    assert start == len(rows) and len(keep) == 1595
    edge = (16384 if main else 0) + 512 * 1024
    first, seams = eliminate(keep, lambda k: k < edge)
    assert first == (648 if main else 400)
    extra = [words(row) for row in ends.splitlines()]
    assert len(extra) == (650 if tip else 260)
    second, vectors = eliminate(seams + extra, lambda k: k < 600000)
    basis = [{k - 600000: x for k, x in row.items()} for row in vectors]
    assert all(min(row) >= 0 for row in basis)
    bank = {}
    basis = [row for row in sorted(basis, key=len) if accept(bank, row, False)]
    assert rank(seams) == (491 if main else 553)
    assert second + len(basis) == (491 if main else 553) + len(extra)
    if base == "tail" and i == 0:
        old = read(common / base / "0.basis")
        assert len(basis) == len(old) == rank(basis + old)
        assert not any(accept(bank, row, False) for row in old)
    with (folder / f"{i}.basis").open("w") as out:
        for row in basis:
            print(" ".join(f"{k} {x}" for k, x in sorted(row.items())), file=out)
    report = [
        i,
        first,
        second,
        len(basis),
        max(abs(v).bit_length() for row in basis for v in row.values()),
    ]
    print(base, *report, flush=True)
    (folder / f"{i}.json").write_text(json.dumps(report) + "\n")


if __name__ == "__main__":
    sys.set_int_max_str_digits(100000)
    trial, common, start, step = sys.argv[1:]
    for k in range(int(start), 23, int(step)):
        run(Path(trial), Path(common), "tail" if k < 7 else "coupled", k if k < 7 else k - 7)
