"""Export independently checked fixed-point inputs and expected bounds."""

import contextlib
import runpy
import sys
from fractions import Fraction
from pathlib import Path


def raw_columns(tool, paths, widths):
    # The extra mapping radius is already an integer multiple of the grid.
    # Keep the original rational center and half width until C++ ingestion.
    seen = {}
    for path in paths:
        rows = {}
        with Path(path).open() as source:
            for line in source:
                if not line.startswith("entry "):
                    continue
                _, key, center, width = line.split()
                j = int(key)
                column = rows.setdefault(j, [])
                i = len(column)
                delta = widths[i][j] - tool["enclose"](center, width)[1]
                if delta < 0:
                    raise ValueError("negative mapping contribution")
                column.append((center, Fraction(width) + Fraction(delta, tool["S"])))
        for j, column in rows.items():
            if j in seen or len(column) != len(widths):
                raise ValueError("invalid column")
            seen[j] = column
    if len(seen) != len(widths):
        raise ValueError("missing column")
    for j in range(len(widths)):
        for x, y in seen[j]:
            print(x, y)


if __name__ == "__main__":
    sys.set_int_max_str_digits(50000)
    columns = sys.argv[1] == "--columns"
    if columns:
        sys.argv.pop(1)
    tool = runpy.run_path(str(Path(__file__).with_name("original-matrix.py")))
    with contextlib.redirect_stdout(sys.stderr):
        a, w, c, u, packing = tool["read"](sys.argv[2:], int(sys.argv[1]), True)
        q, v = tool["compare"](a, w, c, u, packing)
    print(len(a), q)
    if columns:
        raw_columns(tool, sys.argv[2:], w)
    else:
        for row, widths in zip(a, w, strict=True):
            for x, y in zip(row, widths, strict=True):
                print(x, y)
    for x, y, z in zip(c, u, v, strict=True):
        print(x, y, z)
