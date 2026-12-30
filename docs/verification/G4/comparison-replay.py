"""Export independently checked fixed-point inputs and expected bounds."""

import contextlib
import runpy
import sys
from pathlib import Path

if __name__ == "__main__":
    sys.set_int_max_str_digits(50000)
    tool = runpy.run_path(str(Path(__file__).with_name("original-matrix.py")))
    with contextlib.redirect_stdout(sys.stderr):
        a, w, c, u, packing = tool["read"](sys.argv[2:], int(sys.argv[1]), True)
        q, v = tool["compare"](a, w, c, u, packing)
    print(len(a), q)
    for row, widths in zip(a, w, strict=True):
        for x, y in zip(row, widths, strict=True):
            print(x, y)
    for x, y, z in zip(c, u, v, strict=True):
        print(x, y, z)
