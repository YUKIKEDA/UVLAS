"""Check admission margins and the repeated preparation diagnostics, not runtime speed."""

from pathlib import Path

root = Path(__file__).parent
lines = (root / "reuse.log").read_text().splitlines()
before = [
    int(x.split()[2])
    for x in (root / "partition.log").read_text().splitlines()
    if x.startswith("BEFORE ") and int(x.split()[2]) < 2**26
]
assert len(before) == 3
modes = {}
for line in lines:
    if line in ("orig", "reuse"):
        group = modes[line] = {}
    elif " RESULT " in line:
        key, _, planned, actual, length, *values = line.split()
        assert key not in group
        group[key] = (int(planned), int(actual), int(length), values)
for key, left in zip(("nastran", "gmsh", "parametric"), before, strict=True):
    a, b, n, base = modes["orig"][key]
    c, d, m, result = modes["reuse"][key]
    assert n == m == 5408 and base == result
    assert a - c == b - d == 8 * n
    assert c > left
    print(key, "shortfall (B)", a - left, c - left)
