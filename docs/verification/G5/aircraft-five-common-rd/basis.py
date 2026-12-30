"""Retain all five panel traces in their own coordinates for integer matching."""

import sys
from fractions import Fraction
from pathlib import Path

path = Path(sys.argv[1])
main = path.stem == "coupled"
raw = path.read_text().split("using Mod =")[0].split("std::map<unsigned, Terms> basis;")[0]
a = raw.index("        if (i > 0 || support)")
b = raw.index("    // Local trace coefficient") if main else raw.index("    return cols;", a)
raw = (
    raw[:a]
    + """
        edge(512+j,s,false).add(cells[4*s],0,1,-1,0,1);
        edge(517+j,s,false).add(cells[4*s+3],0,1,1,0,1);
    }
"""
    + raw[b:]
)
template = Path("../spar-trace-coeff-rd/common.inc").read_text()
n = 16 if main else 7
for i in range(n - 1):
    ratio = Fraction(31 - i, 32 - i) if main else Fraction(67 - 3 * i, 70 - 3 * i)
    assert all(j != ratio * k for j in (1, 2, 3) for k in (1, 2, 3))
for old, new in [
    ("p < 4", "p < 5"),
    ("local(4 * row", "local(5 * row"),
    ("bank.size() != 1024", f"bank.size() != {1139 if main else 953}"),
    ("row == 15", f"row == {n - 1}"),
    ("p + 4 * end", "p + 5 * end"),
    ("i < 16", f"i < {n}"),
]:
    assert old in template
    template = template.replace(old, new)
if not main:
    template = (
        template.replace("16384 + 1024", "1024")
        .replace("{75, 1, 11250}", "{52500, 441, 12500000}")
        .replace("32 - row - end", "70 - 3 * (row + end)")
        .replace("32 - row", "70 - 3 * row")
    )
print("#include <fstream>")
print(raw)
print(template)
