"""Generate exact PG assembly for the second prescribed division."""

import sys
from pathlib import Path

from augment import source
from tail import generate


def wing(tail):
    if tail:
        s = generate()
        changes = [
            ("4 * length", "5 * length"),
            ("c * j / 4", "c * j / 5"),
            ("3*j,125", "12*j,625"),
            ("index < 28", "index < 35"),
        ]
        width = 5
    else:
        s = source(Path("../spar-global-rd/assembled.cpp"))
        changes = [
            ("4 * length", "6 * length"),
            ("c * j / 4", "c * j / 6"),
            ("Q(j, 24)", "Q(j, 36)"),
            ("index < 64", "index < 96"),
            ("if(j < 2)", "if(j == 1)"),
            ("if(cell.s!=(j==0 ? 3U : 0U))", "if(cell.s!=1 && cell.s!=2)"),
            ("8192", "16384"),
            ("cols[k][code]", "cols[k][8192*(cell.s-1)+code]"),
        ]
        width = 6
    changes += [
        ("index / 4, j = index % 4", f"index / {width}, j = index % {width}"),
        ("if (j < 3)", f"if (j < {width - 1})"),
        ("2 * index + 8", f"2 * index + {2 * width}"),
    ]
    for a, b in changes:
        if s.count(a) != 1 and a != "8192":
            raise ValueError(a)
        s = s.replace(a, b)
    return s


if __name__ == "__main__":
    raw = wing(bool(int(sys.argv[1])))
    print(raw.replace("index < 96", "index < (modular ? 96 : 28)"))
