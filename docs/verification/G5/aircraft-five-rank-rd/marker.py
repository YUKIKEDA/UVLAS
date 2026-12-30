"""Write the exact polynomial remainders on the web root trace."""

import sys
from pathlib import Path

from curve import term


def emit(path):
    keys = set(range(5))
    with path.open() as f:
        for line in f:
            if not line.startswith("panel"):
                keys.update(k - (1 << 24) for k in map(int, line.split()[::2]) if k >= 1 << 24)
    for key in sorted(keys):
        for (i, j), q in term(key).terms():
            assert i < 4 and j < 64
            print(key, 64 * i + j, *q.as_numer_denom())


if __name__ == "__main__":
    emit(Path(sys.argv[1]) / "root.dat")
