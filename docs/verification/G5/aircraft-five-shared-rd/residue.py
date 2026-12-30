"""Read primitive columns and order rows by interior, initial and final edge."""

import sys
from pathlib import Path

from interface import read


def run(base):
    offset = 81 * 16384 if base == "coupled" else 0
    for i in range(16 if offset else 7):
        inputs = read(Path(sys.argv[1]) / f"{base}-{i}.full")
        assert len(inputs) == 1595
        for col in inputs:
            out = []
            for k, v in col.items():
                if k < offset or (k - offset) // 1024 % 2:
                    u = k
                else:
                    edge = (k - offset) // 10240 - i
                    assert edge in (0, 1)
                    u = (2 + edge) * 10**6 + (k - offset) % 10240
                x = v % 2147483647
                if x:
                    out.extend((str(u), str(x)))
            print(" ".join(out))


if __name__ == "__main__":
    run(sys.argv[2])
