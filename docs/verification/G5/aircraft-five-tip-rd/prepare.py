"""Use the same 448-bit strip rows before scaling or conversion to double."""

import sys
from pathlib import Path

from weak import fixed

rows, chord, _ = fixed(Path(sys.argv[1]), "tail", 6)
for end, count in [(chord, 400), (len(rows), 827)]:
    with (Path(sys.argv[2]) / f"{count}.rows").open("w") as f:
        for row in rows[:end]:
            text = []
            for i, x in row.items():
                if x:
                    text.extend((str(i), str(x)))
            print(" ".join(text), file=f)
