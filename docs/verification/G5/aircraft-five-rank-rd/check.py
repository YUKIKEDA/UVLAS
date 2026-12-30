"""Compare a zero extension and an unrestricted tip on the first three spans."""

import json
import sys
from pathlib import Path

from audit import bounds
from interface import read
from sample import points


def run(work):
    data, checks = points()
    closed, open_end = (bounds(data, read(work / f"cell{i}.dat")) for i in range(2))
    return {"geometry": checks, "fixed": closed, "open": open_end}


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=2))
