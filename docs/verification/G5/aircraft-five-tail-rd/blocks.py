"""Check each wing separately in the stored full vectors with the original tolerance."""

import json
import sys
from pathlib import Path

import numpy as np


def inspect_blocks(dest):
    main = json.loads(Path("../aircraft-five-assembly-rd/result.json").read_text())
    tail = json.loads((dest / "tail.json").read_text())
    direct = np.array([sum(main["reference"]), tail["direct"][0][1][1]])
    with np.load(dest / "vectors.npz") as data:
        u, v = data["u"], data["v"]
    assert u.shape == v.shape == (98937,)
    parts = np.array([u[:84051] @ v[:84051], u[84051:] @ v[84051:]])
    limit = 1e-9 + 1e-5 * abs(direct)
    ratio = abs(parts - direct) / limit
    missing = abs(direct) / limit
    assert max(ratio) <= 1 and min(missing) > 1
    return {
        "work": parts.tolist(),
        "direct": direct.tolist(),
        "ratio": ratio.tolist(),
        "omitted": missing.tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(inspect_blocks(Path(sys.argv[1])), indent=2, allow_nan=False))
