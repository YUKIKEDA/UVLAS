"""Compare the two four-row refinement runs without relaxing restart compatibility."""

import argparse
import json
from pathlib import Path

from sweep_replay import inputs, read, require


def compare_four_rows(left, right, through):
    require(1 <= through <= 3, "checkpoint range")
    a, b = inputs(left), inputs(right)
    require(a[2:] == b[2:], "different execution limits")
    require(
        a[0] == "2c2616351a5a3b619e7f816edf7cca05176e77bd78bdb9eb3ad4848182a66881"
        and b[0] == "9c5d50fa1f94eb6a1e1feca4ea64aa4f65a99386e8b3468506909513683e9873",
        "expected the two pinned four-row Cases",
    )
    model = json.loads((left / "case.json").read_bytes())
    model["numerics"]["eigen"]["limits"]["maximum_order"] = 1028
    require(model == json.loads((right / "case.json").read_bytes()), "unexpected Case difference")
    si = json.loads((left / "source.si").read_bytes())
    si["source_sha256"] = b[0]
    require(si == json.loads((right / "source.si").read_bytes()), "unexpected SI difference")
    require(
        a[1] == "162298c6482ee11ad11d9f9ce7ca53fa5f1178674cfacacec819cfd5cc5a13aa"
        and b[1] == "4d1988b24a3d8711f09d5bdb2e3f0a10dc017fe1aac55ea04b8b6493c2bbd18a",
        "expected the two pinned SI documents",
    )
    prior = current = None
    for n in range(1, through + 1):
        prior = read(left, n, a[2:], prior)
        current = read(right, n, b[2:], current)
        differences = {key for key in prior[2] if prior[2][key] != current[2][key]}
        require(differences == {"algorithm"}, (n, differences))
        require(prior[1][3] == current[1][3], "iteration count")
        names = sorted(name for name in prior[0] if name.startswith("flutter_"))
        require(len(names) == 2 * n + 2, "payload count")
        for name in names:
            part = Path("history") / f"checkpoint-{n}" / f"chunk-{name}.bin"
            require((left / part).read_bytes() == (right / part).read_bytes(), (n, name))
        print(n, len(names), prior[1], current[1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("left", type=Path)
    parser.add_argument("right", type=Path)
    parser.add_argument("--through", type=int, required=True)
    args = parser.parse_args()
    compare_four_rows(args.left, args.right, args.through)
