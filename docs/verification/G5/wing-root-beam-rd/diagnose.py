"""Compare the order, shapes and raw fields in two independent driver runs."""

import hashlib
import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

import action
import assembled_action
import wing


def gather(mode, work, out, casepath):
    captured = []
    base = action.apply

    def digest(a):
        return hashlib.sha256(a.tobytes()).hexdigest()

    def local(g, m, series, q):
        value = base(g, m, series, q)
        # The skin-only comparison calls the first span twice for a negative control.
        if (
            mode == "skin"
            and not g.row[0]
            and captured
            and captured[-1]["grid"] == [digest(g.t), digest(g.w)]
        ):
            return value
        captured.append(
            {
                "grid": [digest(g.t), digest(g.w)],
                "layout": [[a.shape, a.strides] for a in (g.shape, m.grad, q, value[0])],
                "shape": digest(g.shape),
                "motion": digest(q),
                "gradient": digest(m.grad),
                "action": digest(value[0]),
            }
        )
        return value

    class Done(Exception):
        pass

    def stop(q, d, *_):
        with (out / f"{mode}.json").open("w") as stream:
            json.dump({"samples": captured, "q": digest(q), "d": digest(d)}, stream)
        raise Done

    with patch.object(action, "apply", local), patch.object(action, "projected", stop):
        try:
            if mode == "skin":
                assembled_action.run(work, out)
            else:
                wing.run(work, out, casepath, out / "nodal")
        except Done:
            return
    raise ValueError("no projection")


def review(out):
    a, b = (json.loads((out / f"{name}.json").read_text()) for name in ("skin", "joint"))
    errors = {}
    for key in a["samples"][0]:
        errors[key] = [
            i
            for i, (x, y) in enumerate(zip(a["samples"], b["samples"], strict=True))
            if x[key] != y[key]
        ]
    return {
        "regions": len(a["samples"]),
        "differences": errors,
        "projected_input_equal": a["q"] == b["q"],
        "projected_action_equal": a["d"] == b["d"],
    }


if __name__ == "__main__":
    assert os.environ["OPENBLAS_NUM_THREADS"] == os.environ["OMP_NUM_THREADS"] == "1"
    if sys.argv[1] == "compare":
        print(json.dumps(review(Path(sys.argv[2])), indent=2))
    else:
        gather(sys.argv[1], *map(Path, sys.argv[2:]))
