"""Track and retain only equilibrated parents, adapting the next load step."""

import json
import os
import resource
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import curve
import numpy as np
import solve_trial
import stages
from balance_pair import LOAD, solve
from correct import Serial
from follow import acceptable, settle
from paired import add, pair, real, scatter, strip

PREVIOUS = Path(os.environ["JET_CURVE"])
RUN = Path(os.environ["JET_ADAPT"])


def evaluate(u, g, units):
    field = np.zeros((len(u), 2, 2))
    d = o = np.inf
    for i in range(7):
        v, det, orientation = strip((i, u))
        d = min(d, det)
        o = min(o, orientation)
        scatter(field, i, v)
    f = add(add(pair(g), field[:, 1]), pair(units / 128), True)
    r = add(field[:, 0], -f)
    info = {
        "det": d,
        "orientation": o,
        "load": float(np.linalg.norm(real(f))),
        "norm": float(np.linalg.norm(real(r))),
    }
    if units:
        info["residual"] = info["norm"] / info["load"]
    return r, real(f), info


def predict(pool, u, g, record):
    s = record["parent"]
    d = record["end"] - s
    assert 0 < d <= s and s + d <= 128
    zero, f, check = evaluate(u, g, s)
    record["base"] = check
    if not acceptable(check) or check["residual"] > 1e-10:
        return None, "parent invalid"
    h, _, linear = solve(pool, u, g, f * d / s, s / 128)
    record["linear_first"] = linear
    if linear[-1] > 1e-12:
        return None, "first tangent"
    forward, _, record["forward"] = evaluate(add(u, h), g, s + d)
    back, _, record["back"] = evaluate(add(u, -h), g, s - d)
    if not all(acceptable(record[k]) for k in ("forward", "back")):
        return None, "orientation"
    rhs = add(zero, -0.5 * add(forward, back))
    b, second = curve.solve_parent(rhs)
    record["linear_second"] = second
    if second[-1] > 1e-12:
        return None, "second tangent"
    return add(add(u, h), b), None


def next_trial(parent, step, accepted, corrections):
    if accepted:
        parent += step
        if parent == 128:
            return parent, 0, "full load"
        if corrections <= 4:
            step = min(16, 2 * step)
    elif step == 1:
        return parent, 0, "minimum increment"
    else:
        step //= 2
    return parent, min(step, 128 - parent), None


def save(summary):
    tmp = RUN / "progress.tmp"
    tmp.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    tmp.replace(RUN / "result.json")


def run(pool):
    start = perf_counter()
    parent = 8
    step = 4
    u = np.load(PREVIOUS / "solution.npy")
    g = np.load(LOAD / "solution.npz")["rhs"][84051:, 0].astype(float)
    assert json.loads((PREVIOUS / "correct.json").read_text())["status"] == "accepted"
    summary = {"parent": parent, "trials": []}
    for _ in range(128):
        record = {"parent": parent, "end": parent + step}
        summary["trials"].append(record)
        begin = perf_counter()
        guess, reason = predict(pool, u, g, record)
        boundary = perf_counter()
        record["predict_s"] = boundary - begin
        accepted = None
        if reason is None:
            reason, accepted = settle(pool, g, guess, record)
        record["correct_s"] = perf_counter() - boundary
        record["status"] = reason
        history = record.get("corrections", [])
        record["updates"] = len(history)
        record["line_candidates"] = sum(len(h["line"]) for h in history)
        record["predict_integrations"] = sum(key in record for key in ("base", "forward", "back"))
        if reason == "parent invalid":
            summary["stop"] = reason
        else:
            parent, step, stop = next_trial(parent, step, accepted is not None, len(history))
            if accepted is not None:
                u, _ = accepted
                np.save(RUN / f"state{parent}.npy", u)
            if stop is not None:
                summary["stop"] = stop
        summary["parent"] = parent
        record["peak_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        record["elapsed_s"] = perf_counter() - start
        save(summary)
        if "stop" in summary:
            return
    summary["stop"] = "trial limit"
    save(summary)


if __name__ == "__main__":
    with (
        patch.object(stages, "OUT", RUN),
        patch.object(solve_trial, "OUT", RUN),
        patch.object(curve, "OUT", RUN),
        patch.object(curve, "WORK", RUN),
    ):
        run(Serial())
