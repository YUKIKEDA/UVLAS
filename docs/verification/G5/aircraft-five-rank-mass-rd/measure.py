"""Prove an obstruction from each assembled member's principal subspace."""

import json
import sys

import numpy as np
from maps import DIR, HITS, LIST, MEMBERS, PANELS, START, evaluate, metric


def prepare(k):
    a = evaluate(*PANELS[k])
    ids = LIST[k]
    assert a.shape[1] == len(ids)
    order = np.argsort(HITS[ids] > 1, kind="stable")
    r = np.linalg.qr(a[:, order], mode="r")
    np.save(DIR / f"r{k}.npy", r)
    return metric(a[:, :224])


def piece(m):
    rows = []
    for k, ids in enumerate(LIST):
        if not np.any((ids >= START[m]) & (ids < START[m + 1])):
            continue
        order = np.argsort(HITS[ids] > 1, kind="stable")
        keys = ids[order]
        selected = (keys >= START[m]) & (keys < START[m + 1])
        r = np.load(DIR / f"r{k}.npy")
        block = np.zeros((len(r), START[m + 1] - START[m]))
        block[:, keys[selected] - START[m]] = r[:, selected]
        rows.append(block)
    return metric(np.linalg.qr(np.vstack(rows), mode="r"))


if __name__ == "__main__":
    name = sys.argv[1]
    values = (
        [prepare(i) for i in range(len(LIST))]
        if name == "panels"
        else [piece(i) for i in range(len(MEMBERS))]
    )
    print(json.dumps(values, indent=2, allow_nan=False))
