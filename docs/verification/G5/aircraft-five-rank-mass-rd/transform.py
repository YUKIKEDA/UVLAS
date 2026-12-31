"""Factor only private columns, then test the residual shared contribution."""

import json

import numpy as np
from maps import DIR, HITS, LIST, PANELS, SHARED, evaluate, metric
from scipy.linalg import solve_triangular


def inspect():
    n = len(SHARED)
    corners = []
    interactions = []
    diagonal = delta = power = 0.0
    storage = 0
    rows = 0
    velocity = np.cos(np.arange(1, 3 * len(HITS) + 1)).reshape(-1, 3) * 1e-4
    for k, ids in enumerate(LIST):
        order = np.argsort(HITS[ids] > 1, kind="stable")
        keys = ids[order]
        m = sum(HITS[keys] == 1)
        rows += m
        ix = np.searchsorted(SHARED, keys[m:])
        assert np.array_equal(SHARED[ix], keys[m:])
        r = np.load(DIR / f"r{k}.npy")
        # Solve Rii xi = yi - Ris xs without changing the shared coordinates.
        pair = r[:m]
        storage += pair.nbytes
        a = evaluate(*PANELS[k])[:, order]
        qi = solve_triangular(pair[:, :m], a[:, :m].T, trans="T").T if m else a[:, :0]
        qs = a[:, m:] - qi @ pair[:, m:]
        diagonal += np.linalg.norm(qi.T @ qi - np.eye(m), "fro") ** 2
        cross = np.zeros((m, n))
        cross[:, ix] = qi.T @ qs
        interactions.append(cross)
        block = np.zeros((len(ix), n))
        block[:, ix] = np.linalg.qr(qs, mode="r")
        corners.append(block)
        old = velocity[keys]
        truth = a @ old
        diff = qi @ (pair @ old) + qs @ old[m:] - truth
        delta += np.sum(diff**2)
        power += np.sum(truth**2)
    assert rows + n == 7476
    b = np.vstack(corners)
    root = np.linalg.qr(b, mode="r")
    shared = metric(root)
    use_global = not shared["passes"]
    factor = root if use_global else np.diag(np.linalg.norm(b, axis=0))
    normalized = solve_triangular(factor, b.T, trans="T").T
    edge = solve_triangular(factor, np.vstack(interactions).T, trans="T").T
    cross_error = np.linalg.norm(edge, "fro")
    minimum = shared["mass_min"] if not use_global else 1.0
    residual = np.linalg.norm(normalized.T @ normalized - np.eye(n), "fro") if use_global else 0.0
    error = np.sqrt(diagonal + 2 * cross_error**2 + residual**2)
    bound = (min(1.0, minimum) - error) / (1 + error)
    return {
        "private": int(rows),
        "shared": n,
        "remaining": shared,
        "global_qr": use_global,
        "local_bytes": storage,
        "common_bytes": factor.nbytes if use_global else n * 8,
        "private_error": np.sqrt(diagonal),
        "cross_error": cross_error,
        "shared_identity_error": residual if use_global else None,
        "deviation": error,
        "normalized_min_bound": bound,
        "speed_error": np.sqrt(delta / power),
        "vertical_work": power,
        "eligible": bool(bound > 1e-10),
    }


if __name__ == "__main__":
    print(json.dumps(inspect(), indent=2, allow_nan=False))
