"""Gather every transformation column and re-evaluate its original trace equations."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from traces import entries, traces


def assemble(work):
    local = []
    rest = []
    blocks = []
    offsets = [0]
    for row in range(16):
        with np.load(work / f"strip{row}.npz") as data:
            local.append(data["core"])
            rest.append(data["rest"])
            offsets.append(offsets[-1] + rest[-1].shape[1])
    first = sum(a.shape[1] for a in local)
    overlap = np.zeros((offsets[-1], 4404 - first))
    index = 0
    for length in (2, 3):
        for row in range(17 - length):
            m = np.load(work / f"{length}-{row}.npy")
            overlap[offsets[row] : offsets[row + length], index : index + m.shape[1]] = m
            index += m.shape[1]
    if index + first != 4404:
        raise ValueError("column count")
    cursor = 0
    for i in range(16):
        values = overlap[offsets[i] : offsets[i + 1]]
        active = np.any(values != 0, axis=0)
        ids = np.r_[cursor : cursor + local[i].shape[1], first + np.flatnonzero(active)]
        transform = np.column_stack([local[i], rest[i] @ values[:, active]])
        cursor += local[i].shape[1]
        blocks.append((ids, transform))
        np.savez(work / f"map{i}.npz", ids=ids, transform=transform)
    return blocks


def sparse(matrix, ids):
    i, j = np.nonzero(matrix)
    return coo_matrix((matrix[i, j], (i, ids[j])), shape=(len(matrix), 4404)).tocsr()


def norm(a):
    return float(np.max(abs(a)))


def verify(work, blocks):
    gram = np.zeros((4404, 4404))
    seam = chord = root = bond = 0.0
    pending = None
    size = 0
    for i, (ids, u) in enumerate(blocks):
        a, b, t = traces(work, i)
        gram[np.ix_(ids, ids)] += u.T @ u
        size += u.nbytes + ids.nbytes
        n = a.shape[0]
        # Identify the packed rows of the three chord seams by comparing their labels.
        labels = set()
        for p in range(4):
            with np.load(work / f"{4 * i + p}.npz") as field:
                labels.update(r for _, r, _ in entries(i, p, field["keys"]) if r < 20480)
        if len(labels) != n:
            raise ValueError("constraint rows")
        cut = sum(r < 3072 for r in labels)
        residual = a @ u
        chord = max(chord, norm(residual[:cut]))
        bond = max(bond, norm(residual[cut:]))
        if i:
            seam = max(seam, norm(pending + sparse(b @ u, ids)))
        else:
            root = norm(b @ u)
        pending = sparse(t @ u, ids)
        print(i, size, root, chord, seam, bond, file=sys.stderr, flush=True)
    values = np.linalg.eigvalsh(gram)
    if values[0] <= 0:
        raise ValueError("nonpositive Gram")
    condition = float(np.sqrt(values[-1] / values[0]))
    unit = norm(gram.diagonal() - 1)
    return {
        "count": len(gram),
        "bytes": size,
        "root": root,
        "chord": chord,
        "seam": seam,
        "bond": bond,
        "unit": unit,
        "extremes": np.sqrt(values[[0, -1]]).tolist(),
        "condition": condition,
        "verified": condition <= 1e8 and max(root, chord, seam, bond, unit) <= 1e-9,
    }


if __name__ == "__main__":
    work = Path(sys.argv[1])
    result = verify(work, assemble(work))
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not result["verified"])
