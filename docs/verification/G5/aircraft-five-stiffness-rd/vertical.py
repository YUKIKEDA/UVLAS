"""Reuse the three-way virtual-work check on all clipped vertical panels."""

import inspect
import sys
from importlib.util import module_from_spec, spec_from_file_location
from unittest.mock import patch

import direct_field
import mapped
import numpy as np
import upper
from elastic import save
from exterior import shapes, states
from join import members
from tensor import slots


def load(name, path):
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def surface():
    text = inspect.getsource(upper.surface)
    assert text.count("4 * a") == 2
    namespace = dict(vars(upper), shapes=shapes)
    exec(text.replace("4 * a", "5 * a"), namespace)
    return namespace["surface"]


def run():
    law = load("vertical_law", "../wing-web-action-rd/assemble.py")
    with patch.dict(sys.modules, assemble=law):
        test = load("vertical_actions", "../wing-total-action-rd/main.py")
    test.surface = surface()
    u, q, reduce = states()
    table = {}
    count = 0
    for m in members():
        table[m] = count + slots(m.count)
        count = table[m].max() + 1
    assert count == 7476
    k = np.arange(1, 22429).reshape(-1, 3)
    z = np.column_stack([1e-9 * np.sin(k), 1e-4 * np.cos(k)])
    external = np.zeros((len(q), 5))
    internal = np.zeros((count, 15))
    reference = np.zeros((3, 3))
    minimum = np.inf
    with (
        patch.object(mapped, "numbering", lambda: table),
        patch.object(direct_field, "numbering", lambda: table),
    ):
        for m in table:
            for i in range(m.count):
                direct, _, det, _ = test.panel(
                    m, i, None, q, z, external=external, internal=internal
                )
                reference += direct
                minimum = min(minimum, det)
    increments = np.zeros((84051, 2))
    increments[:61623, 0] = u
    increments[61623:, 1] = z[:, 3:].ravel()
    vectors = np.vstack([reduce(external), internal.reshape(-1, 5)])
    work = test.project(increments, vectors)[:, 1:]
    ref = reference[:, 1:]
    ratio = abs(work - ref) / (1e-9 + 1e-5 * abs(ref))
    loads = np.column_stack([vectors[:, 0], vectors[:, 1] + vectors[:, 2]])
    passed = save(
        "vertical",
        increments.sum(axis=1),
        loads,
        ref[2],
        minimum,
        individual=work,
        direct_parts=ref,
        individual_ratio=ratio,
    )
    return passed and ratio.max() <= 1


if __name__ == "__main__":
    raise SystemExit(not run())
