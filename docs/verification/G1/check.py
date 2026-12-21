"""Compare independently iterated plate equilibria. Read only C++ observations."""

import json
import sys
from pathlib import Path

import numpy as np
import scipy
from coupled import equilibrium

reference = equilibrium(2, 4, np.deg2rad(1.0), 4)
product = json.loads(Path(sys.argv[1]).read_bytes())
if [product[k] for k in ("structure", "aero", "order", "spacing", "edge_velocity", "status")] != [
    2,
    4,
    5,
    "cosine",
    "prescribed",
    "ok",
]:
    raise ValueError("wrong configuration")
errors = {}
for key, limit in {
    "tip_m": 1e-9,
    "force_N": 1e-6,
    "moment_Nm": 1e-6,
    "reaction_N": 1e-6,
    "support_Nm": 1e-6,
    "energy_J": 1e-8,
}.items():
    x, y = np.array(product[key]), np.array(reference[key])
    if x.shape != y.shape or not np.max(np.abs(x - y)) <= limit:
        raise ArithmeticError((key, x, y, limit))
    errors[key] = float(np.max(np.abs(x - y)))
for result in (reference, product):
    if not 0 <= result["force_residual_N"] < 1e-7 or not 0 <= result["flow_residual_m_s"] < 1e-11:
        raise ArithmeticError(result)
print(
    json.dumps(
        {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "product": product,
            "reference": reference,
            "absolute_max": errors,
        },
        indent=2,
        allow_nan=False,
    )
)
