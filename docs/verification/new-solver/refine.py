"""Separate the structural grid from the aerodynamic grid."""

import json

import numpy as np
from coupled import equilibrium

for structural, aero in [(2, 2), (2, 4), (2, 8), (2, 16), (1, 8), (4, 8)]:
    result = equilibrium(structural, 2 * structural, np.deg2rad(1.0), aero)
    print(json.dumps([structural, aero, result]), flush=True)
