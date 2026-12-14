"""Nastran representation of the unit square under exact uniaxial traction."""

import hashlib
import json


def nastran_input(folder, fixture):
    geometry = json.loads((fixture / "case.json").read_bytes())["model"]["geometry"][1]
    sidecar = (fixture / geometry["sidecar"]["path"]).read_bytes()
    if hashlib.sha256(sidecar).hexdigest() != geometry["sidecar"]["sha256"]:
        raise ValueError("Unexpected Nastran chart mapping")
    # The chart uses the four original GRID identifiers and a positive z normal.
    # With mm, t, s, stress is in MPa and density in t/mm^3.
    deck = (
        b"GRID,10,,0.0,0.0,0.0\n"
        b"GRID,20,,1000.0,0.0,0.0\n"
        b"GRID,40,,1000.0,1000.0,0.0\n"
        b"GRID,99,,0.0,1000.0,0.0\n"
        b"CQUAD4,701,90,10,20,40,99,0.0\n"
        b"PSHELL,90,6,20.0\n"
        b"MAT1,6,0.0002,0.0001,0.0,5.0D-12\n"
    )
    geometry["deck"]["sha256"] = hashlib.sha256(deck).hexdigest()
    (folder / geometry["deck"]["path"]).write_bytes(deck)
    (folder / geometry["sidecar"]["path"]).write_bytes(sidecar)

    def imported(case):
        case["model"]["geometry"].append(geometry)

    return imported
