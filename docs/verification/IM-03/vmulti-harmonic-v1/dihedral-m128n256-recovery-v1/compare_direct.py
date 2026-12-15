"""Direct five-degree comparison. A resolved grid is not a spatial limit."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
PRODUCT = HERE.parent / "dihedral-m64-positive-observations-v1/formal-product-observations.json"
PRODUCT_SHA = "19dff44a2f9f653a450d602140f58515a07717dcd89eb6426c191e1f20494029"
COARSE = HERE.parent / "dihedral-m64-even-chord-v1/result.json"
COARSE_SHA = "ce0a76e231b34d781461070c02e7912ba140e69487a2bb755998ad5d085d6eee"
MATRIX_SHA = "48617daeb39145e3cd77a372e225a10cfb24f0d683920af55acac9efe79a98eb"
LABELS = ("main_Fz", "main_My", "tail_Fz", "tail_My")
DRIVES = ("main-heave", "main-pitch", "tail-heave", "tail-pitch")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def qualified(run):
    ticket = run / "actions/ticket.json"
    summary = run / "defect/summary.json"
    owner = run / "defect/owner.json"
    source = read(owner)
    solved = read(summary)
    actions = read(ticket)
    observed = read(run / "actions/observations.json")
    if not (
        source["n"] == 32768
        and source["source"] == {"matrix": MATRIX_SHA, "proof": digest(run / "age/summary.json")}
        and source["inverse"] == digest(run / "even/columns-complete.json")
        and source["proof"] == digest(HERE / "inverse_defect.py")
        and solved["complete"] is True
        and solved["elements"] == 32768**2
        and solved["owner"] == digest(owner)
        and actions["parent"] == digest(summary)
        and actions["kernel"] == digest(HERE / "original_actions.py")
        and observed["owner"] == digest(ticket)
        and actions["rows"] == observed["rows"] == 65536
        and observed["drives"] == observed["duals"] == 4
    ):
        raise ValueError("M128/N256 reference does not match the certified computation")
    keys = [(label, drive) for label in LABELS for drive in DRIVES]
    for block in ("records", "observations"):
        if [(row["wing_quantity"], row["drive"]) for row in observed[block]] != keys:
            raise ValueError("Missing, duplicate or reordered reference input")
    return observed["observations"]


def decode(box):
    hi, lo, width, exponent = box
    if not all(type(x) in (int, float) for x in (hi, lo, width)) or type(exponent) is not int:
        raise ValueError("Unrecognized product encoding")
    unit = arb(2) ** exponent
    if width < 0:
        raise ValueError("Negative component width")
    return (arb(hi) + arb(lo)) * unit, arb(width) * unit


def product():
    data = read(PRODUCT)
    if (
        digest(PRODUCT) != PRODUCT_SHA
        or data["case"] != [5, 64, 128]
        or data["original_rows"] != 16384
        or data["verified_scalar_rhs_rows"] != 65536
    ):
        raise ValueError("Unexpected finite positive product Case")
    table = {}
    for drive, solution in zip(DRIVES, data["drives"], strict=True):
        residual = arb(solution["original_residual_l2_upper"])
        if not 0 <= residual < arb("1e-11"):
            raise ValueError("Unqualified product residual")
        for wing, loads in zip(("main", "tail"), solution["loads"], strict=True):
            for quantity in ("Fz", "My"):
                (x, dx), (y, dy) = map(decode, loads[quantity])
                table[f"{wing}_{quantity}", drive] = (acb(x, y), (dx**2 + dy**2).sqrt().upper())
    return table


def compare(p, u, z, r):
    if not all(a.is_finite() for a in (p, z, u, r)) or not (u >= 0 and r >= 0):
        raise ValueError("Unbounded observation")
    a, b = abs(p), abs(z)
    if not (a > u and b > r):
        raise ValueError("Zero not excluded: relative amplitude and phase unresolved")
    # Evaluate angle of the quotient, not the difference of principal arguments.
    principal = abs((p / z).arg())
    angle = principal + (u / a).asin()
    # Separate definite disagreement from a loose upper bound.
    phase_min = ((principal - (u / a).asin() - (r / b).asin()) * 180 / arb.pi()).lower()
    percent_min = ((abs(a - b) - u - r) * 100 / (b + r)).lower()
    phase = ((angle + (r / b).asin()) * 180 / arb.pi()).upper()
    gap = (abs(a - b).upper() + u + r).upper()
    relative = (gap / (b - r)).upper()
    percent = (relative * 100).upper()
    # S is an additional, unknown disk radius around the ideal reference.
    # The two sufficient conditions bound the same S, in N or N*m.
    amplitude_room = ((arb("0.01") * (b - r) - gap) / arb("1.01")).lower()
    phase_room = arb.pi() / 300 - angle
    room = None
    if phase_room > 0 and amplitude_room >= 0:
        angular = (b * phase_room.sin() - r).lower()
        if angular >= 0:
            room = str(min(amplitude_room, angular))
    return {
        "absolute_upper": str((abs(p - z).upper() + u + r).upper()),
        "amplitude_percent_lower": str(max(arb(0), percent_min)),
        "phase_deg_lower": str(max(arb(0), phase_min)),
        "amplitude_percent_upper": str(percent),
        "phase_deg_upper": str(phase),
        "remaining_disk_lower": room,
    }


def nested(fine):
    if digest(COARSE) != COARSE_SHA:
        raise ValueError("Wrong coarse grid archive")
    coarse = read(COARSE)
    old = coarse["observation"]
    for row in (old, fine):
        if row["wing_quantity"] != "tail_My" or row["drive"] != "main-pitch":
            raise ValueError("Exchanged nested observation")
    if coarse["case"] != [5, 64, 128] or old["original_archived_rows"] != 16384:
        raise ValueError("Wrong coarse grid dimensions")
    disks = [
        (acb(arb(row["center"]["real"]), arb(row["center"]["imag"])), arb(row["radius"]))
        for row in (old, fine)
    ]
    result = compare(*disks[0], *disks[1])
    # A two-grid difference has no product acceptance allowance.
    result.pop("remaining_disk_lower")
    return dict(
        coarse=COARSE_SHA, wing_quantity="tail_My", drive="main-pitch", unit="N*m", **result
    )


def evaluate(run):
    table = product()
    output = []
    rows = qualified(run)
    for row in rows:
        label, drive = key = (row["wing_quantity"], row["drive"])
        z = acb(arb(row["center"]["real"]), arb(row["center"]["imag"]))
        r = arb(row["radius"])
        if not r >= 0:
            raise ValueError("Negative reference radius")
        result = compare(*table[key], z, r.upper())
        output.append(
            dict(
                wing_quantity=label,
                drive=drive,
                unit="N" if label.endswith("Fz") else "N*m",
                **result,
            )
        )
    return {
        "product": PRODUCT_SHA,
        "reference": digest(run / "actions/observations.json"),
        "spatial_limit_certified": False,
        "observations": output,
        "ideal_two_grid_difference": nested(
            next(
                row
                for row in rows
                if row["wing_quantity"] == "tail_My" and row["drive"] == "main-pitch"
            )
        ),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    ctx.prec = 160
    print(json.dumps(evaluate(args.run), indent=2, sort_keys=True, allow_nan=False))
