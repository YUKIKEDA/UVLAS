"""Angle cut, radius, input ownership and finite-grid controls for compare_direct."""

import json
from math import atan2, degrees
from pathlib import Path
from tempfile import TemporaryDirectory

import compare_direct as direct
from flint import acb, arb, ctx


def fail(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise AssertionError("Invalid comparison accepted")


def controls():
    z, zero = acb(100), arb(0)
    # Exact rational upper discrepancy: (102 - 99)/99.
    spread = direct.compare(acb(101), arb(1), z, arb(1))
    assert abs(arb(spread["amplitude_percent_upper"]) - arb(100) / 33) < arb("1e-40")
    assert abs(arb(spread["absolute_upper"]) - 3) < arb("1e-40")
    assert spread["remaining_disk_lower"] is None
    assert arb(spread["amplitude_percent_lower"]) == 0
    # Disjoint collinear circles: minimum at p=104, z=101.
    disjoint = direct.compare(acb(105), arb(1), z, arb(1))
    assert abs(arb(disjoint["amplitude_percent_lower"]) - arb(300) / 101) < arb("1e-40")
    # Origin tangents make two 30-degree cones around perpendicular centers.
    cones = direct.compare(acb(0, 100), arb(50), z, arb(50))
    assert abs(arb(cones["phase_deg_lower"]) - 30) < arb("1e-40")
    assert abs(arb(cones["phase_deg_upper"]) - 150) < arb("1e-40")
    quarter = direct.compare(acb(0, 100), zero, z, zero)
    assert abs(arb(quarter["phase_deg_upper"]) - 90) < arb("1e-40")
    assert quarter["remaining_disk_lower"] is None
    across = direct.compare(acb(-1000, 1), zero, acb(-1000, -1), zero)
    # Independent geometry: the chord is symmetric about the negative real axis.
    angle = 2 * degrees(atan2(1, 1000))
    assert abs(float(arb(across["phase_deg_upper"])) - angle) < 1e-15
    assert abs(float(arb(across["phase_deg_lower"])) - angle) < 1e-15
    assert arb(across["remaining_disk_lower"]) > arb(8)
    same = direct.compare(z, zero, z, zero)
    assert abs(arb(same["remaining_disk_lower"]) - arb(100) / 101) < arb("1e-40")
    fail(direct.compare, z, zero, z, arb(100))
    fail(direct.compare, z, arb(100), z, zero)
    fail(direct.compare, z, arb(-1), z, zero)
    fail(direct.compare, z, zero, z, arb("nan"))
    fail(direct.decode, [1, 0, -1, 0])
    return {"analytic": 6, "zero_and_radius_rejections": 5}


def grid():
    row = direct.read(direct.COARSE)["observation"]
    # Same center, same radius. Only serialization of the center may enlarge 2r.
    same = direct.nested(row)
    assert arb(same["amplitude_percent_lower"]) == 0
    assert arb(same["phase_deg_lower"]) == 0
    assert arb(same["absolute_upper"]) >= 2 * arb(row["radius"])
    assert "remaining_disk_lower" not in same
    fail(direct.nested, dict(row, drive="tail-pitch"))
    fail(direct.nested, dict(row, wing_quantity="main_My"))
    return {"coarse_grid": 1, "grid_rejections": 2}


def finite():
    root = direct.PRODUCT.parent
    ideal, old = root / "ideal-observations.json", root / "product-u.json"
    assert (
        direct.digest(ideal) == "c16d390181cd7b3148c54cf847216eaccc5378a00db221ab8144bfdc762d70f9"
    )
    assert direct.digest(old) == "24cf5126904a1319fad4afb873a854365c6e2702f387320e36ff07bb2a8a1d2f"
    p = direct.product()
    limits = {
        (v["wing_quantity"], v["drive"]): v["product_vs_ideal"]
        for v in direct.read(old)["observations"]
    }
    seen = set()
    for item in direct.read(ideal)["observations"]:
        key = item["wing_quantity"], item["drive"]
        z = acb(arb(item["center"]["real"]), arb(item["center"]["imag"]))
        result = direct.compare(*p[key], z, arb(item["absolute_radius"]).upper())
        prior = limits[key]
        assert abs(arb(prior["absolute_upper"]) - arb(result["absolute_upper"])) < arb("1e-20")
        assert arb(result["amplitude_percent_upper"]) <= 100 * arb(
            prior["relative_amplitude_upper"]
        ) + arb("1e-20")
        assert arb(result["phase_deg_upper"]) <= arb(prior["phase_degrees_upper"]) + arb("1e-20")
        seen.add(key)
    assert len(seen) == 16
    return {"finite": 16}


def ownership(run):
    def put(name, value):
        path = run / name
        path.parent.mkdir(exist_ok=True)
        path.write_text(json.dumps(value))
        return direct.digest(path)

    owner = put(
        "defect/owner.json",
        {
            "n": 32768,
            "source": {"matrix": direct.MATRIX_SHA, "proof": put("age/summary.json", {})},
            "inverse": put("even/columns-complete.json", {}),
            "proof": direct.digest(direct.HERE / "inverse_defect.py"),
        },
    )
    summary = put("defect/summary.json", {"complete": True, "elements": 32768**2, "owner": owner})
    ticket = put(
        "actions/ticket.json",
        {
            "parent": summary,
            "kernel": direct.digest(direct.HERE / "original_actions.py"),
            "rows": 65536,
        },
    )
    rows = [{"wing_quantity": k, "drive": d} for k in direct.LABELS for d in direct.DRIVES]
    complete = {
        "owner": ticket,
        "rows": 65536,
        "drives": 4,
        "duals": 4,
        "records": rows,
        "observations": rows,
    }
    put("actions/observations.json", complete)
    assert direct.qualified(run) == rows
    for change in (
        {"rows": 65535},
        {"observations": rows[:-1]},
        {"observations": rows[1:] + rows[:1]},
        {"records": rows[:-1] + rows[:1]},
    ):
        put("actions/observations.json", complete | change)
        fail(direct.qualified, run)
    put("actions/observations.json", complete)
    put("age/summary.json", {"altered": True})
    fail(direct.qualified, run)
    return {"metadata_rejections": 5}


if __name__ == "__main__":
    ctx.prec = 160
    with TemporaryDirectory() as tmp:
        print(json.dumps(controls() | finite() | grid() | ownership(Path(tmp)), sort_keys=True))
