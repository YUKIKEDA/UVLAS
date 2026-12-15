"""Compare two finite grids with a common semi-infinite wake and no vortex core."""

import argparse
import json
from pathlib import Path

import coefficients
import compare_direct as direct
import separate
from flint import arb, ctx


def qualify(root):
    age = root / "age/summary.json"
    owner = root / "defect/owner.json"
    summary = root / "defect/summary.json"
    ticket = root / "actions/ticket.json"
    proof, source, defect, action, observations = map(
        direct.read, (age, owner, summary, ticket, root / "actions/observations.json")
    )
    if not (
        proof["complete"] is True
        and proof["archive_sha256"] == coefficients.COARSE_SHA
        and proof["verified_rows"] == 16384
        and source["n"] == 8192
        and source["source"] == {"matrix": coefficients.COARSE_SHA, "proof": direct.digest(age)}
        and source["inverse"] == direct.digest(root / "even/columns-complete.json")
        and source["proof"] == direct.digest(separate.FINE / "inverse_defect.py")
        and defect["complete"] is True
        and defect["elements"] == 8192**2
        and defect["owner"] == direct.digest(owner)
        and arb(defect["continuous"]["eta_upper"]) < 1
        and action["parent"] == direct.digest(summary)
        and action["kernel"] == direct.digest(separate.FINE / "original_actions.py")
        and action["rows"] == observations["rows"] == 16384
        and observations["owner"] == direct.digest(ticket)
        and observations["drives"] == observations["duals"] == 4
    ):
        raise ValueError("M64/N128 reference does not match the certified computation")
    for key in ("records", "observations"):
        if [(r["wing_quantity"], r["drive"]) for r in observations[key]] != separate.KEYS:
            raise ValueError("Incorrect coarse grid coverage")
    return observations["observations"]


def check_pair(first, second):
    a, b = first
    x, y = second
    if not all(t.is_finite() for t in (a, b, x, y)) or not (
        b >= 0 and y >= 0 and abs(a - x) < b + y
    ):
        raise ValueError("Disjoint or invalid historical enclosures")


def triple(row):
    finite = separate.disk(row, "finite_center", "finite_radius")
    cutoff = separate.disk(row, "signed_cutoff_center", "cutoff_remaining_radius")
    infinite = separate.disk(row, "center", "radius")
    for z, r in (finite, cutoff, infinite):
        if not z.is_finite() or not r.is_finite() or not r >= 0:
            raise ValueError("Invalid harmonic disk")
    # The published sum is rounded *up*, so it can lie above both input intervals.
    total = finite[1] + cutoff[1]
    if not (finite[0] + cutoff[0]).overlaps(infinite[0]) or total > infinite[1]:
        raise ValueError("Inconsistent wake extension")
    return finite, cutoff, (infinite[0], max(total.upper(), infinite[1].upper()))


def compare(coarse, fine):
    a, c, x = triple(coarse)
    b, d, y = triple(fine)
    lower, upper = separate.gap(x, y)
    # Difference of signed extensions, avoiding a double count of shared finite-grid radii.
    extension = separate.gap(c, d)[1]
    if not lower > extension:
        raise ValueError("Wake extension uncertainty masks the grid increment")
    return {
        "wing_quantity": coarse["wing_quantity"],
        "drive": coarse["drive"],
        "unit": "N" if coarse["wing_quantity"].endswith("Fz") else "N*m",
        "semi_infinite": direct.compare(*x, *y),
        "finite": direct.compare(*a, *b),
        "complex_distance_lower": str(lower),
        "complex_distance_upper": str(upper),
        "change_in_grid_increment_upper": str(extension),
        "relative_change_upper": str((extension / lower).upper()),
    }


def evaluate(root):
    if (
        direct.digest(separate.FINE / "formal/actions/observations.json") != separate.HASHES["fine"]
        or direct.digest(direct.COARSE) != direct.COARSE_SHA
    ):
        raise ValueError("Changed historical data")
    initial = separate.load_coarse("ideal", 0.0)
    previous = direct.read(direct.COARSE)["observation"]
    coarse = qualify(root)
    fine = direct.qualified(separate.FINE / "formal")
    outputs = []
    for key, old, first, second in zip(separate.KEYS, initial, coarse, fine, strict=True):
        check_pair(old, triple(first)[0])
        if key == (previous["wing_quantity"], previous["drive"]):
            check_pair(separate.disk(previous, "center", "radius"), triple(first)[2])
        outputs.append(compare(first, second))
    return {
        "coarse_observations": direct.digest(root / "actions/observations.json"),
        "fine_observations": separate.HASHES["fine"],
        "earlier_infinite": direct.COARSE_SHA,
        "earlier_finite": separate.HASHES["ideal"],
        "spatial_limit_certified": False,
        "observations": outputs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    ctx.prec = 192
    print(json.dumps(evaluate(parser.parse_args().root), sort_keys=True, indent=2, allow_nan=False))
