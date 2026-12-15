"""Compare J1 rows to uniform pressure on a 2 m by 2 m rectangle."""

import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path


def require(ok):
    if not ok:
        raise ValueError("inconsistent I38 diagnostic")


def digest(rows, start, end):
    data = "".join(",".join(str(x) for x in row[start:end]) + "\n" for row in rows)
    return hashlib.sha256(data.encode("ascii")).hexdigest()


def inspect(rows):
    require(len(rows) > 0 and len(rows) % 3 == 0)
    sums = [Q() for _ in range(3)]
    radii = [Q() for _ in range(3)]
    ds = [Q() for _ in range(3)]
    dr = [Q() for _ in range(3)]
    for j, row in enumerate(rows):
        idx, weight, f, fr, m, mr, a, ar, p, pr, d, dradius = row
        require(idx == j and min(fr, mr, ar, pr, dradius) >= 0)
        contribution = f - m - a
        uncertainty = fr + mr + ar
        require(abs(contribution - p) <= uncertainty + pr)
        k = j % 3
        sums[k] += weight * contribution
        radii[k] += abs(weight) * uncertainty
        ds[k] += weight * d
        dr[k] += abs(weight) * dradius
    return sums, radii, ds, dr


def main(root):
    names = ["upper", "lower", "twice"]
    # Compressive pressure, sign reversed on the lower face.
    signed = [2, -2, 4]
    report = []
    for i, name in enumerate(names):
        text = (root / (name + ".log")).read_text()
        require("All tests passed" in text)
        grouped = [[], [], []]
        points = [None] * 3
        for line in text.splitlines():
            if line.startswith("I38,"):
                _, mode, size, *fields = line.split(",")
                j = int(mode)
                require(points[j] in (None, int(size)))
                points[j] = int(size)
                grouped[j].append(list(map(Q, fields)))
        for j, rows in enumerate(grouped):
            require(points[j] == 8 and len(rows) == 327)
            f, fr, d, dr = inspect(rows)
            pred = [0, 0, -4 * signed[i]]
            dpred = [4 * signed[i], 0, 0]
            bound = Q(1, 10**9)
            for k in range(3):
                require(abs(f[k] - ([0, 0, -4 * signed[j]][k])) + fr[k] < bound)
                require(abs(d[k] - ([4 * signed[j], 0, 0][k])) + dr[k] < bound)
            mismatch = abs(f[2] - pred[2]) > fr[2] + bound
            d_mismatch = abs(d[0] - dpred[0]) > dr[0] + bound
            require(mismatch == d_mismatch == (i != j))
            report.append(
                {
                    "case": name,
                    "manual": names[j],
                    "points": points[j],
                    "rows": len(rows),
                    "rhs_pressure_N": list(map(float, f)),
                    "rhs_radius_N": list(map(float, fr)),
                    "directional_N": list(map(float, d)),
                    "directional_radius_N": list(map(float, dr)),
                    "case_rhs_N": pred,
                    "case_directional_N": dpred,
                    "mismatch": mismatch,
                    "rhs_sha256": digest(rows, 2, 4),
                    "direction_sha256": digest(rows, 10, 12),
                }
            )
    for key in ["rhs_sha256", "direction_sha256"]:
        for j in range(3):
            require(len({r[key] for r in report[j::3]}) == 1)
        require(len({r[key] for r in report}) == 3)
    for r in report:
        print(
            r["case"],
            r["manual"],
            r["points"],
            r["rows"],
            r["rhs_pressure_N"][2],
            r["directional_N"][0],
            r["mismatch"],
        )
    Path("i38-results.json").write_text(json.dumps(report, indent=2) + "\n")


main(Path(sys.argv[1]))
