"""Compare a saved UVLAS CLI result with the matched Chrono material point."""

import csv
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

folder = Path(sys.argv[1] if len(sys.argv) > 1 else "source")


def read(name):
    return json.loads((folder / name).read_bytes())


def verify(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(name):
    return hashlib.sha256((folder / name).read_bytes()).hexdigest()


resolved = folder / "resolved-case.json"
source = (
    read("resolved-case.json")["original_case_utf8"]
    if resolved.exists()
    else Path("input/case.json").read_bytes().decode("utf-8")
)
prov = read("provenance.json")
status = read("status.json")
verify(status["completed"] and status["exit_code"] == 0, "UVLAS failed")
verify(status["provenance_sha256"] == sha("provenance.json"), "provenance hash")
if resolved.exists():
    verify(prov["resolved_case_sha256"] == sha("resolved-case.json"), "resolved case hash")
verify(
    hashlib.sha256(source.encode()).hexdigest()
    == prov["original_case"]["sha256"]
    == "e2be9d1e1d355c7e4206fb3aa02fddb60ee38714a731e68f1ccd3d985a93c81b",
    "different case",
)
case = json.loads(source, parse_float=Q)
mat = case["model"]["materials"][0]
verify((mat["young"], mat["poisson"], mat["density"]) == (200, 0, 5), "material")
verify(
    case["observations"][0]["point"]["coordinates"] == [Q(3, 4), Q(1, 4), Q(1, 2)], "observation"
)
d = Q(1, 2**28)
nominal = 100 * (1 + d) * d * (2 + d)
actual = case["model"]["shells"][0]["loads"][0]["spatial"]["value"]
verify(actual == [nominal, 0, 0], "traction")
ch = json.loads(Path("nominal.json").read_bytes())
verify(Q(ch["nominal_pa"]) == nominal and Q(ch["force_N"]) == nominal / 50, "force")
obs = ch["observed"]
verify((obs["i"], obs["j"]) == (3, 1), "mesh point")
with (folder / "observations.csv").open(newline="") as stream:
    rows = [
        r
        for r in csv.DictReader(stream)
        if r["quantity"] == "displacement" and r["observation"] == "1"
    ]
verify(len(rows) == 3, "quantity count")
print("UVLAS", prov["build"]["commit"], sha("observations.csv"))
print("pressure (Pa)", nominal, float(nominal), "force (N)", float(nominal / 50))
print("axis analytic_m chrono_m uvlas_m abs_chrono_err_m abs_uvlas_err_m uvlas_radius_m")
for k, row in enumerate(rows):
    verify(
        int(row["component"]) == k and row["basis"] == "world" and row["unit"] == "m", "component"
    )
    factor = Q(2) ** int(row["exponent2"])
    center = sum(Q(float(row[key])) for key in ["value_hi", "value_lo"]) * factor
    radius = Q(float(row["radius"])) * factor
    analytic = 3 * d / 4 if k == 0 else Q()
    chrono = Q(obs["exact"][k])
    verify(0 <= radius and abs(center - analytic) + radius <= Q(1, 10**14), "UVLAS comparison")
    verify(abs(chrono - analytic) <= Q(1, 10**12), "Chrono comparison")
    print(
        "xyz"[k],
        *(
            format(float(v), ".17g")
            for v in (
                analytic,
                chrono,
                center,
                abs(chrono - analytic),
                abs(center - analytic),
                radius,
            )
        ),
    )
