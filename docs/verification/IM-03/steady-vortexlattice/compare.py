"""A11/A12. Compare actual executions only. The frozen test polar checks provenance."""

from pathlib import Path
import json, csv, math


def rows(p):
    with open(p) as f:
        return list(csv.DictReader(f))


meta = json.loads(Path("input.json").read_text())
grid = rows("vl_geometry.csv")
assert len(grid) == 48
err = 0.0
for r in grid:
    i, j = int(r["i"]) - 1, int(r["j"]) - 1
    offsets = {"rtl": 0, "rtr": 1, "rbl": 5, "rbr": 6}
    field = r["field"]
    if field in offsets:
        expected = meta["vertices_m"][i * 5 + j + offsets[field]]
    elif field == "rcp":
        expected = meta["collocations_m"][4 * i + j]
    elif field == "ncp":
        expected = [0, 0, 1]
    else:
        raise ValueError(field)
    for x, key in zip(expected, "xyz"):
        d = abs(float(r[key]) - x)
        assert d < 2e-14, (r, expected)
        err = max(err, d)
assert len({(r["i"], r["j"], r["field"]) for r in grid}) == 48
print("maximum XYZ or normal discrepancy", err)
uv = {}
log = Path("uvlas.log").read_text()
assert "All tests passed" in log and "13498 assertions" in log
for l in log.splitlines():
    if l.startswith("A12,"):
        a, *out = map(float, l.split(",")[1:])
        assert len(out) == 6 and a not in uv and all(math.isfinite(y) for y in out)
        uv[a] = out[::2]
assert sorted(uv) == [-2, -1, 0, 1, 2]
records = rows("vl.csv")
assert len(records) == 10 and {(r["wake"], float(r["alpha_deg"])) for r in records} == {
    (w, a) for w in ["closed32", "infinite"] for a in uv
}
with open("comparison.csv", "w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(
        [
            "wake",
            "alpha_deg",
            "quantity",
            "UVLAS",
            "VL",
            "VL_minus_UVLAS",
            "absolute_relative_percent",
        ]
    )
    for r in records:
        a = int(r["alpha_deg"])
        if r["wake"] == "closed32":
            assert 0 < int(r["iterations"]) <= 200 and float(r["wake_defect_m2_s"]) < 1e-13
        for key, u in zip(["lift_N", "drag_N", "My_Nm"], uv[a]):
            val = float(r[key])
            assert math.isfinite(val)
            if a == 0:
                assert val == u == 0
            if a > 0:
                sign = 1 if key == "drag_N" else -1
                neg = next(
                    q for q in records if q["wake"] == r["wake"] and int(q["alpha_deg"]) == -a
                )
                assert abs(float(neg[key]) - sign * val) < 1e-11
                assert abs(uv[-a][["lift_N", "drag_N", "My_Nm"].index(key)] - sign * u) < 1e-11
            writer.writerow(
                [r["wake"], a, key, u, val, val - u, abs((val - u) / u) * 100 if u else ""]
            )
for w in ("closed32", "infinite"):
    for k in ("lift_N", "drag_N", "My_Nm"):
        r = [
            x
            for x in rows("comparison.csv")
            if x["wake"] == w and x["quantity"] == k and x["alpha_deg"] != "0"
        ]
        print(
            w,
            k,
            max(abs(float(x["VL_minus_UVLAS"])) for x in r),
            max(float(x["absolute_relative_percent"]) for x in r),
        )
