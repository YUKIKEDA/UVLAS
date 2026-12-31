"""Hand-specified FD-01 dimensions for one static plate, independent of the catalog."""

import copy
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

D = (0, 0, 0, 0)
L = (1, 0, 0, 0)
V = (1, 0, -1, 0)
G = (2, 0, -1, 0)
RHO = (-3, 1, 0, 0)
F = (1, 1, -2, 0)
M = (2, 1, -2, 0)
A = (0, 0, 0, 1)
T = (0, 0, 1, 0)


def dimensions(case):
    rows = []

    def add(path, dim=D, *shape):
        if shape:
            for i in range(shape[0]):
                add(f"{path}/{i}", dim, *shape[1:])
        else:
            rows.append(
                {
                    "path": path,
                    "dimension": dim,
                    "si_scale": "1",
                    "absolute": "1e-24",
                    "relative": "1e-24",
                }
            )

    pg = "/model/geometry/0"
    support = "/model/supports/0/motion"
    for frame in (pg + "/frame", support + "/origin"):
        add(frame + "/origin", L, 3)
        add(frame + "/rotation", D, 3, 3)
    add(pg + "/reference_length", L)
    for name in ("x0", "skew", "width"):
        add(pg + "/" + name)
    for i in range(len(case["model"]["geometry"][0]["coefficients"])):
        add(pg + f"/coefficients/{i}/coefficient")
    for name in ("domain", "thickness/vertices"):
        add(pg + "/" + name, D, 4, 2)
    add(pg + "/thickness/values", L, 4)
    for i in range(4):
        add(pg + f"/boundaries/{i}/vertices", D, 2, 2)
    add(support + "/translation/value", L, 3)
    add(support + "/rotation_vector/value", A, 3)
    add("/model/materials/0/young", (-1, 1, -2, 0))
    add("/model/materials/0/poisson")
    add("/model/materials/0/density", RHO)
    for i in range(len(case["model"]["shells"][0]["layers"])):
        layer = f"/model/shells/0/layers/{i}"
        for path, dim, n in (
            ("interval", D, 2),
            ("axis/direction/value", D, 3),
            ("axis/angle/value", A, 1),
            ("initial_green/value", D, 6),
        ):
            add(layer + "/" + path, dim, n)
        add(layer + "/viscosity", (-1, 1, -1, 0), 6, 6)
    surface = "/model/aero_surfaces/0"
    add(surface + "/chord", D, 2)
    add(surface + "/span", D, 3)
    if "material_map" in case["model"]["aero_surfaces"][0]["attachment"]:
        for i in range(3):
            add(surface + f"/attachment/material_map/pieces/0/terms/{i}/coefficient", D, 3)
    add("/flow/uniform/value", V, 3)
    add("/flow/density", RHO)
    add("/flow/events", T, len(case["flow"]["events"]))
    for name, dim in (
        ("density", RHO),
        ("speed", V),
        ("area", (2, 0, 0, 0)),
        ("chord", L),
        ("span", L),
    ):
        add("/flow/reference/" + name, dim)
    add("/flow/reference/moment_origin", L, 3)
    add("/analysis/wake/core_radius", L)
    if case["analysis"]["wake"]["convection"]["kind"] == "prescribed":
        add("/analysis/wake/convection/velocity/value", V, 3)
    add("/analysis/speed/value", V)
    for i, obs in enumerate(case["observations"]):
        path = f"/observations/{i}"
        if obs["kind"] == "point":
            add(path + "/point/coordinates", D, 3)
            dims = [L] * 3
        else:
            add(path + "/origin", L, 3)
            dims = (
                [F] * 3 + [M] * 3
                if obs["kind"] == "reaction"
                else [{"moment": M, "force": F, "coefficient": D}[obs["quantity"]]] * 3
            )
        add(path + "/comparison/window", T, 2)
        for k, dim in enumerate(dims):
            add(f"{path}/budget/absolute/{k}", dim)
            add(f"{path}/budget/relative/{k}", D)
            add(f"{path}/budget/scale/{k}", dim)
            for j, g in enumerate(obs["budget"]["groups"]):
                if g["status"] == "required":
                    add(f"{path}/budget/groups/{j}/absolute/{k}", dim)
                    add(f"{path}/budget/groups/{j}/relative/{k}", D)
    for i, g in enumerate(case["numerics"]["error_groups"]):
        if g["status"] == "required":
            add(f"/numerics/error_groups/{i}/absolute", D, 1)
            add(f"/numerics/error_groups/{i}/relative", D, 1)
    for path, names, dim in (
        ("patch", "geometry_error trace_error", L),
        ("linear/accuracy", "absolute relative backward", D),
        ("precision", "projection_absolute projection_relative", D),
        ("newton", "absolute relative correction minimum_step", D),
        ("quadrature/structure", "absolute relative", D),
        ("quadrature/aero", "absolute relative", D),
    ):
        for key in names.split():
            add("/numerics/" + path + "/" + key, dim)
    for i, dim in enumerate((L, V, G, L, G, F, V, V)):
        add(f"/numerics/scales/{i}/values", dim, 1 if i in (2, 4, 6) else 3)
    constraint = "/numerics/scales/8/constraint"
    add(constraint + "/position/values", L, 3)
    add(constraint + "/multiplier_work_scale", M)
    add(constraint + "/reaction_force", F, 3)
    add(constraint + "/reaction_moment", M, 3)
    add("/resources/maximum_wall_seconds", T)
    return rows


def rational(q):
    return {"numerator": str(q.numerator), "denominator": str(q.denominator)}


def skin(case, tail, i, j, columns):
    # A5-04 geometry in local (s,t), interpolated at six points of the
    # polynomial extension. The input keeps x/y/z offsets in metres.
    pg = case["model"]["geometry"][0]
    dy = Q(1, 14) if tail else Q(3, 40)
    y = i * dy
    slope = Q(12, 125) if tail else Q(1, 6)
    chord = (Q(4, 25) if tail else Q(2, 5)) - slope * y
    shear = Q(float.fromhex("0x1.665a8349d55e1p-4" if tail else "0x1.74b49cf3902d4p-2"))

    def position(s, t):
        span = y + dy * t
        c = chord - slope * dy * t
        a = (j * c + s * chord) / columns
        x = (Q(6, 5) if tail else 0) + shear * span + a
        z = (Q(3, 20) if tail else span / 25) + a * (c - a) / (10 if tail else 5)
        return x, span, z

    origin = position(0, 0)

    def height(s, t):
        return (position(s, t)[2] - origin[2]) / dy

    u, v = height(1, 0), height(0, 1)
    a, b = (height(2, 0) - 2 * u) / 2, (height(0, 2) - 2 * v) / 2
    terms = {(1, 0): u - a, (0, 1): v - b, (2, 0): a, (0, 2): b, (1, 1): height(1, 1) - u - v}
    pg.update(
        n=2,
        degree=[2, 2],
        width=rational(chord / (columns * dy)),
        skew=rational((position(0, 1)[0] - origin[0]) / dy),
        coefficients=[{"powers": p, "coefficient": rational(q)} for p, q in terms.items()],
        reference_length=float(dy),
    )
    pg["frame"]["origin"] = list(map(float, origin))
    tip = rational(1 - slope * dy / chord)
    for line in [
        pg["domain"],
        pg["thickness"]["vertices"],
        *[b["vertices"] for b in pg["boundaries"]],
    ]:
        for point in line:
            if point == [rational(1), rational(1)]:
                point[0] = tip
    pg["thickness"]["values"] = [0.0006 if tail else 0.001] * 4
    layers = case["model"]["shells"][0]["layers"]
    template = layers.pop()
    case["units"]["angle"] = "deg"
    for k, angle in enumerate([0, 45, -45, 90, 90, -45, 45, 0]):
        layer = copy.deepcopy(template)
        layer["id"] = str(k + 1)
        layer["axis"]["direction"]["value"] = [0, 1, 0]
        layer["axis"]["angle"]["value"] = [angle]
        layer["interval"] = [rational(Q(k - 4, 4)), rational(Q(k - 3, 4))]
        layers.append(layer)


def make(output, label, columns=4):
    source = Path(__file__).resolve().parents[2] / "docs/specs/foundation/case-schema-examples.json"
    case = json.loads(source.read_bytes())["schema_examples"]["coupled_transient"]
    case.pop("initial")
    model = case["model"]
    pg = model["geometry"][0]
    leading, trailing, root, tip = pg["boundaries"]
    for b, points in zip(
        (leading, trailing, root, tip),
        [tip["vertices"], root["vertices"], leading["vertices"], trailing["vertices"]],
        strict=True,
    ):
        b["vertices"] = points
    pg["thickness"]["values"] = [0.02] * 4
    model["materials"][0].update(young=100000000, poisson=0.25, density=7850)
    support = model["supports"][0]
    support["region"]["boundary"] = 2
    case["observations"][0]["point"]["coordinates"] = [1, 0.5, 0]
    surface = model["aero_surfaces"][0]
    surface["span"] = [0, 0.5, 1]
    terms = [
        {"powers": p, "coefficient": [{"numerator": str(n), "denominator": "1"} for n in c]}
        for p, c in (([0, 0], [0, 1, 0]), ([0, 1], [1, 0, 0]), ([1, 0], [0, -1, 0]))
    ]
    piece = {
        "chord_cells": [0, 1],
        "span_cells": [0, 2],
        "layer": "1",
        "side": "interior",
        "terms": terms,
    }
    surface["attachment"]["material_map"] = {"pieces": [piece]}
    analysis = case["analysis"]
    analysis.pop("intervals")
    analysis.update(kind="static", speed={"kind": "value", "value": 8})
    wake = analysis["wake"]
    wake["convection"] = {
        "kind": "prescribed",
        "velocity": {"kind": "constant", "value": [0, -8, 0]},
    }
    flow = case["flow"]
    flow["density"] = 1.25
    flow["reference"].update(density=1.25, speed=8)
    wind = [0, -8, 0]
    if label in ("plus", "minus"):
        wind = [0, -7.99878156125113, 0.1396192514982681 * (1 if label == "plus" else -1)]
    flow["uniform"]["value"] = wind
    if label.startswith("solve-"):
        # Full equilibrium, including unoptimized instrumented CI builds.
        case["resources"].update(maximum_wall_seconds=3600, maximum_memory_bytes=48 * 2**30)
        case["numerics"]["quadrature"]["structure"].update(
            surface_degree=36,
            thickness_points=9,
            independent_surface_degree=37,
            independent_thickness_points=10,
        )
        if label != "solve-zero":
            sign = 1 if label == "solve-plus" else -1
            flow["uniform"]["value"] = [0, -7.99878156125113, sign * 0.1396192514982681]
    if label.startswith("observe"):
        flow["uniform"]["value"] = [0, -7.99878156125113, 0.1396192514982681]
        if label == "observe-still":
            flow["reference"]["speed"] = 0
        pg["thickness"]["values"] = [0.125] * 4
        model["materials"][0].update(young=10000000, poisson=0)
    if label.startswith(("observe", "solve-")):
        rows = case["observations"]
        rows[0]["point"]["coordinates"] = [1, 0, 0]
        rows.append(dict(copy.deepcopy(rows[0]), id="2", quantity="displacement"))
        for index, quantity in enumerate(("force", "moment", "coefficient", "reaction"), 3):
            item = copy.deepcopy(rows[0])
            item.pop("point")
            item.update(id=str(index), origin=[1, 2, 3])
            if quantity == "reaction":
                item.pop("quantity")
                item.update(kind=quantity, support="1")
                for group in [item["budget"], *item["budget"]["groups"]]:
                    for key in ("scale", "absolute", "relative"):
                        if key in group:
                            group[key] *= 2
            else:
                item.update(kind="aero", surfaces=["1"], quantity=quantity)
            rows.append(item)
        upper = copy.deepcopy(rows[0])
        upper.update(id="7")
        upper["point"].update(coordinates=[0, 0.5, 1], side="upper")
        rows.append(upper)
        ids = ["6", "5", "2", "3", "1", "4", "7"]
        case["output"]["observations"]["observations"] = ids
        if label == "observe-duplicate":
            ids.append("6")
        if label == "observe-window":
            rows[-1]["comparison"]["window"] = [1, 1]
        if label == "observe-side":
            upper["point"]["side"] = "lower"
        if label == "observe-basis":
            rows[-1]["basis"]["kind"] = "reference_material"
    if label == "shifted":
        # x=4+2*(-1/2+3s/4), y=-3+2t, z=2+zeta/16.
        pg["frame"]["origin"] = [4, -3, 2]
        pg["x0"] = {"numerator": "-1", "denominator": "2"}
        pg["width"] = {"numerator": "3", "denominator": "4"}
        pg["reference_length"] = 2
        pg["thickness"]["values"] = [0.125] * 4
        root["vertices"].reverse()
        pg["boundaries"] = [leading, trailing, tip, root]
        support["region"]["boundary"] = 3
        support["id"] = "92"
        support["region"]["target"]["id"] = "81"
        model["shells"][0]["id"] = "81"
        surface["attachment"]["host"] = "81"
        case["observations"][0]["point"]["target"]["id"] = "81"
        model["materials"][0].update(young=12000000, poisson=0)
        flow["reference"].update(chord=2, span=1.5, area=3)
    if label == "millimetres":
        case["units"]["length"] = "mm"
        pg["reference_length"] = 1000
        pg["thickness"]["values"] = [20] * 4
        model["materials"][0].update(young=100000, density=7.85e-6)
        flow["density"] = 1.25e-9
        flow["reference"].update(density=1.25e-9, speed=8000, chord=1000, span=1000, area=1000000)
        wind[1] = -8000
        wake["convection"]["velocity"]["value"][1] = -8000
        wake["core_radius"] = 10
        analysis["speed"]["value"] = 8000
    if label == "tip":
        support["region"]["boundary"] = 3
    if label == "partial":
        support["components"].pop()
    if label == "repeated":
        support["components"][1] = 0
    if label == "moving":
        support["motion"]["translation"]["value"][2] = 1e-60
    if label == "prestrain":
        model["shells"][0]["layers"][0]["initial_green"]["value"][0] = 1e-60
    if label == "poisson":
        model["materials"][0]["poisson"] = 0.5
    if label == "core":
        wake["core_radius"] = 0
    if label == "missing":
        surface["attachment"].pop("material_map")
    if label == "map":
        terms[2]["coefficient"][1]["numerator"] = "1"
    if label == "grid":
        surface["span"][1] = 0.6
    if label == "coverage":
        piece["span_cells"] = [0, 1]
    if label == "free":
        wake["convection"] = {"kind": "free"}
    if label == "unsteady":
        flow["events"] = [0]
    if label == "density":
        flow["density"] = 1.225
    if label.startswith(("skin-", "mass-")):
        if label.startswith("mass-"):
            model["materials"][0]["density"] = 1600
        _, wing, i, j = label.split("-")
        skin(case, wing == "tail", int(i), int(j), columns)
    if label.startswith("patch-"):
        skin(case, False, 0, 0, columns)
        pg["n"] = 1
        if label == "patch-frame":
            pg["frame"]["rotation"][0][0] = -1
        if label == "patch-degree":
            pg["degree"][0] = 1
        if label == "patch-duplicate":
            pg["coefficients"].append(pg["coefficients"][-2])
        if label == "patch-index":
            pg["thickness"]["triangles"][0][1] = 4
    raw = json.dumps(case, separators=(",", ":")).encode()
    rows = dimensions(case)
    if label == "core-tolerance":
        row = next(r for r in rows if r["path"] == "/analysis/wake/core_radius")
        row.update(absolute="0", relative="0")
    req = {
        "schema": "uvlas.si-requirements/1",
        "source_byte_count": len(raw),
        "source_sha256": hashlib.sha256(raw).hexdigest(),
        "quantities": rows,
    }
    (output / (label + ".json")).write_bytes(raw)
    (output / (label + ".si")).write_bytes(json.dumps(req).encode())


dest = Path(sys.argv[1])
dest.mkdir(exist_ok=True, parents=True)
for name in [
    "patch-valid",
    "patch-frame",
    "patch-degree",
    "patch-duplicate",
    "patch-index",
    "zero",
    "plus",
    "minus",
    "millimetres",
    "shifted",
    "solve-zero",
    "solve-plus",
    "solve-minus",
    "observe",
    "observe-still",
    "observe-duplicate",
    "observe-window",
    "observe-side",
    "observe-basis",
    "tip",
    "partial",
    "repeated",
    "moving",
    "prestrain",
    "poisson",
    "core",
    "missing",
    "map",
    "grid",
    "coverage",
    "free",
    "unsteady",
    "density",
    "core-tolerance",
]:
    make(dest, name)

if "--skins" in sys.argv[2:]:
    for wing, rows in (("main", 16), ("tail", 7)):
        for i in range(rows):
            for j in range(4):
                make(dest, f"skin-{wing}-{i}-{j}")


def wing_case(output, columns):
    for wing, rows in (("main", 16), ("tail", 7)):
        for i in range(rows):
            for j in range(columns):
                make(output, f"mass-{wing}-{i}-{j}", columns)

    # One structural Case, with independent orders for the shell and
    # geometry arrays. Numbering is explicit, never a proximity match.
    base = json.loads((output / "mass-main-0-0.json").read_bytes())
    rows = dimensions(base)
    fields = []
    model = base["model"]
    geometries, shells, supports = [], [], []
    for wing, count in (("main", 16), ("tail", 7)):
        for i in range(count):
            for j in range(columns):
                tile = json.loads((output / f"mass-{wing}-{i}-{j}.json").read_bytes())["model"]
                number = 1 + len(shells)
                pg = tile["geometry"][0]
                pg["id"] = str(number + 1000)
                # Keep boundary indices, name each according to its actual endpoints.
                for edge, name in zip(
                    pg["boundaries"], ["tip", "root", "leading", "trailing"], strict=True
                ):
                    edge["name"] = name
                geometries.append(pg)
                shell = tile["shells"][0]
                shell.update(id=str(number), geometry=pg["id"])
                for layer in shell["layers"]:
                    layer["id"] = str(int(layer["id"]) + 8 * (number - 1))
                shells.append(shell)
                if i == 0:
                    support = tile["supports"][0]
                    support["id"] = str(1 + len(supports))
                    support["region"].update(geometry=pg["id"], boundary=1)
                    support["region"]["target"]["id"] = shell["id"]
                    supports.append(support)
    model.update(
        geometry=geometries[23:] + geometries[:23],
        shells=shells[::-1],
        supports=supports,
        aero_surfaces=[],
    )
    material = model["materials"][0]
    material.update(
        kind="orthotropic3d",
        young=[135000000000, 10000000000, 10000000000],
        shear=[3800000000, 5000000000, 5000000000],
        poisson=[0.30, 0.30, 0.35],
    )
    material["provenance"]["description"] = "A5-04 P-CURVED-BOX exterior skin"
    base["analysis"].update(
        physics="structural",
        wake={"kind": "none"},
        speed={"kind": "none"},
        loads=[
            {
                "kind": "gravity",
                "id": "1",
                "acceleration": {"kind": "constant", "value": [0, 0, -9.80665]},
            }
        ],
    )
    base["flow"] = {"kind": "none"}
    base["observations"][0]["point"]["coordinates"] = [0.5, 0.5, 0]
    numerics = base["numerics"]
    numerics["wake_rows"] = {"kind": "none"}
    numerics["quadrature"]["aero"] = {"kind": "none"}
    numerics["scales"] = [numerics["scales"][i] for i in (0, 1, 5, 8)]
    base["resources"].update(maximum_memory_bytes=48 * 2**30, maximum_wall_seconds=43200)
    base["resources"]["input"].update(
        maximum_source_bytes=16000000,
        maximum_total_text_bytes=16000000,
        maximum_typed_bytes=500000000,
    )
    for field in rows:
        path = field["path"]
        if path.startswith(
            ("/model/aero_surfaces/", "/flow/", "/analysis/", "/numerics/quadrature/aero/")
        ):
            continue
        if path.startswith("/model/materials/0/young"):
            for name in ("young", "shear"):
                fields.extend(dict(field, path=f"/model/materials/0/{name}/{k}") for k in range(3))
        elif path.startswith("/model/materials/0/poisson"):
            fields.extend(dict(field, path=f"{path}/{k}") for k in range(3))
        elif path.startswith("/numerics/scales/"):
            index = int(path.split("/")[3])
            if index in (0, 1, 5, 8):
                fields.append(
                    dict(
                        field,
                        path=path.replace(
                            f"scales/{index}/", f"scales/{(0, 1, 5, 8).index(index)}/"
                        ),
                    )
                )
        elif path.startswith(("/model/geometry/", "/model/shells/", "/model/supports/")):
            family = path.split("/")[2]
            fields.extend(
                dict(field, path=path.replace(f"{family}/0/", f"{family}/{k}/"))
                for k in range(len(model[family]))
            )
        else:
            fields.append(field)
    for k in range(3):
        fields.append(
            dict(rows[0], path=f"/analysis/loads/0/acceleration/value/{k}", dimension=(1, 0, -2, 0))
        )
    raw = json.dumps(base, separators=(",", ":")).encode()
    req = {
        "schema": "uvlas.si-requirements/1",
        "source_byte_count": len(raw),
        "source_sha256": hashlib.sha256(raw).hexdigest(),
        "quantities": fields[::-1],
    }
    (output / "wing.json").write_bytes(raw)
    (output / "wing.si").write_bytes(json.dumps(req, separators=(",", ":")).encode())


wing_case(dest, 4)
if "--five" in sys.argv[2:]:
    (dest / "five").mkdir(exist_ok=True)
    wing_case(dest / "five", 5)
