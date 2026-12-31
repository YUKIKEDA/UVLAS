"""Hand-specified FD-01 dimensions for one static plate, independent of the catalog."""

import copy
import hashlib
import json
import sys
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
    layer = "/model/shells/0/layers/0"
    for path, dim, n in (
        ("interval", D, 2),
        ("axis/direction/value", D, 3),
        ("axis/angle/value", A, 1),
        ("initial_green/value", D, 6),
    ):
        add(layer + "/" + path, dim, n)
    add(layer + "/viscosity", (-1, 1, -1, 0), 6, 6)
    surface = "/model/aero_surfaces/0"
    add(surface + "/chord", D, len(case["model"]["aero_surfaces"][0]["chord"]))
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
    if case["analysis"]["kind"] == "transient":
        for field in ("start", "end", "step"):
            add(f"/analysis/intervals/0/{field}", T)
    elif case["analysis"]["kind"] == "flutter":
        add("/analysis/step", T)
        for j in range(len(case["analysis"]["intervals"])):
            for endpoint in ("lower", "upper"):
                add(f"/analysis/intervals/{j}/" + endpoint, V)
        if case["analysis"]["wake"]["retention"]["kind"] == "closed_window":
            for name, dim in (("duration", T), ("distance", L), ("error_budget", D)):
                add("/analysis/wake/retention/" + name, dim)
        rate = (0, 0, -1, 0)
        add("/analysis/search/speed_absolute", V)
        add("/analysis/search/speed_relative", D)
        add("/analysis/search/growth_budget", rate)
        association = "/analysis/search/mode_association/"
        for name, dim in (
            ("mac_minimum", D),
            ("subspace_angle_maximum", A),
            ("eigenvalue_absolute", rate),
            ("eigenvalue_relative", D),
        ):
            add(association + name, dim)
        for j in range(len(case["analysis"]["branches"])):
            branch = f"/analysis/branches/{j}/continuation/"
            for name in (
                "initial_increment",
                "minimum_increment",
                "maximum_increment",
                "arclength/speed_scale",
            ):
                add(branch + name, V)
            for i, dim in enumerate((L, V, G, L, G)):
                add(branch + f"arclength/state_scales/{i}/values", dim, 1 if i in (2, 4) else 3)
        eigen = case["numerics"]["eigen"]
        add("/numerics/eigen/eigenvalue_scale")
        add("/numerics/eigen/backend_tolerance")
        for part in ("real", "imaginary"):
            if eigen["seed"]["kind"] == "uniform_nonzero":
                add("/numerics/eigen/seed/value/" + part)
            else:
                for j in range(len(eigen["seed"]["values"])):
                    add(f"/numerics/eigen/seed/values/{j}/" + part)
            if eigen["selector"]["kind"] == "shift_invert":
                add("/numerics/eigen/selector/shift/" + part)
        if eigen["requirements"]["backward"]["kind"] == "required":
            add("/numerics/eigen/requirements/backward/budget")
        for name in (
            "residual",
            "normalization",
            "orthogonality",
            "association_absolute",
            "association_relative",
        ):
            add("/numerics/eigen/requirements/" + name)
    else:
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
    if case.get("initial", {}).get("perturbation", {}).get("kind") == "physical":
        root = "/initial/perturbation"
        for field, dim in (("displacement", L), ("velocity", V)):
            add(f"{root}/shells/0/{field}/r/terms/0/value", dim, 3)
        for field, dim in (("displacements", L), ("velocities", V)):
            add(f"{root}/{field}/0/point/coordinates", D, 3)
            add(f"{root}/{field}/0/value", dim, 3)
            add(f"{root}/{field}/0/tolerance", dim, 3)
    return rows


def make(output, label):
    source = Path(__file__).resolve().parents[2] / "docs/specs/foundation/case-schema-examples.json"
    case = json.loads(source.read_bytes())["schema_examples"]["coupled_transient"]
    initial = case.pop("initial")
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
        if not label.endswith("-free-zero") and label not in (
            "solve-zero",
            "solve-start-zero",
            "solve-start-steps",
            "solve-start-rows",
        ):
            sign = (
                1 if label.endswith("-free-plus") or label in ("solve-plus", "solve-start") else -1
            )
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
    if label == "free" or "-free-" in label:
        wake["convection"] = {"kind": "free"}
    if label == "unsteady":
        flow["events"] = [0]
    if label == "density":
        flow["density"] = 1.225
    if label.startswith("solve-start"):
        case["initial"] = initial
        analysis.pop("speed")
        analysis.update(
            kind="transient", intervals=[{"start": 0, "end": 1, "step": 0.25, "restart": "initial"}]
        )
        if label == "solve-start-steps":
            case["resources"]["maximum_steps"] = 3
        if label == "solve-start-rows":
            case["numerics"]["wake_rows"]["maximum_rows"] = 5
        if label == "solve-start-zero":
            case["resources"]["maximum_steps"] = 4
            case["numerics"]["wake_rows"]["maximum_rows"] = 6
        if label == "solve-start-physical":
            data = source.with_name("case-initial-physical-state-examples.json")
            case["initial"] = json.loads(data.read_bytes())["root_cases"][
                "coupled_transient_nonzero"
            ]["initial"]
        if label == "solve-start-partial":
            analysis["intervals"][0]["end"] = 0.9
        if label == "solve-start-branch":
            initial["branch"] = "2"
    if label.startswith("solve-flutter"):
        flutter = json.loads(source.read_bytes())["schema_examples"]["coupled_flutter"]
        analysis = case["analysis"] = flutter["analysis"]
        analysis.update(step=0.25, intervals=[{"lower": 6, "upper": 8}])
        analysis["search"]["maximum_points"] = 5
        analysis["branches"][0]["continuation"]["maximum_points"] = 5
        if label.startswith("solve-flutter-visit"):
            analysis["intervals"] = [
                {"lower": 8, "upper": 9},
                {"lower": 6, "upper": 7},
                {"lower": 6, "upper": 9},
            ]
            other = copy.deepcopy(analysis["branches"][0])
            other["id"] = "2"
            analysis["branches"].append(other)
            analysis["search"]["coverage"]["branches"] = ["2", "1"]
            if "global" in label:
                analysis["search"]["maximum_points"] = 3
            if "local" in label:
                other["continuation"]["maximum_points"] = 1
        if label != "solve-flutter-all":
            analysis["wake"]["retention"] = {
                "kind": "closed_window",
                "duration": 0.375 if label == "solve-flutter-half" else 0.5,
                "distance": 1,
                "error_budget": 0.01,
            }
        if label == "solve-flutter-anchor-free-plus":
            case["resources"]["checkpoint_temporary_bytes"] = 4 << 20
        if label == "solve-flutter-short":
            case["numerics"]["wake_rows"]["maximum_rows"] = 1
        eigen = case["numerics"]["eigen"] = flutter["numerics"]["eigen"]
        eigen["limits"]["maximum_order"] = 1000
        archive_case = label in (
            "solve-flutter-archive-free-zero",
            "solve-flutter-archive-base-free-zero",
            "solve-flutter-archive-count-free-zero",
            "solve-flutter-archive-space-free-zero",
            "solve-flutter-visit-group-free-zero",
            "solve-flutter-archive-long-free-zero",
            "solve-flutter-archive-double-free-zero",
            "solve-flutter-archive-two-free-zero",
            "solve-flutter-archive-four-free-zero",
            "solve-flutter-archive-eight-free-zero",
            "solve-flutter-archive-offset-free-zero",
            "solve-flutter-archive-terminal-free-zero",
        )
        if archive_case or label in (
            "solve-flutter-scales-free-zero",
            "solve-flutter-restricted-free-zero",
        ):
            velocity_y = 0.1 if label == "solve-flutter-restricted-free-zero" else 6
            scales = [[2, 3, 4], [5, velocity_y, 7], [8], [9, 10, 11], [12]]
            branch = analysis["branches"][0]["continuation"]["arclength"]["state_scales"]
            for i, values in enumerate(scales):
                branch[i]["values"] = case["numerics"]["scales"][i]["values"] = values
        if label in (
            "solve-flutter-archive-base-free-zero",
            "solve-flutter-archive-count-free-zero",
            "solve-flutter-archive-space-free-zero",
        ):
            eigen.update(ncv=16 if "space" in label else 8, nev=4 if "count" in label else 1)
        if label == "solve-flutter-archive-offset-free-zero":
            case["flow"]["reference"]["moment_origin"] = [1, -2, 0.5]
            eigen["requirements"]["backward"] = {
                "kind": "required",
                "budget": 1e-13,
                "observation": "1",
            }
        if label == "solve-flutter-archive-terminal-free-zero":
            analysis["intervals"][0]["upper"] = 7
        if archive_case:
            case["resources"]["checkpoint_temporary_bytes"] = 16 << 20
            case["output"]["checkpoint"] = {
                "kind": "on",
                "every_steps": 2,
                "directory": "history",
                "retain": 3,
            }
        if label == "solve-flutter-visit-group-free-zero":
            analysis["intervals"] = [{"lower": 6, "upper": 7}]
            analysis["branches"][1]["continuation"] = copy.deepcopy(
                analysis["branches"][0]["continuation"]
            )
            case["output"]["checkpoint"].update(every_steps=1, retain=4)
        elif archive_case or label == "solve-flutter-limited":
            eigen["limits"]["maximum_forward"] = 1
        if label == "solve-flutter-refined-wide-search":
            analysis["step"] = 0.125
        if label == "solve-flutter-quarter-wide-search":
            analysis["step"] = 0.0625
            eigen["limits"]["maximum_order"] = 1028
        if label == "solve-flutter-extract" or label.endswith("-wide-search"):
            refined = label.endswith("-wide-search")
            eigen.update(ncv=16 if refined else 8, backend_tolerance=1e-14 if refined else 1e-10)
            eigen["limits"]["maximum_backend_iterations"] = 8
        if label.startswith("solve-flutter-metric"):
            arc = analysis["branches"][0]["continuation"]["arclength"]
            arc["speed_scale"] = 13
            rows = arc["state_scales"]
            for i, values in enumerate(([2, 3, 4], [5, 6, 7], [8], [9, 10, 11], [12])):
                rows[i]["values"] = values
                case["numerics"]["scales"][i]["values"] = values.copy()
            if label == "solve-flutter-metric-free-zero":
                other = copy.deepcopy(analysis["branches"][0])
                other["id"] = "2"
                other["continuation"]["arclength"]["speed_scale"] = 26
                analysis["branches"].append(other)
                analysis["search"]["coverage"]["branches"].append("2")
            if "mismatch" in label:
                rows[3]["values"][2] = 12
            if "eliminated" in label:
                rows[4]["values"][0] = 15
        if label == "solve-flutter-explicit":
            seed = [{"real": 0, "imaginary": 0} for _ in range(908)]
            seed[889]["real"] = -0.0078125
            eigen.update(
                nev=2,
                ncv=8,
                eigenvalue_scale=3,
                packet="subspace",
                seed={"kind": "explicit_layout", "layout": "f" * 64, "values": seed},
            )
            eigen["requirements"].update(
                left=True,
                clusters=[{"members": [1, 0], "expected_dimension": 2}],
                backward={"kind": "required", "budget": 1e-13, "observation": "1"},
            )
        if label == "solve-flutter-zero-seed":
            eigen["seed"]["value"]["real"] = 0
        if label == "solve-flutter-complex":
            eigen["seed"]["value"]["imaginary"] = 1
        if label == "solve-flutter-proven":
            eigen["limits"]["backend_memory"]["admission"] = "require_proven_bound"
        if label == "solve-flutter-shift":
            eigen["selector"] = {"kind": "shift_invert", "shift": {"real": 1, "imaginary": 0}}
        if label == "solve-flutter-unpaired":
            eigen["limits"]["maximum_results"] = 1
        if label == "solve-flutter-too-many":
            eigen.update(nev=24, ncv=64)
            eigen["limits"]["maximum_ncv"] = 63
        if label == "solve-flutter-cluster":
            eigen["requirements"]["clusters"] = [{"members": [0, 0], "expected_dimension": 2}]
        if label == "solve-flutter-residual":
            eigen["requirements"]["residual"] = -1
        if label == "solve-flutter-tolerance":
            eigen["backend_tolerance"] = 0
    if label == "solve-flutter-storage-free-plus":
        case["resources"].update(
            maximum_wall_seconds=7200,
            maximum_total_iterations=2000,
            checkpoint_temporary_bytes=4 << 20,
        )
        case["output"]["directory"] = "other"
        case["model"]["materials"][0]["provenance"]["description"] = "other"
        case["numerics"]["eigen"]["limits"]["backend_memory"]["maximum_bytes"] *= 2
        case["analysis"]["intervals"][0]["lower"] = 6.0
    if label in ("solve-flutter-refined-free-plus", "solve-flutter-duration-free-plus"):
        analysis["step"] = 0.125
    if label in ("solve-flutter-long-free-plus", "solve-flutter-archive-long-free-zero"):
        analysis["wake"]["retention"]["duration"] = 0.75
    trend_steps = {
        "solve-flutter-two-free-plus": 0.25,
        "solve-flutter-archive-two-free-zero": 0.25,
        "solve-flutter-four-free-plus": 0.125,
        "solve-flutter-archive-four-free-zero": 0.125,
        "solve-flutter-eight-free-plus": 0.0625,
        "solve-flutter-archive-eight-free-zero": 0.0625,
    }
    if label in trend_steps and label.endswith("-free-zero"):
        # At 6 m/s the flat eight-row wake hits the P1 switch exactly.
        # Keep the mapping_radii rejection test and compare away from the switch.
        analysis["intervals"] = [{"lower": 7, "upper": 9}]
    if label in trend_steps:
        analysis["step"] = trend_steps[label]
        case["numerics"]["eigen"]["limits"]["maximum_order"] = 1028
    if label in ("solve-flutter-double-free-plus", "solve-flutter-archive-double-free-zero"):
        analysis["wake"]["retention"]["duration"] = 1
    if label == "solve-flutter-duration-free-plus":
        analysis["wake"]["retention"]["duration"] = 0.375
    if label == "solve-flutter-chord-free-plus":
        surface["chord"] = [0, 0.5, 1]
        piece["chord_cells"] = [0, 2]
    if label == "solve-flutter-support-free-plus":
        support["id"] = "92"
        for observation in case["observations"]:
            if "support" in observation:
                observation["support"] = "92"
    if label in ("solve-flutter-mac-free-plus", "solve-flutter-mac-refined-free-plus"):
        analysis["search"]["mode_association"]["mac_minimum"] = 1
    if label == "solve-flutter-mac-refined-free-plus":
        analysis["step"] = 0.125
    if label == "solve-flutter-wind-free-plus":
        case["flow"]["uniform"]["value"][2] *= -1
    if label == "solve-flutter-axis-free-plus":
        model["shells"][0]["layers"][0]["axis"]["direction"]["value"] = [0, 1, 0]
    if label == "solve-flutter-origin-free-plus":
        pg["frame"]["origin"][0] = 1
    if label == "solve-flutter-law-free-plus":
        case["model"]["materials"][0]["young"] *= 2
    if label == "solve-flutter-search-free-plus":
        case["analysis"]["search"]["maximum_points"] += 1
    if label.startswith("solve-flutter-krylov-"):
        case["numerics"]["eigen"]["ncv"] = 16 if "large" in label else 8
        if "count" in label:
            case["numerics"]["eigen"]["nev"] = 4
        if "changed" in label:
            case["numerics"]["eigen"]["backend_tolerance"] = 1e-10
    if label == "solve-flutter-seed-free-plus":
        case["numerics"]["eigen"]["seed"]["value"]["real"] = -1
    if label == "solve-flutter-window-free-plus":
        case["analysis"]["wake"]["retention"]["distance"] = 2
    if label == "solve-flutter-angle-free-plus":
        case["units"]["angle"] = "deg"
    raw = json.dumps(case, separators=(",", ":"), sort_keys="storage" in label).encode()
    rows = dimensions(case)
    if label == "solve-flutter-storage-free-plus":
        rows.reverse()
    if label == "solve-flutter-si-free-plus":
        next(r for r in rows if r["path"] == "/analysis/step")["absolute"] = "1e-25"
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
    "zero",
    "plus",
    "minus",
    "millimetres",
    "shifted",
    "solve-zero",
    "solve-start",
    "solve-start-zero",
    "solve-free-zero",
    "solve-free-plus",
    "solve-start-free-zero",
    "solve-start-free-plus",
    "solve-flutter-free-plus",
    "solve-flutter-refined-free-plus",
    "solve-flutter-support-free-plus",
    "solve-flutter-mac-free-plus",
    "solve-flutter-mac-refined-free-plus",
    "solve-flutter-duration-free-plus",
    "solve-flutter-long-free-plus",
    "solve-flutter-double-free-plus",
    "solve-flutter-two-free-plus",
    "solve-flutter-four-free-plus",
    "solve-flutter-eight-free-plus",
    "solve-flutter-chord-free-plus",
    "solve-flutter-anchor-free-plus",
    "solve-flutter-storage-free-plus",
    "solve-flutter-wind-free-plus",
    "solve-flutter-law-free-plus",
    "solve-flutter-axis-free-plus",
    "solve-flutter-origin-free-plus",
    "solve-flutter-search-free-plus",
    "solve-flutter-krylov-free-plus",
    "solve-flutter-krylov-large-free-plus",
    "solve-flutter-krylov-count-free-plus",
    "solve-flutter-krylov-count-changed-free-plus",
    "solve-flutter-seed-free-plus",
    "solve-flutter-window-free-plus",
    "solve-flutter-angle-free-plus",
    "solve-flutter-si-free-plus",
    "solve-flutter-extract",
    "solve-flutter-wide-search",
    "solve-flutter-refined-wide-search",
    "solve-flutter-quarter-wide-search",
    "solve-flutter-limited",
    "solve-flutter-visit-free-zero",
    "solve-flutter-visit-group-free-zero",
    "solve-flutter-visit-global-free-zero",
    "solve-flutter-visit-local-free-zero",
    "solve-flutter-all",
    "solve-flutter-half",
    "solve-flutter-short",
    "solve-flutter-explicit",
    "solve-flutter-metric-free-zero",
    "solve-flutter-metric-mismatch-free-zero",
    "solve-flutter-metric-eliminated-free-zero",
    "solve-flutter-scales-free-zero",
    "solve-flutter-archive-free-zero",
    "solve-flutter-archive-base-free-zero",
    "solve-flutter-archive-count-free-zero",
    "solve-flutter-archive-space-free-zero",
    "solve-flutter-archive-long-free-zero",
    "solve-flutter-archive-double-free-zero",
    "solve-flutter-archive-two-free-zero",
    "solve-flutter-archive-four-free-zero",
    "solve-flutter-archive-eight-free-zero",
    "solve-flutter-archive-offset-free-zero",
    "solve-flutter-archive-terminal-free-zero",
    "solve-flutter-restricted-free-zero",
    "solve-flutter-zero-seed",
    "solve-flutter-complex",
    "solve-flutter-proven",
    "solve-flutter-shift",
    "solve-flutter-unpaired",
    "solve-flutter-too-many",
    "solve-flutter-cluster",
    "solve-flutter-residual",
    "solve-flutter-tolerance",
    "solve-start-steps",
    "solve-start-rows",
    "solve-start-physical",
    "solve-start-partial",
    "solve-start-branch",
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
