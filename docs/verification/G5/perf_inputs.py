"""Generate A5-04/06 preparation inputs and a conditional live-array ledger."""

import argparse
import hashlib
import json
import math
from collections.abc import Iterator, Mapping
from pathlib import Path

A5 = Path(__file__).resolve().parents[2] / "requirements/practical-acceptance-plan.md"
SERIES = (*((s, c) for s in (16, 24, 32) for c in (4, 6, 8)), (48, 8), (64, 8))
LAYUP = [0, 45, -45, 90, 90, -45, 45, 0]
RIBS = (0.3, 0.6, 0.9)
MAIN = {
    "span": 1.2,
    "root": 0.4,
    "taper_rate": "1/6",
    "sweep_deg": 20,
    "x0": 0,
    "z0": 0,
    "rise": 0.04,
    "camber_per_m": 0.20,
    "ply_m": 0.000125,
    "air_chord_span": [40, 100],
}
TAIL = {
    "span": 0.5,
    "root": 0.16,
    "taper_rate": "0.096",
    "sweep_deg": 5,
    "x0": 1.2,
    "z0": 0.15,
    "rise": 0,
    "camber_per_m": 0.10,
    "ply_m": 0.000075,
    "air_chord_span": [20, 50],
}
STAGES = ("prepare", "equilibrium", "linearize", "propagate", "spectrum", "transient", "save")
GIB = 2**30


def divisions(ns: int, nc: int) -> dict[str, tuple[int, int]]:
    # Compare upper bounds on arc lengths to lower bounds on main cell lengths.
    span, chord = 1.2 / ns, 0.2 / nc
    depth = math.ceil(0.025 / min(span, chord))
    tail_span = 0.5 * math.hypot(1, math.tan(math.radians(5)), 0.1 * 0.16 * 0.096 / 2)
    tail_chord = 0.16 * math.hypot(1, 0.1 * 0.16)
    web = 1.2 * math.hypot(1, math.tan(math.radians(20)) - 0.65 / 6, 0.04)
    ribs = {}
    for index, y in enumerate(RIBS, 1):
        c = 0.4 - y / 6
        length = 0.8 * c * math.hypot(1, 0.2 * 0.8 * c)
        ribs[f"rib{index}"] = (math.ceil(length / chord), depth)
    return {
        "main": (ns, nc),
        "tail": (math.ceil(tail_span / span), math.ceil(tail_chord / chord)),
        "web": (math.ceil(web / span), depth),
        **ribs,
    }


def select(prepared: Iterator[tuple[int, int, int]]) -> tuple[int, int]:
    """Consume only consecutive successful all-member prepare results."""
    for expected in SERIES:
        s, c, dof = next(prepared, (0, 0, 0))
        if (
            type(s) is not int
            or type(c) is not int
            or (s, c) != expected
            or type(dof) is not int
            or not 0 < dof < 2**63
        ):
            raise ValueError("missing or invalid prepare result")
        if 95000 <= dof <= 105000:
            return expected
    raise ValueError("no admissible mesh; revise and freeze before solving")


def model():
    return {
        "name": "P-CURVED-BOX",
        "units": "SI",
        "patch_n": 2,
        "skins": {"main": MAIN, "tail": TAIL},
        "graph": {
            "chord": "root-taper_rate*y",
            "a": "chord*eta",
            "x": "x0+y*tan(sweep_deg*pi/180)+a",
            "z": "z0+rise*y+camber_per_m*a*(chord-a)",
            "root_support": "fixed full-thickness position trace",
        },
        "skin": {
            "angles_deg_bottom_up": LAYUP,
            "axis1": "span projected onto reference tangent",
            "E123": [135e9, 10e9, 10e9],
            "G12_13_23": [5e9, 5e9, 3.8e9],
            "nu12_13_23": [0.30, 0.30, 0.35],
            "reciprocal": "symmetric compliance",
            "density": 1600,
        },
        "internal_material": {"E": 70e9, "nu": 0.33, "density": 2700},
        "beam": {
            "eta": 0.25,
            "offset_z": -0.0125,
            "rectangle": [0.004, 0.025],
            "torsion": "Saint-Venant rectangle series",
            "attachment": "eccentric frame",
        },
        "web": {"eta": 0.65, "depth": 0.025, "thickness": 0.0008},
        "ribs": {"y": RIBS, "eta": [0.1, 0.9], "depth": 0.025, "thickness": 0.0008},
        "connections": "full thickness, retain intersections and offsets",
        "structural_cases": {
            "gravity": [0, 0, -9.80665],
            "dead_reference": [0, 0, 10],
            "current_normal": 10,
        },
        "air": {
            "density": 1.225,
            "incidence_deg": [0, 3, 5],
            "initial_speed": list(range(5, 71, 5)),
            "additional_max": 34,
            "wake": "two mutually interacting free wakes, closed window",
        },
        "profiles": [
            {"installed_GB": 64, "process_bytes": 48 * GIB},
            {"installed_GB": 32, "process_bytes": 24 * GIB},
        ],
        "time_s": 43200,
        "checkpoints": ["speed completion", "queue update", "every 10 transient periods"],
        "required_before_measurement": [
            "selected incidence",
            "h",
            "retained time",
            "core radius",
            "quadrature",
            "mode coverage",
            "resolved tolerances",
            "host and runtime",
            "retry limits",
        ],
    }


def grids(mesh: dict[str, tuple[int, int]]):
    # Integer station and denominator, not coordinates rounded to binary64.
    for name, (rows, cols) in mesh.items():
        for i in range(rows):
            for j in range(cols):
                yield (name, i, rows, j, cols)


def plan():
    return {
        "version": "PERF-FL-01/1",
        "a5_sha256": hashlib.sha256(A5.read_bytes()).hexdigest(),
        "model": model(),
        "candidates": [
            {"ordinal": i, "span_chord": (s, c), "beam_segments": s, "patches": divisions(s, c)}
            for i, (s, c) in enumerate(SERIES, 1)
        ],
    }


# (last inclusive) phases in which these allocations must be counted together.
# A named allocation is counted once per phase; copies use distinct names.
ARRAYS = {
    "source_and_model": ("model_bytes", 0, 6),
    "prepare_scratch": ("prepare_bytes", 0, 0),
    "PG_dictionary_constraints_map": ("pg_bytes", 0, 6),
    "sparse_M_K_C_graph_values": ("sparse_bytes", 1, 5),
    "sparse_factors_and_work": ("factor_bytes", 1, 5),
    "bound_matrix": ("8 B B", 1, 5),
    "bound_factor_copy": ("8 B B", 1, 5),
    "pivots": ("8 B", 1, 5),
    "leading_wake_matrix": ("8 B S", 1, 5),
    "bound_vertices_and_velocity": ("2 3 8 V", 1, 5),
    "collocation_normal_velocity": ("3 3 8 B", 1, 5),
    "parent_positions": ("3 8 L T", 1, 6),
    "parent_mu": ("8 L S", 1, 6),
    "row_id_birth": ("2 8 2 L", 1, 6),
    "point_and_strip_ids": ("8 L U", 1, 6),
    "parent_gamma_stencil_and_rate": ("4 8 B", 1, 6),
    "parent_r_u": ("4 8 D", 1, 6),
    "q_v_charts_and_derivatives": ("physical_bytes", 1, 6),
    "trial_wake_and_velocity": ("2 3 8 L T", 1, 5),
    "trial_mu": ("8 L S", 1, 5),
    "trial_vectors_and_retirement": ("trial_bytes", 1, 5),
    "linearization": ("linear_bytes", 2, 4),
    "propagation_work": ("action_bytes", 3, 4),
    "complex_mode_basis": ("16 H K", 4, 4),
    "eigen_work_and_search": ("eigen_bytes", 4, 4),
    "persistent_search_queue": ("queue_bytes", 1, 6),
    "time_validation": ("transient_bytes", 5, 5),
    "checkpoint_and_output_buffers": ("io_bytes", 1, 6),
    "runtime_and_extra_precision": ("other_bytes", 0, 6),
}
REQUIRED = sorted(
    {
        token
        for expression, _, _ in ARRAYS.values()
        for token in expression.split()
        if token.endswith("_bytes")
    }
    | {"D", "L", "H", "K"}
)


def ledger(values: Mapping[str, int]):
    if set(values) != set(REQUIRED) or any(
        type(x) is not int or not 0 < x < 2**63 for x in values.values()
    ):
        raise ValueError("provide each measured or planned quantity explicitly as a positive int64")
    if not 95000 <= values["D"] <= 105000 or values["L"] < 2 or values["K"] > values["H"]:
        raise ValueError("invalid constrained dimension, wake or basis")
    extents = dict(values, B=5000, S=150, V=5212, T=152, U=302)
    allocations = {}
    for name, (formula, _, _) in ARRAYS.items():
        allocations[name] = math.prod(
            int(t) if t.isdecimal() else extents[t] for t in formula.split()
        )
    totals = {
        stage: sum(
            allocations[name] for name, (_, first, last) in ARRAYS.items() if first <= i <= last
        )
        for i, stage in enumerate(STAGES)
    }
    peak = max(totals.values())
    if peak >= 2**63:
        raise OverflowError("live bytes exceed signed 64-bit range")
    return {
        "bytes": allocations,
        "live_bytes": totals,
        "peak_bytes": peak,
        "exceeds_process_cap": {"64GB": peak > 48 * GIB, "32GB": peak > 24 * GIB},
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--capacities", type=Path)
    args = parser.parse_args()
    data = plan()
    documents = {
        "input.json": data,
        "air.json": list(
            grids(
                {
                    name: tuple(reversed(skin["air_chord_span"]))
                    for name, skin in data["model"]["skins"].items()
                }
            )
        ),
        "storage.json": {"stages": STAGES, "arrays": ARRAYS, "requires": REQUIRED},
    }
    if args.capacities:
        inputs = json.loads(args.capacities.read_bytes())
        documents["live.json"] = {"input": inputs, "result": ledger(inputs)}
    args.directory.mkdir(parents=True, exist_ok=False)
    hashes = {}
    for name, doc in documents.items():
        output = args.directory / name
        output.write_bytes((json.dumps(doc, indent=2, allow_nan=False) + "\n").encode())
        hashes[name] = hashlib.sha256(output.read_bytes()).hexdigest()
    for item in data["candidates"]:
        name = f"patches-{item['ordinal']:02}.json"
        output = args.directory / name
        output.write_bytes(json.dumps(list(grids(item["patches"])), separators=(",", ":")).encode())
        hashes[name] = hashlib.sha256(output.read_bytes()).hexdigest()
    hashes["generator"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (args.directory / "digests.json").write_bytes(json.dumps(hashes, indent=2).encode())


if __name__ == "__main__":
    main()
