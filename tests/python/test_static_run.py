"""IO4-01, IO4-02, IO4-05, FD-08, FD-11: exercise both public static file entries."""

import copy
import csv
import hashlib
import importlib
import json
import math
import os
import runpy
import shutil
import signal
import struct
import subprocess
import sys
import tempfile
import threading
import unittest
from concurrent.futures import ThreadPoolExecutor
from contextlib import chdir
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(sys.argv.pop(1)).resolve()))
CLI = Path(sys.argv.pop(1)).resolve()
PROBE = None
if sys.argv[1:2] == ["--probe"]:
    del sys.argv[1]
    PROBE = Path(sys.argv.pop(1)).resolve()
uvlas = importlib.import_module("_uvlas")


def flat_input(iterations):
    # Use the R-05 topology and Case rules, but prescribe zero traction on an
    # undeformed, homogeneous square. No R-05 expected result is reused here.
    root = Path(__file__).resolve().parents[1]
    source = root / "io/fixtures/r05-dead-traction-v1/parametric/case.json"
    case = json.loads(source.read_bytes())
    model = case["model"]
    patch = model["geometry"][0]
    patch.update(
        reference_length=1,
        frame={"origin": [0, 0, 0], "rotation": [[1, 0, 0], [0, 1, 0], [0, 0, 1]]},
    )
    patch["thickness"]["values"] = [0.02] * 4
    model["materials"][0].update(young=200, density=5)
    shell = model["shells"][0]
    shell["layers"][0]["axis"]["direction"]["value"] = [1, 0, 0]
    shell["loads"][0]["spatial"]["value"] = [0, 0, 0]
    case["observations"].pop()
    observation = case["observations"][0]
    observation["comparison"]["reference"] = {"kind": "none"}
    observation["point"]["coordinates"] = [0.75, 0.25, 0.5]
    observation["budget"].update(scale=[2, 2, 1], absolute=[0.0625] * 3, relative=[0.03125] * 3)
    case["resources"].update(
        maximum_wall_seconds=7200,
        maximum_memory_bytes=1 << 40,
        maximum_total_iterations=iterations,
        checkpoint_temporary_bytes=0,
    )
    return case


def enable_visualization(case):
    case["output"]["visualization"].update(
        enabled=True, reference_geometry=True, current_geometry=True, layers=["1"]
    )


def uniaxial_plate(*, young=200, imported=None, separate=False):
    case = flat_input(4)
    case["resources"]["checkpoint_temporary_bytes"] = 1 << 20
    case["observations"][0]["budget"].update(
        absolute=[1e-12] * 3, relative=[1e-12] * 3, scale=[1] * 3
    )
    fixture = Path(__file__).resolve().parents[1] / "io/fixtures/r05-dead-traction-v1/parametric"
    reaction = json.loads((fixture / "case.json").read_bytes())["observations"][1]
    reaction["comparison"]["reference"] = {"kind": "none"}
    case["observations"].append(reaction)
    case["output"]["observations"]["observations"].append("2")
    case["model"]["materials"][0]["young"] = young
    # Poisson ratio zero and Young's modulus in Pa. Prescribe the nominal
    # traction of the exact uniaxial StVK solution without a binary64 detour.
    stretch = 1 + Fraction(1, 2**28)
    pressure = Fraction(young, 2) * stretch * (stretch**2 - 1)
    case["model"]["shells"][0]["loads"][0]["spatial"]["value"][0] = "TRACTION"

    if imported is not None:
        imported(case)

    def source():
        return encode(case).replace(b'"TRACTION"', dyadic_token(pressure))

    point, support = case["observations"]
    force = pressure / 50
    rows = [
        {
            "id": point["id"],
            "observation": {k: point[k] for k in ("kind", "basis", "point", "quantity")},
            "components": [("x", "m", Fraction(3, 2**30)), ("y", "m", 0), ("z", "m", 0)],
        },
        {
            "id": support["id"],
            "observation": {
                "kind": support["kind"],
                "basis": support["basis"],
                "support": support["support"],
                "origin_m": support["origin"],
            },
            "components": [
                ("Fx", "N", -force),
                ("Fy", "N", 0),
                ("Fz", "N", 0),
                ("Mx", "N*m", 0),
                ("My", "N*m", 3 * force),
                ("Mz", "N*m", -force / 2),
            ],
        },
    ]
    replacements = {}
    for row in rows:
        row["comparison"] = {"statistic": "instantaneous", "time_s": 0, "time_side": "right"}
        components = []
        for name, unit, number in row["components"]:
            marker = f"VALUE_{name}"
            replacements[encode(marker)] = dyadic_token(number)
            components.append({"name": name, "unit": unit, "value": marker, "uncertainty": 0})
        row["components"] = components

    def serialize(records):
        data = reference_document(source(), records)
        for marker, token in replacements.items():
            data = data.replace(marker, token)
        return data

    if separate:
        documents = {}
        for item, row, path, source_id in zip(
            case["observations"], rows, ("motion.json", "wrench.json"), ("11", "12"), strict=True
        ):
            data = serialize([row])
            documents[path] = data
            bind_reference(item, data, [entry["name"] for entry in reversed(row["components"])])
            item["comparison"]["reference"]["source"].update(path=path, source_id=source_id)
        case["output"]["observations"]["observations"] = ["2", "1"]
        return source(), pressure, documents

    data = serialize(rows)
    # One external file, two observations. The declaration order deliberately
    # differs from the reference order, including across the force/moment units.
    for item, row in zip(case["observations"], rows, strict=True):
        columns = [entry["name"] for entry in reversed(row["components"])]
        bind_reference(item, data, columns)
    return source(), pressure, data


def dyadic_token(value):
    bits = value.denominator.bit_length() - 1
    digits = str(abs(value.numerator) * 5**bits).zfill(bits + 1)
    token = digits if not bits else f"{digits[:-bits]}.{digits[-bits:]}"
    if value < 0:
        token = "-" + token
    if Fraction(token) != value:
        raise ValueError("Inexact dyadic test value")
    return token.encode()


def reference_document(source, rows):
    root = Path(__file__).resolve().parents[2]
    witness = runpy.run_path(
        str(root / "docs/verification/IM-06/check-static-observation-example.py")
    )
    return encode(
        {
            "schema": "uvlas.observation-reference/1",
            "condition_sha256": witness["condition"](witness["read_json"](source)),
            "observations": rows,
        }
    )


def bind_reference(observation, data, columns):
    observation["comparison"]["reference"] = {
        "kind": "file",
        "source": {
            "path": "observations.json",
            "source_id": "11",
            "role": "observation-reference",
            "sha256": hashlib.sha256(data).hexdigest(),
        },
        "columns": columns,
        "uncertainty": [0] * len(columns),
    }


def zero_displacement_reference(case):
    observation = case["observations"][0]
    record = {
        "id": observation["id"],
        "observation": {key: observation[key] for key in ("kind", "basis", "point", "quantity")},
        "comparison": {"statistic": "instantaneous", "time_s": 0, "time_side": "right"},
        "components": [{"name": name, "unit": "m", "value": 0, "uncertainty": 0} for name in "xyz"],
    }
    data = reference_document(encode(case), [record])
    bind_reference(observation, data, list("xyz"))
    return data


def encode(case):
    return json.dumps(case, ensure_ascii=False, separators=(",", ":")).encode()


def requests(path):
    return owned_requests(uvlas.load_case(path).value)


def owned_requests(owner):
    catalog = json.loads(uvlas.si_catalog(owner).value)
    catalog["schema"] = "uvlas.si-requirements/1"
    for row in catalog["quantities"]:
        row.update(si_scale="1", absolute="1e-25", relative="1e-25")
    return catalog


def split_displacement_references():
    # FD-09: two source files, three observation IDs and five selected
    # displacement components. The other four components are not compared.
    case = flat_input(1)
    source = encode(case)
    point = case["observations"].pop()
    documents = {}
    groups = [
        (
            "additional.json",
            "41",
            [
                ("31", [0.75, 0.25, 0.5], [("z", 0.075, 0.025), ("x", 6e-11, 4e-11)]),
                ("17", [0.25, 0.75, 0.5], [("y", 0.0625, 0.0625)]),
            ],
        ),
        (
            "primary.json",
            "14",
            [
                ("2", [0.5, 0.5, 0.5], [("y", -1e-10, 1e-11), ("x", 0, 0)]),
            ],
        ),
    ]
    for path, source_id, rows in groups:
        records = []
        declarations = []
        for identifier, coordinates, columns in rows:
            observation = copy.deepcopy(point)
            observation["id"] = identifier
            observation["point"]["coordinates"] = coordinates
            case["observations"].append(observation)
            record = {
                "id": identifier,
                "observation": {k: observation[k] for k in ("kind", "basis", "point", "quantity")},
                "comparison": {"statistic": "instantaneous", "time_s": 0, "time_side": "right"},
                "components": [
                    {"name": name, "unit": "m", "value": value, "uncertainty": error}
                    for name, value, error in columns
                ],
            }
            records.append(record)
            declarations.append((observation, columns))
        documents[path] = reference_document(source, records)
        for observation, columns in declarations:
            bind_reference(observation, documents[path], [c[0] for c in reversed(columns)])
            declaration = observation["comparison"]["reference"]
            declaration["source"].update(path=path, source_id=source_id)
            declaration["uncertainty"] = [c[2] for c in reversed(columns)]
    case["output"]["observations"]["observations"] = ["17", "2", "31"]
    return case, documents


class StaticRun(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        self.case = self.root / "平板 input.json"
        self.si = self.root / "要求.json"
        self.output = self.root / "results"

    def inputs(self, case):
        self.case.write_bytes(encode(case))
        self.si.write_bytes(encode(requests(self.case)))

    def invoke(self, *args):
        return subprocess.run(
            [str(CLI), "run", *map(str, args)], capture_output=True, timeout=3600, check=False
        )

    def prepare(self, *args):
        return subprocess.run(
            [str(CLI), "prepare", *map(str, args)], capture_output=True, timeout=3600, check=False
        )

    @unittest.skipUnless(PROBE, "requires the accepted-state comparison probe")
    def test_split_reference_comparison(self):
        # V-USE, FD-09: authenticated records and a published CSV have
        # independent comparison paths. No new public report is implied.
        case, documents = split_displacement_references()
        paths = {}
        for role in ("cli", "python", "internal"):
            folder = self.root / role
            folder.mkdir()
            for name, data in documents.items():
                (folder / name).write_bytes(data)
            path = folder / "case.json"
            path.write_bytes(encode(case))
            requirement = folder / "requests.json"
            requirement.write_bytes(encode(requests(path)))
            paths[role] = (path, requirement)
        owner = uvlas.load_case(paths["python"][0]).value
        for name in documents:
            (self.root / "python" / name).write_bytes(b"replaced after loading")
        with ThreadPoolExecutor(max_workers=2) as pool:
            internal = pool.submit(
                subprocess.check_output,
                [PROBE, "--split"],
                cwd=self.root / "internal",
                timeout=7300,
            )
            cli = pool.submit(self.invoke, paths["cli"][0], "--si-requirements", paths["cli"][1])
            reply = uvlas.run(owner, si_requirements=paths["python"][1])
            self.assertTrue(reply.ok, reply.diagnostic)
            output = cli.result()
            self.assertEqual(output.returncode, 0, output.stderr)
            comparison = internal.result()

        def results(role):
            return {p.name: p.read_bytes() for p in (self.root / role / "results").iterdir()}

        files = results("cli")
        self.assertEqual(files, results("python"))
        self.assertEqual(
            set(files), {"status.json", "provenance.json", "resolved-case.json", "observations.csv"}
        )
        self.assertEqual(files["status.json"], reply.value)
        self.assertEqual(uvlas.inspect_result(self.root / "cli/results").value, reply.value)
        self.assertTrue(json.loads(reply.value)["completed"])
        self.check_split_comparison(files, documents, comparison)

    def split_csv_errors(self, files, documents):
        case = json.loads(
            json.loads(files["resolved-case.json"])["original_case_utf8"], parse_float=Fraction
        )
        self.assertEqual(case["model"]["geometry"][0]["reference_length"], 1)
        self.assertEqual(case["units"]["length"], "m")
        # Static zero quantities on a one-metre plate, A5-01.
        fixed = Fraction(1, 10**10)
        expected = {}
        rows = list(csv.DictReader(files["observations.csv"].decode().splitlines()))
        self.assertEqual(len(rows), 9)
        for index in (1, 2, 0):
            declaration = case["observations"][index]
            identifier = declaration["id"]
            binding = declaration["comparison"]["reference"]
            source = binding["source"]
            data = documents[source["path"]]
            self.assertEqual(hashlib.sha256(data).hexdigest(), source["sha256"])
            doc = json.loads(data, parse_float=Fraction)
            (record,) = [r for r in doc["observations"] if r["id"] == identifier]
            selected = {v["name"]: v for v in record["components"]}
            self.assertEqual(binding["columns"], list(reversed(selected)))
            budget = declaration["budget"]
            for i, axis in enumerate("xyz"):
                row = rows.pop(0)
                self.assertEqual((row["observation"], int(row["component"])), (identifier, i))
                self.assertEqual(row["reference_point"], f"/observations/{index}/point")
                self.assertEqual(
                    (row["quantity"], row["unit"], row["basis"]), ("displacement", "m", "world")
                )
                # Zero load and no prescribed support motion. Both the
                # displacement and the enclosure width are exactly zero.
                self.assertEqual(
                    tuple(Fraction(row[k]) for k in ("value_hi", "value_lo", "radius")), (0, 0, 0)
                )
                if axis not in selected:
                    continue
                component = selected[axis]
                self.assertEqual(component["unit"], "m")
                self.assertEqual(
                    binding["uncertainty"][binding["columns"].index(axis)], component["uncertainty"]
                )
                error = abs(component["value"]) + component["uncertainty"]
                limit = budget["absolute"][i] + budget["relative"][i] * budget["scale"][i]
                expected[identifier, i] = (error, limit, error <= limit, error <= fixed)
        self.assertEqual(len(expected), 5)
        self.assertEqual(
            [v[2:] for v in expected.values()],
            [(True, False), (True, True), (True, False), (True, True), (False, False)],
        )
        return expected

    def check_split_comparison(self, files, documents, comparison):
        expected = self.split_csv_errors(files, documents)
        actual = {}
        for line in comparison.decode().splitlines():
            identifier, axis, error, limit, policy, cap = line.split()
            key = (identifier, int(axis))
            self.assertNotIn(key, actual)
            actual[key] = (Fraction(error), Fraction(limit), int(policy), int(cap))
        self.assertEqual(actual, expected)

    def test_split_reference_diagnostics(self):
        # Invalid input must fail before opening the absent SI or checkpoint.
        case, documents = split_displacement_references()

        def check(changes, index, position):
            for name, data in (documents | changes).items():
                (self.root / name).write_bytes(data)
                for observation in case["observations"]:
                    source = observation["comparison"]["reference"]["source"]
                    if source["path"] == name:
                        source["sha256"] = hashlib.sha256(data).hexdigest()
            self.case.write_bytes(encode(case))
            before = {p: p.read_bytes() for p in self.root.iterdir()}
            expected = (
                f"observation reference format at {position} at "
                f"/observations/{index}/comparison/reference/source"
            )
            checkpoint = self.root / "checkpoint-1"
            for action in ("validate", "si-catalog", "prepare", "run", "resume"):
                args = [self.case]
                if action == "resume":
                    args = [checkpoint, "--case", self.case]
                if action not in ("validate", "si-catalog"):
                    args += ["--si-requirements", self.si]
                output = subprocess.run(
                    [CLI, action, *args], capture_output=True, check=False, timeout=15
                )
                self.assertEqual(output.returncode, 2, output.stderr)
                self.assertEqual(output.stdout, b"")
                self.assertEqual(output.stderr.rstrip(), f"{action}: {expected}".encode())
            for result in (
                uvlas.load_case(self.case),
                uvlas.case_from_dict(
                    json.loads(self.case.read_bytes(), parse_float=Decimal),
                    reference_root=self.root,
                ),
                uvlas.prepare(self.case, si_requirements=self.si),
                uvlas.run(self.case, si_requirements=self.si),
                uvlas.resume(checkpoint, case=self.case, si_requirements=self.si),
            ):
                self.assertFalse(result.ok)
                self.assertEqual(result.failure.code, uvlas.FailureCode.InvalidInput)
                self.assertEqual(result.diagnostic, expected)
            self.assertEqual(before, {p: p.read_bytes() for p in self.root.iterdir()})

        first, second = documents.values()
        check({"additional.json": second, "primary.json": first}, 0, "reference node 3")
        changed = json.loads(first)
        changed["observations"][1]["components"][0]["uncertainty"] = 1e-10
        check({"additional.json": encode(changed)}, 1, "reference node 35")
        changed["observations"].pop()
        check({"additional.json": encode(changed)}, 0, "reference node 3")
        changed["observations"] *= 2
        check({"additional.json": encode(changed)}, 0, "reference node 4")
        changed = json.loads(second)
        changed["observations"][0]["components"].append(
            {"name": "z", "unit": "m", "value": 0, "uncertainty": 0}
        )
        check({"primary.json": encode(changed)}, 2, "reference node 4")
        changed = json.loads(first)
        changed["observations"][0]["components"].pop()
        check({"additional.json": encode(changed)}, 0, "reference node 4")
        check({"primary.json": b"{"}, 2, "byte 1")

    def test_external_reference_admission(self):
        # Reject bad references before the preparation memory limit, the zero
        # iteration limit or the absent checkpoint. A regression must not run
        # the expensive reference preparation in this short test.
        case = flat_input(0)
        case["resources"]["maximum_memory_bytes"] = 8 << 20
        reference = zero_displacement_reference(case)
        comparison = self.root / "observations.json"
        comparison.write_bytes(reference)
        self.inputs(case)
        requirements = json.loads(self.si.read_bytes())
        checkpoint = self.root / "checkpoint-7"
        pointer = " at /observations/0/comparison/reference/source"

        def rejects(reason):
            files = {p: p.read_bytes() for p in self.root.iterdir()}
            for action in ("prepare", "run", "resume"):
                with self.subTest(action=action, reason=reason):
                    args = [self.case]
                    kwargs = {"si_requirements": self.si}
                    op = uvlas.Operation.PrepareModel
                    if action == "resume":
                        args = [checkpoint]
                        kwargs["case"] = self.case
                        op = uvlas.Operation.Recover
                    reply = getattr(uvlas, action)(*args, **kwargs)
                    self.assertFalse(reply.ok)
                    self.assertEqual(reply.failure.operation, op)
                    self.assertEqual(reply.failure.code, uvlas.FailureCode.InvalidInput)
                    self.assertEqual(reply.diagnostic, reason + pointer)
                    if action == "resume":
                        args.extend(["--case", self.case])
                    cli = subprocess.run(
                        [CLI, action, *args, "--si-requirements", self.si],
                        capture_output=True,
                        check=False,
                        timeout=15,
                    )
                    self.assertEqual(cli.returncode, 2, cli.stderr)
                    self.assertEqual(cli.stdout, b"")
                    self.assertEqual(cli.stderr.rstrip(), f"{action}: {reason}{pointer}".encode())
                    self.assertEqual(set(self.root.iterdir()), files.keys())
                    self.assertEqual({p: p.read_bytes() for p in files}, files)

        comparison.unlink()
        rejects("reference acquisition")
        comparison.write_bytes(reference + b" ")
        rejects("reference SHA-256 mismatch")
        # A syntactically valid reference for a different physical condition
        # still fails even after rebinding the outer file and Case hashes.
        other = flat_input(0)
        other["model"]["materials"][0]["young"] = 201
        replacement = zero_displacement_reference(other)
        self.assertNotEqual(replacement, reference)
        comparison.write_bytes(replacement)
        declaration = case["observations"][0]["comparison"]["reference"]["source"]
        declaration["sha256"] = hashlib.sha256(replacement).hexdigest()
        original = encode(case)
        self.case.write_bytes(original)
        requirements.update(
            source_sha256=hashlib.sha256(original).hexdigest(), source_byte_count=len(original)
        )
        self.si.write_bytes(encode(requirements))
        rejects("observation reference format at reference node 2")
        comparison.write_bytes(reference)
        declaration["sha256"] = hashlib.sha256(reference).hexdigest()
        self.inputs(case)
        missing = uvlas.resume(checkpoint, case=self.case, si_requirements=self.si)
        self.assertFalse(missing.ok)
        self.assertEqual(missing.failure.code, uvlas.FailureCode.CheckpointCorrupt)
        self.assertEqual(missing.diagnostic, "checkpoint admission")
        cli = subprocess.run(
            [CLI, "resume", checkpoint, "--case", self.case, "--si-requirements", self.si],
            capture_output=True,
            check=False,
            timeout=15,
        )
        self.assertEqual(cli.returncode, 6, cli.stderr)
        self.assertEqual(cli.stdout, b"")
        self.assertEqual(cli.stderr.rstrip(), b"resume: checkpoint admission")
        self.assertFalse(self.output.exists())

    def chain_input(self):
        # IO4-01/02/03, BM-D06, CN-D04. Keep the dead forces and explicitly
        # request a structural equilibrium instead of a transient history.
        fixture = Path(__file__).resolve().parents[1] / "io/fixtures/nastran-weld-v1"
        deck = self.root / "chain.bdf"
        mapping = self.root / "chain.json"
        deck.write_bytes((fixture / deck.name).read_bytes())
        mapping.write_bytes((fixture / mapping.name).read_bytes())
        case = json.loads((fixture / "case.json").read_bytes())
        del case["initial"], case["analysis"]["intervals"]
        case["analysis"].update(kind="static", speed={"kind": "none"})
        case["observations"][0]["comparison"].update(window=[0, 0], side="right")

        return case

    @staticmethod
    def chain_reaction():
        fixture = (
            Path(__file__).resolve().parents[1] / "io/fixtures/r05-dead-traction-v1/parametric"
        )
        reaction = json.loads((fixture / "case.json").read_bytes())["observations"][1]
        reaction["comparison"]["reference"] = {"kind": "none"}
        reaction.update(id="7", origin=[0, 1, 2])
        return reaction

    def test_static_chain_frames(self):
        # FD-09, IO4-03, IO4-05. A GRID position passes through a translated
        # rectangular frame, separately from the requested output basis.
        case = self.chain_input()
        deck = self.root / "chain.bdf"
        source = deck.read_bytes()
        geometry = case["model"]["geometry"][0]

        def replace_deck(data):
            deck.write_bytes(data)
            geometry["deck"]["sha256"] = hashlib.sha256(data).hexdigest()
            self.inputs(case)

        world = case["observations"][0]
        world["id"] = "18446744073709551615"
        position = copy.deepcopy(world)
        position.update(
            id="3",
            basis={"kind": "explicit", "rotation": [[0.6, 0, -0.8], [0.8, 0, 0.6], [0, -1, 0]]},
        )
        delta = copy.deepcopy(world)
        delta.update(
            id="4",
            quantity="displacement",
            basis={"kind": "explicit", "rotation": [[0, -1, 0], [1, 0, 0], [0, 0, 1]]},
        )
        reaction = self.chain_reaction()
        reaction["basis"] = copy.deepcopy(position["basis"])
        case["observations"].extend([position, delta, reaction])
        case["output"]["observations"]["observations"] = ["7", "4", "3", world["id"]]
        self.inputs(case)
        baseline = uvlas.run(self.case, si_requirements=self.si)
        self.assertTrue(baseline.ok, baseline.diagnostic)
        original = self.output.rename(self.root / "basic")
        # O=(1,2,3); e1=Y, e2=-X, e3=Z. The world coordinates of
        # (-2,1-s,-3) in this frame are (s,0,0) for every GRID.
        header = b"CORD2R,50,0,1.,2.,3.,1.,2.,4.\n,1.,3.,3.\n"
        grids = b"".join(f"GRID,{11 + i},50,-2.,{1 - 0.25 * i},-3.\n".encode() for i in range(5))
        local = header + grids + source[source.index(b"MAT1") :]
        replace_deck(local)
        prepare = self.prepare(self.case, "--si-requirements", self.si)
        self.assertEqual(prepare.returncode, 0, prepare.stderr)
        owner = uvlas.load_case(self.case).value
        self.assertTrue(uvlas.prepare(owner, si_requirements=self.si).ok)
        req = json.loads(self.si.read_bytes())
        frames = [q for q in req["quantities"] if "/basis/rotation/" in q["path"]]
        self.assertEqual(len(frames), 27)
        self.assertEqual({tuple(q["dimension"]) for q in frames}, {(0, 0, 0, 0)})
        cli = self.invoke(self.case, "--si-requirements", self.si)
        self.assertEqual(cli.returncode, 0, cli.stderr)
        files = {p.name: p.read_bytes() for p in self.output.iterdir()}
        self.assertEqual(files["observations.csv"], (original / "observations.csv").read_bytes())
        self.output.rename(self.root / "cli")
        py = uvlas.run(owner, si_requirements=self.si)
        self.assertTrue(py.ok, py.diagnostic)
        self.assertEqual({p.name: p.read_bytes() for p in self.output.iterdir()}, files)
        self.output.rename(self.root / "owned")
        shift = Fraction(9, 8000)
        tip = 1 + shift
        # The arm from (0,1,2) to the clamp is (0,-1,-2), the force
        # is (-30,0,0) and the world moment is (0,60,-30).
        expected = [
            ("7", 3, (-18, 0, 24, 48, 30, 36)),
            ("4", 2, (0, -shift, 0)),
            ("3", 1, (3 * tip / 5, 0, -4 * tip / 5)),
            (world["id"], 0, (tip, 0, 0)),
        ]
        rows = list(csv.DictReader(files["observations.csv"].decode().splitlines()))
        self.assertEqual(len(rows), 15)
        for identifier, index, components in expected:
            for j, value in enumerate(components):
                row = rows.pop(0)
                self.assertEqual(row["observation"], identifier)
                self.assertEqual(row["component"], str(j))
                self.assertEqual(row["basis"], f"/observations/{index}/basis" if index else "world")
                hi, lo, r = (Fraction(float(row[k])) for k in ("value_hi", "value_lo", "radius"))
                factor = Fraction(2) ** int(row["exponent2"])
                self.assertLessEqual(abs((hi + lo) * factor - value), r * factor)
                self.assertLessEqual(r * factor, Fraction(1, 10**14))
        # Keep the selected world row unchanged; preparation must still
        # check all declared frames before any result can be consumed.
        case["output"]["observations"]["observations"] = [world["id"]]
        for number, rotation in enumerate(
            (
                [[-1, 0, 0], [0, 1, 0], [0, 0, 1]],
                [[1, 0, 0], [0, 1, 0], [0, 0, 1.000000000000001]],
                [[1, 0.6, 0], [0, 0.8, 0], [0, 0, 1]],
            )
        ):
            delta["basis"]["rotation"] = rotation
            self.inputs(case)
            for action in ("prepare", "run"):
                cli = getattr(self, "prepare" if action == "prepare" else "invoke")(
                    self.case, "--si-requirements", self.si
                )
                self.assertEqual(cli.returncode, 3, cli.stderr)
                if action == "run":
                    self.assertFalse((self.output / "observations.csv").exists())
                    self.output.rename(self.root / f"bad-cli{number}")
                py = getattr(uvlas, action)(self.case, si_requirements=self.si)
                self.assertFalse(py.ok)
                self.assertEqual(py.failure.code, uvlas.FailureCode.GeometryInvalid)
                self.assertEqual(py.failure.operation, uvlas.Operation.PrepareModel)
                if action == "run":
                    self.assertFalse((self.output / "observations.csv").exists())
                    self.output.rename(self.root / f"bad-py{number}")
                self.assertFalse(self.output.exists())

    def test_static_chain_run(self):
        # IO4-01/02/05, FD-09/11, BM-D06, CN-D04. The declared joint graph
        # carries 30, 30, 20, 20 N. K11 is 20000 N except for the last bar.
        case = self.chain_input()
        # This direct solve starts no Newton iteration. test_exhausted uses
        # the same limit with a flat plate that does need an iteration.
        case["resources"]["maximum_total_iterations"] = 0
        point = case["observations"][0]
        x = Fraction()
        expected = []
        for i, (n, ea) in enumerate(
            zip((30, 30, 20, 20), (20000, 20000, 20000, 40000), strict=True)
        ):
            x += Fraction(n, 4 * ea)
            if i == 3:
                expected.insert(0, ("position", (1 + x, 0, 0)))
            row = copy.deepcopy(point)
            row.update(id=str(i + 2), quantity="displacement")
            row["point"]["target"]["id"] = str(i + 1)
            case["observations"].append(row)
            expected.append(("displacement", (x, 0, 0)))
        mid = copy.deepcopy(row)
        mid["id"] = "6"
        mid["point"]["coordinates"][0] = 0.125
        case["observations"].append(mid)
        expected.append(("displacement", (x - Fraction(20, 8 * 40000), 0, 0)))
        reaction = self.chain_reaction()
        case["observations"].append(reaction)
        expected.append(("reaction", (-30, 0, 0, 0, 60, -30)))
        case["output"]["observations"]["observations"] = [str(i) for i in range(7, 0, -1)]
        self.inputs(case)
        before = self.case.read_bytes()
        result = self.invoke(self.case, "--si-requirements", self.si)
        self.assertEqual(result.returncode, 0, result.stderr)
        files = {p.name: p.read_bytes() for p in self.output.iterdir()}
        status = json.loads(files["status.json"])
        self.assertTrue(status["completed"])
        self.assertIsNone(status["failure"])
        self.assertEqual(status["exit_code"], 0)
        self.assertEqual(
            json.loads(files["resolved-case.json"])["original_case_utf8"].encode(), before
        )
        rows = list(csv.DictReader(files["observations.csv"].decode().splitlines()))
        self.assertEqual(len(rows), 24)
        self.assertEqual(
            {(r["time_hi_s"], r["time_lo_s"], r["segment"]) for r in rows},
            {("0", "0", "0")},
        )
        for i in reversed(range(7)):
            kind, values = expected[i]
            for component, exact in enumerate(values):
                r = rows.pop(0)
                self.assertEqual(r["observation"], str(i + 1))
                self.assertEqual(r["component"], str(component))
                suffix = "point" if kind != "reaction" else "origin"
                self.assertEqual(r["reference_point"], f"/observations/{i}/{suffix}")
                if kind == "reaction":
                    self.assertEqual(
                        r["quantity"], "reaction_force" if component < 3 else "reaction_moment"
                    )
                    self.assertEqual(r["unit"], "N" if component < 3 else "N*m")
                else:
                    self.assertEqual(r["quantity"], kind)
                    self.assertEqual(r["unit"], "m")
                self.assertEqual(
                    (r["basis"], r["checkpoint"], r["representation"]), ("world", "0", "two_word")
                )
                hi, lo, radius = (Fraction(float(r[k])) for k in ("value_hi", "value_lo", "radius"))
                scale = Fraction(2) ** int(r["exponent2"])
                self.assertLessEqual(abs((hi + lo) * scale - exact), radius * scale)
                self.assertLessEqual(radius * scale, Fraction(1, 10**14))

        self.output.rename(self.root / "cli")
        owner = uvlas.load_case(self.case).value
        snapshot = uvlas.case_from_dict(
            json.loads(before, parse_float=Decimal), reference_root=self.root
        )
        self.assertTrue(snapshot.ok, snapshot.diagnostic)
        for name in ("chain.bdf", "chain.json"):
            (self.root / name).write_bytes(b"invalid")
        self.case.write_bytes(b"invalid")
        py = uvlas.run(owner, si_requirements=self.si)
        self.assertTrue(py.ok, py.diagnostic)
        self.assertEqual(uvlas.inspect_result(self.output).value, py.value)
        self.assertEqual(files, {p.name: p.read_bytes() for p in self.output.iterdir()})
        self.output.rename(self.root / "owned")
        self.si.write_bytes(encode(owned_requests(snapshot.value)))
        py = uvlas.run(snapshot.value, si_requirements=self.si)
        self.assertTrue(py.ok, py.diagnostic)
        self.assertEqual((self.output / "observations.csv").read_bytes(), files["observations.csv"])
        self.output.rename(self.root / "dictionary")
        case["model"]["geometry"].clear()
        self.inputs(case)
        py = uvlas.run(self.case, si_requirements=self.si)
        self.assertTrue(py.ok, py.diagnostic)
        self.assertEqual((self.output / "observations.csv").read_bytes(), files["observations.csv"])

        self.output.rename(self.root / "native")
        # Rotate about z, then translate the clamp to (1,2,3). The moment
        # arm about the same declared observation origin is now (1,1,1).
        for beam in case["model"]["beams"]:
            for node in beam["nodes"]:
                node["rotation"] = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
                node["origin"] = [1, 2 + node["origin"][0], 3]
        case["model"]["supports"][0]["motion"]["origin"] = case["model"]["beams"][0]["nodes"][0]
        for load in case["analysis"]["loads"]:
            vector = load["series"]["value"]
            vector[0], vector[1] = vector[1], vector[0]
        case["output"]["observations"]["observations"] = ["1", "5", "7"]
        self.inputs(case)
        result = self.invoke(self.case, "--si-requirements", self.si)
        self.assertEqual(result.returncode, 0, result.stderr)
        transformed = list(
            csv.DictReader((self.output / "observations.csv").read_text().splitlines())
        )
        rotated = (1, 3 + x, 3, 0, x, 0, 0, -30, 0, 30, 0, -30)
        for r, exact in zip(transformed, rotated, strict=True):
            hi, lo, radius = (Fraction(float(r[k])) for k in ("value_hi", "value_lo", "radius"))
            scale = Fraction(2) ** int(r["exponent2"])
            self.assertLessEqual(abs((hi + lo) * scale - exact), radius * scale)
            self.assertLessEqual(radius * scale, Fraction(1, 10**14))

    def test_static_chain_rejection(self):
        case = self.chain_input()
        invalid = copy.deepcopy(case)
        invalid["analysis"]["loads"][1]["series"]["value"][0] = -40000
        later = copy.deepcopy(case)
        later["observations"][0]["comparison"]["window"] = [1, 1]
        outside = copy.deepcopy(case)
        outside["observations"][0]["point"]["coordinates"][0] = 0.5
        for doc, code, status in (
            (invalid, uvlas.FailureCode.GeometryInvalid, 3),
            (later, uvlas.FailureCode.Unsupported, 2),
            (outside, uvlas.FailureCode.InvalidInput, 2),
        ):
            self.inputs(doc)
            cli = self.invoke(self.case, "--si-requirements", self.si)
            self.assertEqual(cli.returncode, status, cli.stderr)
            files = {p.name: p.read_bytes() for p in self.output.iterdir()}
            self.assertNotIn("observations.csv", files)
            self.assertFalse(json.loads(files["status.json"])["completed"])
            self.output.rename(self.root / ("cli" + str(code)))
            py = uvlas.run(self.case, si_requirements=self.si)
            self.assertFalse(py.ok)
            self.assertEqual(py.failure.code, code)
            self.assertEqual(py.failure.operation, uvlas.Operation.LinearizeEquilibrium)
            self.assertEqual(files, {p.name: p.read_bytes() for p in self.output.iterdir()})
            self.output.rename(self.root / ("py" + str(code)))

    def test_static_chain_preparation(self):
        fixture = Path(__file__).resolve().parents[1] / "io/fixtures/nastran-weld-v1"
        case = self.chain_input()
        deck = self.root / "chain.bdf"
        mapping = self.root / "chain.json"

        def check(document, code=None, exit_code=2):
            self.inputs(document)
            before = {p: p.read_bytes() for p in self.root.iterdir()}
            result = self.prepare(self.case, "--si-requirements", self.si)
            py = uvlas.prepare(self.case, si_requirements=self.si)
            if code is None:
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout.strip(), b"Case preparation succeeded.")
                self.assertTrue(py.ok, py.diagnostic)
                self.assertIsNone(py.value)
            else:
                self.assertEqual(result.returncode, exit_code, result.stderr)
                self.assertFalse(py.ok)
                self.assertEqual(py.failure.code, code)
                self.assertEqual(py.failure.operation, uvlas.Operation.PrepareModel)
                self.assertEqual(py.diagnostic, "beam chain reference")
                self.assertEqual(result.stderr.rstrip(), b"prepare: beam chain reference")
            self.assertEqual({p: p.read_bytes() for p in self.root.iterdir()}, before)

        check(case)
        direct = copy.deepcopy(case)
        direct["model"]["geometry"].clear()
        check(direct)
        invalid = uvlas.FailureCode.InvalidInput
        unsupported = uvlas.FailureCode.Unsupported
        limited = copy.deepcopy(case)
        limited["resources"]["maximum_memory_bytes"] = 24 << 20
        check(limited, uvlas.FailureCode.ResourceExceeded, 5)
        wrong = copy.deepcopy(case)
        wrong["model"]["beams"][0]["section"]["stiffness"][0][0] = 20001
        check(wrong, invalid)
        shifted = copy.deepcopy(case)
        shifted["model"]["joints"][0]["relative"]["origin"][0] = 0.001
        check(shifted, invalid)
        unbound = copy.deepcopy(case)
        unbound["model"]["joints"].pop()
        check(unbound, unsupported)
        free = copy.deepcopy(case)
        free["model"]["supports"][0]["components"].remove(0)
        check(free, unsupported)
        wrong_frame = copy.deepcopy(case)
        wrong_frame["model"]["supports"][0]["motion"]["origin"]["origin"][0] = 1
        check(wrong_frame, invalid)
        transverse = copy.deepcopy(case)
        transverse["analysis"]["loads"][0]["series"]["value"] = [0, 10, 0]
        check(transverse, unsupported)

        # The inputs and SI requests survive replacement of all three files.
        self.inputs(case)
        file_owner = uvlas.load_case(self.case).value
        dictionary = json.loads(self.case.read_bytes(), parse_float=Decimal)
        snapshot = uvlas.case_from_dict(dictionary, reference_root=self.root)
        self.assertTrue(snapshot.ok, snapshot.diagnostic)
        dictionary.clear()
        changed = copy.deepcopy(case)
        data = deck.read_bytes().replace(b"1000000.,400000.", b"2000000.,800000.")
        deck.write_bytes(data)
        geometry = changed["model"]["geometry"][0]
        geometry["deck"]["sha256"] = hashlib.sha256(data).hexdigest()
        check(changed, invalid)
        deck.write_bytes((fixture / deck.name).read_bytes())
        changed = copy.deepcopy(case)
        data = deck.read_bytes() + b"CBEAM,105,21,11,12,0.,1.,0.\n"
        deck.write_bytes(data)
        changed["model"]["geometry"][0]["deck"]["sha256"] = hashlib.sha256(data).hexdigest()
        check(changed, invalid)
        for path in (deck, mapping, self.case):
            path.write_bytes(b"invalid")
        for owner in (file_owner, snapshot.value):
            self.si.write_bytes(encode(owned_requests(owner)))
            again = uvlas.prepare(owner, si_requirements=self.si)
            self.assertTrue(again.ok, again.diagnostic)
        self.assertFalse(self.output.exists())

    def test_prepare_inputs(self):
        self.inputs(flat_input(0))
        flag = "--si-requirements"
        for args in (
            (self.case,),
            (self.case, flag, self.si, flag, self.si),
            (flag, flag, self.si),
        ):
            rejected = self.prepare(*args)
            self.assertEqual(rejected.returncode, 2)
            self.assertIn(b"Usage:", rejected.stderr)
        with self.assertRaises(TypeError):
            uvlas.prepare(self.case)
        with self.assertRaises(TypeError):
            uvlas.prepare(self.case, self.si)

        def rejects(exit_code, code, stage):
            original = self.case.read_bytes()
            requirements = self.si.read_bytes()
            cli = self.prepare(self.case, flag, self.si)
            self.assertEqual(cli.returncode, exit_code, cli.stderr)
            self.assertEqual(cli.stdout, b"")
            self.assertIn(stage, cli.stderr)
            checked = uvlas.prepare(self.case, si_requirements=self.si)
            self.assertFalse(checked.ok)
            self.assertEqual(checked.failure.code, code)
            self.assertEqual(checked.failure.operation, uvlas.Operation.PrepareModel)
            self.assertEqual(cli.stderr.rstrip(), b"prepare: " + checked.diagnostic.encode())
            self.assertEqual(self.case.read_bytes(), original)
            self.assertEqual(self.si.read_bytes(), requirements)
            self.assertEqual(set(self.root.iterdir()), {self.case, self.si})

        document = json.loads(self.si.read_bytes())
        document["source_sha256"] = "0" * 64
        self.si.write_bytes(encode(document))
        rejects(2, uvlas.FailureCode.InvalidInput, b"SI requirements")

        for change in (
            {"layers": []},
            {"reference_geometry": False},
            {"current_geometry": False},
            {"every_steps": 2},
        ):
            with self.subTest(visualization=change):
                case = flat_input(0)
                view = case["output"]["visualization"]
                view.update(
                    enabled=True, layers=["1"], reference_geometry=True, current_geometry=True
                )
                view.update(change)
                self.inputs(case)
                rejects(2, uvlas.FailureCode.Unsupported, b"static output policy")

        case = flat_input(0)
        case["resources"]["maximum_memory_bytes"] = 8 << 20
        self.inputs(case)
        rejects(5, uvlas.FailureCode.ResourceExceeded, b"flat reference")

        # A repeated matrix row is valid JSON/schema but not a right-handed frame.
        case = flat_input(0)
        case["model"]["geometry"][0]["frame"]["rotation"][1] = [1, 0, 0]
        self.inputs(case)
        self.assertEqual(
            subprocess.run(
                [CLI, "validate", self.case], capture_output=True, check=False, timeout=15
            ).returncode,
            0,
        )
        rejects(3, uvlas.FailureCode.GeometryInvalid, b"flat reference")

    def test_r05_si_conversion(self):
        # IO4-01, IO4-02, IO4-04, FD-10. Use the frozen declarations rather
        # than populating the request from the product SI catalog.
        root = Path(__file__).resolve().parents[2]
        fixtures = root / "tests/io/fixtures/r05-dead-traction-v1"
        reference = root / "docs/verification/IM-06/r05-si-requirements-v1/reference.py"
        oracle = runpy.run_path(str(reference))
        generated = self.root / "reference"
        oracle["generate"](fixtures, generated)
        common = None
        for kind, count in (("parametric", 273), ("gmsh", 275), ("nastran", 273)):
            with self.subTest(kind=kind):
                folder = generated / kind
                request = json.loads((folder / "requirements.json").read_bytes())
                expected = json.loads((folder / "oracle.json").read_bytes())["quantities"]
                self.assertEqual(len(expected), count)
                # Only the iteration cap changes. The resulting failed run
                # publishes the SI ledger before the first Newton correction.
                raw = (fixtures / kind / "case.json").read_bytes()
                token = b'"maximum_total_iterations":1000'
                self.assertEqual(raw.count(token), 1)
                raw = raw.replace(token, b'"maximum_total_iterations":0')
                request.update(
                    source_byte_count=len(raw), source_sha256=hashlib.sha256(raw).hexdigest()
                )
                request["quantities"].reverse()
                cli, python = (
                    self.r05_ledger(fixtures / kind, raw, request, role, oracle["THICKNESS"])
                    for role in ("cli", "python")
                )
                self.assertEqual(cli, python)
                rows = json.loads(cli)["quantities"]
                for row, required, ref in zip(
                    rows, reversed(request["quantities"]), expected, strict=True
                ):
                    self.assertEqual(row["path"], ref["path"])
                    self.assertEqual(
                        {"path": row["path"], "dimension": row["dimension"], **row["requirements"]},
                        required,
                    )
                    self.check_r05_interval(row["enclosure"], ref)
                shared = {
                    q["path"]: q["enclosure"]
                    for q in rows
                    if not q["path"].startswith("/model/geometry/1/")
                }
                self.assertEqual(len(shared), 273)
                if common is None:
                    common = shared
                self.assertEqual(shared, common)

    def r05_ledger(self, fixture, raw, request, role, thickness):
        folder = self.root / f"{fixture.name}-{role}"
        shutil.copytree(fixture, folder)
        case = folder / "case.json"
        case.write_bytes(raw)
        source = {p: p.read_bytes() for p in folder.iterdir() if p.is_file()}
        output = folder / "results"

        def run(document, diagnostic, code, exit_code):
            payload = encode(document)
            self.si.write_bytes(payload)
            if role == "cli":
                reply = self.invoke(case, "--si-requirements", self.si)
                self.assertEqual(reply.returncode, exit_code, reply.stderr)
                self.assertEqual(reply.stdout, b"")
                self.assertEqual(reply.stderr.rstrip(), f"run: {diagnostic}".encode())
            else:
                reply = uvlas.run(case, si_requirements=self.si)
                self.assertFalse(reply.ok)
                self.assertEqual(reply.failure.code, code)
                self.assertEqual(reply.diagnostic, diagnostic)
                if code == uvlas.FailureCode.ResourceExceeded:
                    self.assertEqual(
                        reply.failure.details["resources"],
                        {"kind": uvlas.ResourceKind.Iterations, "required": 1, "observed": 0},
                    )
            self.assertEqual(self.si.read_bytes(), payload)
            self.assertEqual({p: p.read_bytes() for p in source}, source)

        for i in range(4):
            path = thickness + str(i)
            rows = request["quantities"].copy()
            index = next(j for j, q in enumerate(rows) if q["path"] == path)
            rows[index] = rows[index] | {"absolute": "0", "relative": "0"}
            diagnostic = f"SI requirements at /quantities/{index} Case {path}"
            run(
                request | {"quantities": rows}, diagnostic, uvlas.FailureCode.PrecisionUnresolved, 4
            )
            self.assertFalse(output.exists())

        run(request, "flat equilibrium", uvlas.FailureCode.ResourceExceeded, 5)
        self.assertFalse((output / "observations.csv").exists())
        status = json.loads(uvlas.inspect_result(output).value)
        self.assertFalse(status["completed"])
        self.assertEqual(
            status["failure"]["details"]["resources"],
            {"kind": "Iterations", "required": "1", "observed": "0"},
        )
        return uvlas.inspect_result(output, resolved_case=True).value

    def check_r05_interval(self, interval, ref):
        two = ref["words"] == 2
        self.assertEqual(interval["representation"], "TwoWord" if two else "Binary64")
        self.assertEqual(int(interval["exponent2"]), ref["q"])

        def word(key):
            return struct.unpack(">d", bytes.fromhex(interval[key]))[0]

        high = word("high_bits" if two else "center_bits")
        low = word("low_bits") if two else 0.0
        self.assertEqual(high.hex(), ref["high"])
        self.assertEqual(low.hex(), ref["low"])
        factor = Fraction(2) ** ref["q"]
        exact = Fraction(ref["exact"])
        center = (Fraction(high) + Fraction(low)) * factor
        radius = Fraction(word("radius_bits")) * factor
        self.assertLessEqual(abs(center - exact), radius, ref["path"])
        self.assertLessEqual(radius, (1 + abs(exact)) / 10**25, ref["path"])

    def test_si_file_precision(self):
        # FD-10, IO4-01, IO4-02. Zero Newton iterations lets us inspect the
        # converted quantities before any equilibrium update can hide an error.
        for unit, number, exact in (
            ("mm", b"500", Fraction(500, 1000)),
            ("in", b"1.20", Fraction(120, 100) * Fraction(254, 10000)),
        ):
            with self.subTest(unit=unit):
                self.check_si_precision(unit, number, exact)

    def check_si_precision(self, unit, number, exact):
        case = flat_input(0)
        case["units"]["length"] = unit
        case["model"]["geometry"][0]["reference_length"] = "LENGTH"
        cap = 65536
        case["resources"]["input"]["maximum_source_bytes"] = cap
        raw = encode(case).replace(b'"LENGTH"', number)
        path = "/model/geometry/0/reference_length"
        intervals = [
            self.run_si_precision(role, unit, raw, cap, path)
            for role in ("cli", "path", "owned", "dict")
        ]
        for interval in intervals[1:]:
            self.assertEqual(interval, intervals[0])
        interval = intervals[0]

        def word(name):
            return Fraction(struct.unpack(">d", bytes.fromhex(interval[name]))[0])

        center = word("center_bits") if unit == "mm" else word("high_bits") + word("low_bits")
        scale = Fraction(2) ** int(interval["exponent2"])
        radius = word("radius_bits") * scale
        self.assertLessEqual(abs(center * scale - exact), radius)
        if unit == "mm":
            self.assertEqual(radius, 0)
        else:
            self.assertGreater(radius, 0)
            self.assertLessEqual(radius, Fraction(1, 10**25))

    def run_si_precision(self, role, unit, raw, cap, path):
        folder = self.root / f"{unit}-{role}"
        folder.mkdir()
        source = folder / "case.json"
        source.write_bytes(raw)
        if role == "dict":
            document = json.loads(raw, parse_float=Decimal)
            owner = uvlas.case_from_dict(document, reference_root=folder).value
            document.clear()
        else:
            owner = uvlas.load_case(source).value
        catalog = uvlas.si_catalog(owner).value
        request = owned_requests(owner)
        request["quantities"].reverse()
        rows = request["quantities"]
        index = next(i for i, q in enumerate(rows) if q["path"] == path)
        self.assertEqual(rows[index]["dimension"], [1, 0, 0, 0])
        rows[index].update(absolute="0", relative="0")
        output = folder / "results"

        def attempt(size, diagnostic, code, exit_code):
            payload = encode(request).ljust(size, b" ")
            self.assertEqual(len(payload), size)
            self.si.write_bytes(payload)
            if role == "cli":
                cli = self.invoke(source, "--si-requirements", self.si)
                self.assertEqual(cli.returncode, exit_code, cli.stderr)
                self.assertEqual(cli.stdout, b"")
                self.assertEqual(cli.stderr.rstrip(), f"run: {diagnostic}".encode())
            else:
                reply = uvlas.run(source if role == "path" else owner, si_requirements=self.si)
                self.assertFalse(reply.ok)
                self.assertEqual(reply.failure.code, code)
                self.assertEqual(reply.diagnostic, diagnostic)
            self.assertEqual(source.read_bytes(), raw)
            self.assertEqual(self.si.read_bytes(), payload)
            self.assertEqual(uvlas.si_catalog(owner).value, catalog)

        limited = uvlas.FailureCode.ResourceExceeded
        attempt(cap + 1, "SI requirements", limited, 5)
        self.assertFalse(output.exists())
        if unit == "in":
            failure = f"SI requirements at /quantities/{index} Case {path}"
            attempt(cap, failure, uvlas.FailureCode.PrecisionUnresolved, 4)
            self.assertFalse(output.exists())
            rows[index]["absolute"] = {"numerator": "1", "denominator": str(10**25)}
        attempt(cap, "flat equilibrium", limited, 5)
        self.assertEqual(
            {p.name for p in output.iterdir()},
            {"resolved-case.json", "provenance.json", "status.json"},
        )
        status = json.loads(uvlas.inspect_result(output).value)
        self.assertFalse(status["completed"])
        self.assertEqual(status["failure"]["code"], "ResourceExceeded")
        self.assertIsNone(status["last_accepted"])
        result = json.loads(uvlas.inspect_result(output, resolved_case=True).value)
        self.assertEqual(result["source"]["sha256"], owner.source_sha256.hex())
        [quantity] = [q for q in result["quantities"] if q["path"] == path]
        interval = quantity["enclosure"]
        self.assertEqual(interval["representation"], "Binary64" if unit == "mm" else "TwoWord")
        return interval

    def test_owned_prepare_inputs(self):
        case = flat_input(0)
        case["resources"]["maximum_memory_bytes"] = 8 << 20
        self.inputs(case)
        file = uvlas.load_case(self.case).value
        document = dict(reversed(case.items()))
        owned = uvlas.case_from_dict(document).value
        document.clear()
        self.assertNotEqual(owned.source_sha256, file.source_sha256)
        # No path conversion of an owned Case or traversal of a mutable caller dictionary.
        for args in ((owned,), (owned, self.si)):
            with self.assertRaises(TypeError):
                uvlas.prepare(*args)
        with self.assertRaises(TypeError):
            uvlas.prepare(case, si_requirements=self.si)
        self.case.write_bytes(b"invalid")
        for owner, other in ((file, owned), (owned, file)):
            before = uvlas.si_catalog(owner).value
            self.si.write_bytes(encode(owned_requests(other)))
            refused = uvlas.prepare(owner, si_requirements=self.si)
            self.assertFalse(refused.ok)
            self.assertEqual(refused.failure.code, uvlas.FailureCode.InvalidInput)
            self.assertEqual(refused.failure.operation, uvlas.Operation.PrepareModel)
            self.assertIn("SI requirements", refused.diagnostic)
            request = owned_requests(owner)
            request["quantities"].reverse()
            self.si.write_bytes(encode(request))
            # Conversion succeeded. The retained Case's own memory limit still applies.
            limited = uvlas.prepare(case=owner, si_requirements=self.si)
            self.assertFalse(limited.ok)
            self.assertEqual(limited.failure.code, uvlas.FailureCode.ResourceExceeded)
            self.assertEqual(limited.diagnostic, "flat reference")
            self.assertEqual(uvlas.si_catalog(owner).value, before)
        self.assertEqual(set(self.root.iterdir()), {self.case, self.si})

    def test_owned_run_roots(self):

        document = flat_input(0)
        document["output"]["directory"] = "nested/report"
        unrooted = uvlas.case_from_dict(document).value
        self.si.write_bytes(encode(owned_requests(unrooted)))
        decoy = self.root / "nested"
        decoy.mkdir()
        with chdir(self.root):
            denied = uvlas.run(unrooted, si_requirements=self.si.name)
        self.assertFalse(denied.ok)
        self.assertEqual(denied.failure.code, uvlas.FailureCode.InvalidInput)
        self.assertEqual(denied.diagnostic, "output root")
        self.assertFalse(any(decoy.iterdir()))
        with self.assertRaises(TypeError):
            uvlas.run(unrooted, self.si)
        with self.assertRaises(TypeError):
            uvlas.resume(self.root, case=unrooted, si_requirements=self.si)
        for kind in ("file", "dict"):
            folder = self.root / kind
            folder.mkdir()
            (folder / "nested").mkdir()
            if kind == "file":
                case = folder / "input.json"
                case.write_bytes(encode(document))
                owner = uvlas.load_case(case).value
            else:
                owner = uvlas.case_from_dict(document, reference_root=folder).value
            self.si.write_bytes(encode(owned_requests(owner)))
            if sys.platform == "linux":
                moved = folder.rename(self.root / f"{kind}-moved")
                (folder / "nested").mkdir(parents=True)
            else:
                moved = folder
            result = moved / "nested/report"
            with chdir(self.root):
                exhausted = uvlas.run(owner, si_requirements=self.si.name)
                self.assertFalse(exhausted.ok)
                self.assertEqual(exhausted.failure.code, uvlas.FailureCode.ResourceExceeded)
                self.assertEqual(exhausted.failure.operation, uvlas.Operation.LinearizeEquilibrium)
                inspected = uvlas.inspect_result(result)
                self.assertTrue(inspected.ok, inspected.diagnostic)
                status = inspected.value
                self.assertEqual(json.loads(status)["failure"]["code"], "ResourceExceeded")
                repeated = uvlas.run(owner, si_requirements=self.si.name)
                self.assertFalse(repeated.ok)
                self.assertEqual(repeated.diagnostic, "result publication")
                self.assertEqual(uvlas.inspect_result(result).value, status)
            self.assertFalse(any(decoy.iterdir()))
            if moved != folder:
                self.assertFalse(any((folder / "nested").iterdir()))
            if sys.platform == "linux":
                (moved / "nested").rename(moved / "saved")
                (moved / "nested").symlink_to(decoy, target_is_directory=True)
                escaped = uvlas.run(owner, si_requirements=self.si)
                self.assertFalse(escaped.ok)
                self.assertEqual(escaped.diagnostic, "result publication")
                self.assertFalse(any(decoy.iterdir()))
            del owner

    def test_owned_prepare_without_root(self):
        source = flat_input(0)
        owner = uvlas.case_from_dict(source).value
        request = owned_requests(owner)
        self.si.write_bytes(encode(request))
        source.clear()
        prepared = uvlas.prepare(owner, si_requirements=self.si)
        self.assertTrue(prepared.ok, prepared.diagnostic)
        self.assertIsNone(prepared.value)
        refused = uvlas.run(owner, si_requirements=self.si)
        self.assertFalse(refused.ok)
        self.assertEqual(refused.failure.code, uvlas.FailureCode.InvalidInput)
        self.assertEqual(refused.diagnostic, "output root")
        self.assertEqual(set(self.root.iterdir()), {self.si})

    def test_prepare_reference(self):
        # Neither preparation nor input validation enters the Newton iteration.
        self.inputs(flat_input(0))
        original = self.case.read_bytes()
        requirements = self.si.read_bytes()
        with ThreadPoolExecutor(max_workers=1) as pool:
            child = pool.submit(self.prepare, self.case, "--si-requirements", self.si)
            checked = uvlas.prepare(self.case, si_requirements=self.si)
            cli = child.result()
        self.assertEqual(cli.returncode, 0, cli.stderr)
        self.assertEqual(cli.stdout.rstrip(), b"Case preparation succeeded.")
        self.assertEqual(cli.stderr, b"")
        self.assertTrue(checked.ok, checked.diagnostic)
        self.assertIsNone(checked.value)
        self.assertEqual(self.case.read_bytes(), original)
        self.assertEqual(self.si.read_bytes(), requirements)
        self.assertEqual(set(self.root.iterdir()), {self.case, self.si})

    def test_inputs(self):
        self.inputs(flat_input(0))
        flag = "--si-requirements"
        for args in (
            (),
            (self.case,),
            (self.case, flag),
            (self.case, flag, self.si, flag, self.si),
            (flag, flag, self.si),
            (self.case, flag, flag),
        ):
            rejected = self.invoke(*args)
            self.assertEqual(rejected.returncode, 2)
            self.assertIn(b"Usage:", rejected.stderr)
        with self.assertRaises(TypeError):
            uvlas.run(self.case)
        with self.assertRaises(TypeError):
            uvlas.run(self.case, self.si)
        document = json.loads(self.si.read_bytes())
        document["source_sha256"] = "0" * 64
        self.si.write_bytes(encode(document))
        rejected = self.invoke(self.case, flag, self.si)
        self.assertEqual(rejected.returncode, 2, rejected.stderr)
        result = uvlas.run(self.case, si_requirements=self.si)
        self.assertFalse(result.ok)
        self.assertEqual(result.failure.operation, uvlas.Operation.PrepareModel)
        self.assertEqual(rejected.stderr.rstrip(), b"run: " + result.diagnostic.encode())
        self.assertFalse(self.output.exists())
        case = flat_input(0)
        case["output"]["checkpoint"] = {
            "kind": "on",
            "directory": "saved",
            "every_steps": 1,
            "retain": 1,
        }
        self.inputs(case)
        self.assertEqual(self.invoke(self.case, flag, self.si).returncode, 2)
        refused = uvlas.run(self.case, si_requirements=self.si)
        self.assertFalse(refused.ok)
        self.assertEqual(refused.failure.code, uvlas.FailureCode.Unsupported)
        self.assertEqual(set(self.root.iterdir()), {self.case, self.si})

    def check_run(self, iterations):
        self.inputs(flat_input(iterations))
        original = self.case.read_bytes()
        request_bytes = self.si.read_bytes()
        files = {"status.json", "provenance.json", "resolved-case.json"}
        if iterations:
            files.add("observations.csv")
        cli_root = self.root / "cli"
        cli_root.mkdir()
        cli_case = cli_root / self.case.name
        cli_case.write_bytes(original)
        with ThreadPoolExecutor(max_workers=1) as pool:
            child = pool.submit(self.invoke, cli_case, "--si-requirements", self.si)
            result = uvlas.run(self.case, si_requirements=self.si)
            cli = child.result()
        self.assertEqual(cli_case.read_bytes(), original)
        self.assertEqual(cli.returncode, 0 if iterations else 5, cli.stderr)
        self.assertEqual(cli.stdout, b"")
        initial = {p.name: p.read_bytes() for p in (cli_root / "results").iterdir()}
        self.assertEqual(set(initial), files)
        status = json.loads(initial["status.json"])
        self.assertEqual(status["completed"], bool(iterations))
        self.assertEqual(status["exit_code"], cli.returncode)
        self.assertEqual(
            status["provenance_sha256"], hashlib.sha256(initial["provenance.json"]).hexdigest()
        )
        provenance = json.loads(initial["provenance.json"])
        self.assertEqual(
            provenance["original_case"]["sha256"], hashlib.sha256(original).hexdigest()
        )
        self.assertEqual(
            provenance["resolved_case_sha256"],
            hashlib.sha256(initial["resolved-case.json"]).hexdigest(),
        )
        self.assertEqual(result.ok, bool(iterations), result.diagnostic)
        self.assertEqual(initial, {p.name: p.read_bytes() for p in self.output.iterdir()})
        self.assertEqual(self.case.read_bytes(), original)
        self.assertEqual(self.si.read_bytes(), request_bytes)
        self.assertEqual(uvlas.inspect_result(self.output).value, initial["status.json"])
        if not iterations:
            self.assertEqual(result.failure.code, uvlas.FailureCode.ResourceExceeded)
            self.assertEqual(result.failure.operation, uvlas.Operation.LinearizeEquilibrium)
            self.assertEqual(status["failure"]["code"], "ResourceExceeded")
            self.assertIsNone(status["last_accepted"])
            self.assertEqual(self.invoke(self.case, "--si-requirements", self.si).returncode, 6)
            self.assertEqual(initial, {p.name: p.read_bytes() for p in self.output.iterdir()})
            return
        self.assertIsNone(status["failure"])
        owned = result.value
        del result
        self.output.rename(self.root / "python")
        self.assertEqual(owned, initial["status.json"])
        rows = list(csv.DictReader(initial["observations.csv"].decode().splitlines()))
        self.assertEqual(len(rows), 3)
        for axis, row in enumerate(rows):
            self.assertEqual(row["quantity"], "displacement")
            self.assertEqual(row["component"], str(axis))
            self.assertEqual(row["unit"], "m")
            self.assertEqual(row["representation"], "two_word")
            for key in (
                "value_hi",
                "value_lo",
                "radius",
                "time_hi_s",
                "time_lo_s",
                "checkpoint",
                "segment",
            ):
                self.assertEqual(row[key], "0")

    def inspect(self, *args, stdout=subprocess.PIPE):
        return subprocess.run(
            [CLI, "inspect", self.output, *args],
            stdout=stdout,
            stderr=subprocess.PIPE,
            check=False,
            timeout=90,
        )

    def test_inspection(self):
        # The run reaches a real execution limit before its first Newton
        # correction. Its status, provenance and ledger must still be readable.
        self.inputs(flat_input(0))
        run = uvlas.run(self.case, si_requirements=self.si)
        self.assertFalse(run.ok)
        self.assertEqual(run.failure.code, uvlas.FailureCode.ResourceExceeded)
        status = self.output / "status.json"
        provenance = self.output / "provenance.json"
        resolved = self.output / "resolved-case.json"
        selected = (
            (status, (), {}),
            (provenance, ("--provenance",), {"provenance": True}),
            (resolved, ("--resolved-case",), {"resolved_case": True}),
        )
        self.assertEqual(json.loads(status.read_bytes())["exit_code"], 5)
        snapshots = []
        for path, args, selector in selected:
            wanted = path.read_bytes()
            cli = self.inspect(*args)
            self.assertEqual(cli.returncode, 0, cli.stderr)
            self.assertEqual(cli.stdout, wanted)
            reply = uvlas.inspect_result(self.output, **selector)
            self.assertTrue(reply.ok)
            self.assertEqual(reply.value, wanted)
            snapshots.append((reply.value, wanted))
        for target in (provenance, resolved):
            original = target.read_bytes()
            target.write_bytes(original + b" ")
            for _, args, selector in selected:
                cli = self.inspect(*args)
                self.assertEqual(cli.returncode, 6, cli.stderr)
                self.assertEqual(cli.stdout, b"")
                reply = uvlas.inspect_result(self.output, **selector)
                self.assertFalse(reply.ok)
                self.assertEqual(reply.failure.code, uvlas.FailureCode.InvalidInput)
            target.write_bytes(original)
        self.output.rename(self.root / "moved")
        for owned, wanted in snapshots:
            self.assertEqual(owned, wanted)

    def interrupt_inspection(self, resolved):
        # IO4-02. Signal only this process after the reader has opened
        # the largest accepted file. No assumption about disk or CPU speed.
        def reading():
            for fd in Path("/proc/self/fd").iterdir():
                try:
                    if fd.samefile(resolved):
                        return True
                except FileNotFoundError:
                    pass
            return False

        stop = threading.Event()

        def notify():
            while not stop.wait(0.002):
                if reading():
                    os.kill(os.getpid(), signal.SIGINT)
                    return

        class Cancelled(Exception):
            pass

        def handler(_signum, _frame):
            # A delayed signal after constructing the Python result would
            # still raise an exception but the file would already be closed.
            self.assertTrue(reading(), "SIGINT handled only after the read")
            raise Cancelled

        sender = threading.Thread(target=notify)
        saved = signal.signal(signal.SIGINT, handler)
        try:
            sender.start()
            with self.assertRaises(Cancelled):
                uvlas.inspect_result(self.output, resolved_case=True)
        finally:
            stop.set()
            sender.join()
            signal.signal(signal.SIGINT, saved)
        self.assertFalse(reading())

    def test_inspection_capacity(self):
        self.inputs(flat_input(0))
        result = uvlas.run(self.case, si_requirements=self.si)
        self.assertFalse(result.ok)
        self.assertEqual(result.failure.code, uvlas.FailureCode.ResourceExceeded)
        status = self.output / "status.json"
        provenance = self.output / "provenance.json"
        resolved = self.output / "resolved-case.json"
        # Grow the JSON by adding trailing whitespace only. Recompute the
        # metadata chain independently, without materialising a second ledger.
        limit = 256 << 20
        remaining = limit - resolved.stat().st_size
        self.assertGreater(remaining, 0)
        with resolved.open("ab") as stream:
            block = b" " * (1 << 20)
            while remaining:
                remaining -= stream.write(block[:remaining])
        self.assertEqual(resolved.stat().st_size, limit)
        with resolved.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        metadata = json.loads(provenance.read_bytes())
        metadata["resolved_case_sha256"] = digest
        provenance.write_bytes(encode(metadata))
        summary = json.loads(status.read_bytes())
        summary["provenance_sha256"] = hashlib.sha256(provenance.read_bytes()).hexdigest()
        status.write_bytes(encode(summary))
        with tempfile.TemporaryFile() as captured:
            cli = self.inspect("--resolved-case", stdout=captured)
            self.assertEqual(cli.returncode, 0, cli.stderr)
            self.assertEqual(captured.tell(), limit)
            captured.seek(0)
            self.assertEqual(hashlib.file_digest(captured, "sha256").hexdigest(), digest)
        if sys.platform.startswith("linux"):
            self.interrupt_inspection(resolved)
        owned = uvlas.inspect_result(self.output, resolved_case=True)
        self.assertTrue(owned.ok)
        with resolved.open("ab") as stream:
            stream.write(b" ")
        self.assertEqual(len(owned.value), limit)
        self.assertEqual(hashlib.sha256(owned.value).hexdigest(), digest)
        del owned
        cli = self.inspect()
        self.assertEqual(cli.returncode, 5, cli.stderr)
        self.assertEqual(cli.stdout, b"")
        reply = uvlas.inspect_result(self.output)
        self.assertFalse(reply.ok)
        self.assertEqual(reply.failure.code, uvlas.FailureCode.ResourceExceeded)

    def invoke_recovery(
        self, role, action, folder, *, exhausted=False, invalid=None, observation=0, timeout=3600
    ):
        worker = Path(__file__).resolve().with_name("static_resume_worker.py")
        base = folder / "input" if action == "resume" else folder
        if role == "cli":
            args = [CLI, action]
            if action == "save":
                args = [CLI, "fixture-initial-system"]
            elif action == "resume":
                args.extend(
                    [
                        "checkpoint-7",
                        "--case",
                        "input/case.json",
                        "--si-requirements",
                        "requests.json",
                    ]
                )
            else:
                args.extend(["case.json", "--si-requirements", "requests.json"])
        else:
            args = [sys.executable, "-I", worker, Path(uvlas.__file__).parent, action]
        reply = subprocess.run(args, cwd=folder, capture_output=True, timeout=timeout, check=False)
        output = base / "results"
        if action == "resume":
            self.assertFalse((folder / "results").exists())
        if invalid:
            self.assertEqual(reply.returncode, 2, reply.stderr)
            self.assertEqual(reply.stdout, b"")
            prefix = b"resume: " if role == "cli" else b""
            self.assertEqual(
                reply.stderr.rstrip(),
                prefix
                + invalid
                + f" at /observations/{observation}/comparison/reference/source".encode(),
            )
            self.assertFalse(output.exists())
            return
        self.assertEqual(reply.returncode, 5 if exhausted else 0, reply.stderr)
        if exhausted:
            self.assertIn(b"checkpoint admission", reply.stderr)
        if exhausted or action == "save":
            self.assertFalse(output.exists())
        elif role == "python":
            self.assertEqual(reply.stdout, (output / "status.json").read_bytes())
        else:
            self.assertEqual(reply.stdout, b"")

    def run_observation_case(self, case, pressure):
        original = encode(case).replace(b'"TRACTION"', dyadic_token(pressure))
        self.case.write_bytes(original)
        requirements = requests(self.case)
        units = {item["path"]: item["dimension"] for item in requirements["quantities"]}
        for index, observation in enumerate(case["observations"]):
            for axis in range(len(observation["budget"]["absolute"])):
                path = f"/observations/{index}/budget/absolute/{axis}"
                dimension = [1, 0, 0, 0]
                if observation["kind"] == "reaction":
                    dimension = [1 if axis < 3 else 2, 1, -2, 0]
                self.assertEqual(units[path], dimension)
            if observation["basis"]["kind"] == "explicit":
                for i in range(3):
                    for j in range(3):
                        path = f"/observations/{index}/basis/rotation/{i}/{j}"
                        self.assertEqual(units[path], [0, 0, 0, 0])
        request = encode(requirements)

        def run(role):
            folder = self.root / role
            folder.mkdir()
            (folder / "case.json").write_bytes(original)
            (folder / "requests.json").write_bytes(request)
            self.invoke_recovery(role, "run", folder, timeout=7300)
            result = folder / "results"
            self.assertTrue(json.loads(uvlas.inspect_result(result).value)["completed"])
            return {p.name: p.read_bytes() for p in result.iterdir()}

        with ThreadPoolExecutor(max_workers=2) as pool:
            cli, python = pool.map(run, ("cli", "python"))
        self.assertEqual(cli, python)
        self.assertEqual(
            set(cli), {"resolved-case.json", "status.json", "provenance.json", "observations.csv"}
        )
        return list(csv.DictReader(cli["observations.csv"].decode().splitlines()))

    def test_explicit_observations(self):
        # FD-09, IO4-05. A signed rotation mixes the first two components
        # and reverses the third. Its transpose is not the original map.
        case = flat_input(4)
        stretch = 1 + Fraction(1, 2**28)
        pressure = 100 * stretch * (stretch**2 - 1)
        case["model"]["shells"][0]["loads"][0]["spatial"]["value"][0] = "TRACTION"
        fixture = (
            Path(__file__).resolve().parents[1] / "io/fixtures/r05-dead-traction-v1/parametric"
        )
        reaction = json.loads((fixture / "case.json").read_bytes())["observations"][1]
        self.assertEqual(reaction["origin"], [2, 1, 3])
        reaction["comparison"]["reference"] = {"kind": "none"}
        displacement = case["observations"][0]
        displacement["budget"].update(absolute=[1e-12] * 3, relative=[1e-12] * 3, scale=[1] * 3)
        position = json.loads(encode(displacement))
        position.update(id="3", quantity="position")
        world = json.loads(encode(position))
        world["id"] = "4"
        for observation in (position, displacement, reaction):
            observation["basis"] = {
                "kind": "explicit",
                "rotation": [[0.6, 0, -0.8], [0.8, 0, 0.6], [0, -1, 0]],
            }
        case["observations"].extend([reaction, position, world])
        case["output"]["observations"]["observations"] = ["4", "3", "2", "1"]
        rows = self.run_observation_case(case, pressure)
        self.assertEqual(len(rows), 15)
        x = 3 * stretch / 4
        y = Fraction(1, 4)
        z = Fraction(1, 200)
        delta = 3 * (stretch - 1) / 4
        f = pressure / 50
        checks = [
            ("4", 0, "position", "m", [x, y, z]),
            ("3", 0, "position", "m", [(3 * x + 4 * y) / 5, -z, (-4 * x + 3 * y) / 5]),
            ("2", 0, "reaction_force", "N", [-3 * f / 5, 0, 4 * f / 5]),
            ("2", 3, "reaction_moment", "N*m", [12 * f / 5, f / 2, 9 * f / 5]),
            ("1", 0, "displacement", "m", [3 * delta / 5, 0, -4 * delta / 5]),
        ]
        for group, (identifier, start, quantity, unit, expected) in enumerate(checks):
            prefix = f"/observations/{int(identifier) - 1}/"
            for axis, exact in enumerate(expected):
                row = rows[group * 3 + axis]
                self.assertEqual(row["observation"], identifier)
                self.assertEqual(row["component"], str(start + axis))
                self.assertEqual(row["quantity"], quantity)
                self.assertEqual(row["basis"], "world" if identifier == "4" else prefix + "basis")
                self.assertEqual(
                    row["reference_point"], prefix + ("origin" if identifier == "2" else "point")
                )
                self.assertEqual(row["unit"], unit)
                self.assertEqual(row["representation"], "two_word")
                hi, lo, r = (Fraction(float(row[k])) for k in ("value_hi", "value_lo", "radius"))
                scale = Fraction(2) ** int(row["exponent2"])
                self.assertGreaterEqual(r, 0)
                self.assertLessEqual(
                    abs((hi + lo) * scale - exact) + r * scale, Fraction(1, 10**14)
                )

    def test_material_positions(self):
        # FD-09, IO4-05. Observe a material point and both faces during the
        # same uniaxial stretch. Use the analytic stretch, never a solver value.
        case = flat_input(4)
        stretch = 1 + Fraction(1, 2**28)
        pressure = 100 * stretch * (stretch**2 - 1)
        case["model"]["shells"][0]["loads"][0]["spatial"]["value"][0] = "TRACTION"
        point = case["observations"][0]
        point["budget"].update(absolute=[1e-12] * 3, relative=[1e-12] * 3, scale=[1] * 3)
        large = str(2**63 + 13)
        observations = [(large, 0.5, "interior"), ("3", 1, "upper"), ("4", -1, "lower")]
        for identifier, depth, side in observations:
            row = json.loads(encode(point))
            row.update(id=identifier, quantity="position")
            row["point"].update(coordinates=[0.75, 0.25, depth], side=side)
            case["observations"].append(row)
        case["output"]["observations"]["observations"] = ["4", "1", large, "3"]
        rows = self.run_observation_case(case, pressure)
        self.assertEqual(len(rows), 12)
        x, y = Fraction(3, 4), Fraction(1, 4)
        expected = [
            ("4", 3, [x * stretch, y, Fraction(-1, 100)]),
            ("1", 0, [x * (stretch - 1), 0, 0]),
            (large, 1, [x * stretch, y, Fraction(1, 200)]),
            ("3", 2, [x * stretch, y, Fraction(1, 100)]),
        ]
        for slot, (identifier, index, vector) in enumerate(expected):
            for axis, exact in enumerate(vector):
                row = rows[3 * slot + axis]
                self.assertEqual(row["observation"], identifier)
                self.assertEqual(row["component"], str(axis))
                self.assertEqual(row["quantity"], "displacement" if index == 0 else "position")
                self.assertEqual(row["reference_point"], f"/observations/{index}/point")
                self.assertEqual(row["basis"], "world")
                self.assertEqual(row["unit"], "m")
                self.assertEqual(row["representation"], "two_word")
                words = (Fraction(float(row[k])) for k in ("value_hi", "value_lo", "radius"))
                hi, lo, radius = words
                scale = Fraction(2) ** int(row["exponent2"])
                self.assertGreaterEqual(radius, 0)
                # Componentwise absolute allocation to the Case algebra group.
                self.assertLessEqual(
                    abs((hi + lo) * scale - exact) + radius * scale, Fraction(1, 10**14)
                )

    def test_loaded_reference(self):
        source, pressure, reference = uniaxial_plate()
        self.case.write_bytes(source)
        (self.root / "observations.json").write_bytes(reference)
        self.check_loaded_reference(source, pressure, reference, requests(self.case))

        # External observation reference v1 covers point displacement only.
        # Change just the quantity, preserving all original decimal tokens.
        tag = b'"quantity":"displacement"'
        self.assertEqual(source.count(tag), 1)
        self.case.write_bytes(source.replace(tag, b'"quantity":"position"'))
        self.assertEqual(uvlas.load_case(self.case).failure.code, uvlas.FailureCode.Unsupported)
        reply = subprocess.run([CLI, "validate", self.case], capture_output=True, check=False)
        self.assertEqual(reply.returncode, 2)
        self.assertIn(b"unsupported at /observations/0/comparison/reference/source", reply.stderr)
        self.assertFalse(self.output.exists())

    def check_loaded_reference(self, source, pressure, reference, documents, *, expected_count=273):
        dimensions = {q["path"]: q["dimension"] for q in documents["quantities"]}
        self.assertEqual(len(dimensions), expected_count)
        records = json.loads(reference, parse_float=Fraction)["observations"]
        declarations = json.loads(source)["observations"]
        self.assertEqual([row["id"] for row in records], ["1", "2"])
        units = {"m": [1, 0, 0, 0], "N": [1, 1, -2, 0], "N*m": [2, 1, -2, 0]}
        values = []
        for i, (row, declaration) in enumerate(zip(records, declarations, strict=True)):
            self.assertEqual(row["id"], declaration["id"])
            binding = declaration["comparison"]["reference"]
            self.assertEqual(binding["source"]["sha256"], hashlib.sha256(reference).hexdigest())
            self.assertEqual(binding["source"]["source_id"], "11")
            columns = ("x", "y", "z") if not i else ("Fx", "Fy", "Fz", "Mx", "My", "Mz")
            self.assertEqual(binding["columns"], list(reversed(columns)))
            self.assertEqual([entry["name"] for entry in row["components"]], list(columns))
            for j, entry in enumerate(reversed(row["components"])):
                path = f"/observations/{i}/comparison/reference/uncertainty/{j}"
                unit = "m" if not i else "N*m" if j < 3 else "N"
                self.assertEqual(entry["unit"], unit)
                self.assertEqual(dimensions[path], units[unit])
                self.assertEqual(entry["uncertainty"], 0)
            values.extend(entry["value"] for entry in row["components"])
        # A tensile force F along +x at y=1/2, z=0 has moment (0,-3F,F/2)
        # about (2,1,3). The original support supplies the opposite wrench.
        force = pressure / 50
        expected = [Fraction(3, 4 * 2**28), 0, 0, -force, 0, 0, 0, 3 * force, -force / 2]
        self.assertEqual(values, expected)
        return values

    def reject_changed_support(self, role, folder, source, reference, reordered):
        # Only the second declaration disagrees. Re-sign the two declarations
        # and the SI request without rounding the exact load through a float.
        forged = reference.replace(b'"support":"1"', b'"support":"2"')
        self.assertNotEqual(forged, reference)
        digest = hashlib.sha256(reference).hexdigest().encode()
        self.assertEqual(source.count(digest), 2)
        rebound = source.replace(digest, hashlib.sha256(forged).hexdigest().encode())
        request = json.loads(reordered)
        request.update(
            source_byte_count=len(rebound), source_sha256=hashlib.sha256(rebound).hexdigest()
        )
        inputs = {
            folder / "input/observations.json": forged,
            folder / "input/case.json": rebound,
            folder / "requests.json": encode(request),
        }
        for path, data in inputs.items():
            path.write_bytes(data)
        self.invoke_recovery(
            role,
            "resume",
            folder,
            invalid=b"observation reference format at reference node 40",
            observation=1,
        )
        self.assertEqual(inputs, {path: path.read_bytes() for path in inputs})

    @unittest.skipUnless(CLI.stem == "uvlas_test_resume_cli", "requires both fixture writers")
    def test_loaded_resume(self):
        source, pressure, reference = uniaxial_plate()
        (self.root / "observations.json").write_bytes(reference)
        self.case.write_bytes(source)
        documents = requests(self.case)
        values = self.check_loaded_reference(source, pressure, reference, documents)
        original = encode(documents)
        documents["quantities"].reverse()
        reordered = encode(documents)

        def trial(role, action):
            folder = self.root / f"{role}-{action}"
            folder.mkdir()
            path = folder / "case.json"
            path.write_bytes(source)
            (folder / "requests.json").write_bytes(original)
            external = folder / "observations.json"
            external.write_bytes(reference)
            rhs = None
            self.invoke_recovery(role, action, folder, timeout=7300)
            self.assertEqual(external.read_bytes(), reference)
            self.assertEqual(path.read_bytes(), source)
            self.assertEqual((folder / "requests.json").read_bytes(), original)
            if action == "save":
                folder = folder.rename(self.root / f"{role}-relocated")
                (folder / "input").mkdir()
                path = (folder / "case.json").rename(folder / "input/case.json")
                (folder / "requests.json").write_bytes(reordered)
                checkpoint = folder / "checkpoint-7"
                saved = {p.name: p.read_bytes() for p in checkpoint.iterdir()}
                rhs = self.check_loaded_rhs(saved)
                external = path.parent / "observations.json"
                # A valid decoy at the working directory must not hide a missing
                # or altered reaction reference beside the relocated Case.
                self.invoke_recovery(role, "resume", folder, invalid=b"reference acquisition")
                external.write_bytes(reference + b" ")
                self.invoke_recovery(role, "resume", folder, invalid=b"reference SHA-256 mismatch")
                self.reject_changed_support(role, folder, source, reference, reordered)
                path.write_bytes(source)
                (folder / "requests.json").write_bytes(reordered)
                self.assertEqual(saved, {p.name: p.read_bytes() for p in checkpoint.iterdir()})
                external.write_bytes(reference)
                (folder / "observations.json").write_bytes(b"{}")
                self.invoke_recovery(role, "resume", folder, timeout=7300)
                self.assertEqual(external.read_bytes(), reference)
                self.assertEqual((folder / "observations.json").read_bytes(), b"{}")
                self.assertEqual(saved, {p.name: p.read_bytes() for p in checkpoint.iterdir()})
                self.assertEqual(path.read_bytes(), source)
                self.assertEqual((folder / "requests.json").read_bytes(), reordered)
            return {p.name: p.read_bytes() for p in (path.parent / "results").iterdir()}, rhs

        with ThreadPoolExecutor(max_workers=4) as pool:
            tasks = {
                (role, action): pool.submit(trial, role, action)
                for role in ("cli", "python")
                for action in ("run", "save")
            }
            results = {key: task.result() for key, task in tasks.items()}
        self.assertEqual(results["cli", "save"][1], results["python", "save"][1])
        self.check_loaded_plate({k: v[0] for k, v in results.items()}, values, source)

    def check_loaded_rhs(self, saved):
        chunks = json.loads(saved["manifest.json"])["chunks"]
        self.assertEqual(len(chunks), 7)
        for item in chunks:
            data = saved[f"chunk-{item['name']}.bin"]
            self.assertEqual(len(data), item["bytes"])
            self.assertEqual(hashlib.sha256(data).hexdigest(), item["sha256"])
        limit, elapsed, steps, consumed = struct.unpack("<4Q", saved["chunk-resume-budget-v1.bin"])
        self.assertEqual((limit, steps, consumed), (7_200_000_000_000, 4, 1))
        self.assertTrue(0 < elapsed < limit)
        rhs = tuple(saved[f"chunk-flat-rhs-{word}-v2.bin"] for word in ("hi", "lo"))
        for payload in rhs:
            values = struct.unpack("<216d", payload)
            self.assertTrue(all(map(math.isfinite, values)))
            self.assertTrue(any(values[::3]))
            self.assertFalse(any(values[1::3]) or any(values[2::3]))
        return rhs

    def check_loaded_run(self, outputs, expected, source):
        continuous = outputs["cli", "run"]
        self.assertEqual(outputs["python", "run"], continuous)
        self.check_loaded_result(continuous, expected, source, checkpoint="0")
        return continuous

    def check_loaded_result(self, continuous, expected, source, *, checkpoint):
        self.assertTrue(json.loads(continuous["status.json"])["completed"])
        self.assertEqual(
            json.loads(continuous["resolved-case.json"])["original_case_utf8"].encode(), source
        )
        data = continuous["observations.csv"]
        rows = list(csv.DictReader(data.decode().splitlines()))
        self.assertEqual(len(rows), len(expected))
        order = json.loads(source)["output"]["observations"]["observations"]
        self.assertCountEqual(order, ["1", "2"])
        indices = [i for key in order for i in (range(3) if key == "1" else range(3, 9))]
        for i, row in zip(indices, rows, strict=True):
            exact = expected[i]
            declaration = 0 if i < 3 else 1
            self.assertEqual(row["observation"], str(declaration + 1))
            self.assertEqual(int(row["component"]), i if i < 3 else i - 3)
            self.assertEqual(row["basis"], "world")
            label = "point" if i < 3 else "origin"
            self.assertEqual(row["reference_point"], f"/observations/{declaration}/{label}")
            quantity = ("displacement", "reaction_force", "reaction_moment")[i // 3]
            self.assertEqual(row["quantity"], quantity)
            self.assertEqual(row["unit"], ("m", "N", "N*m")[i // 3])
            self.assertEqual(row["representation"], "two_word")
            self.assertEqual(row["exponent2"], "0")
            self.assertEqual(row["checkpoint"], checkpoint)
            # CSV stores shortest round trips, not the exact decimal values of binary words.
            hi, lo, radius = (Fraction(float(row[k])) for k in ("value_hi", "value_lo", "radius"))
            self.assertGreaterEqual(radius, 0)
            # The absolute part of the Case algebra allowance in m, N and N*m.
            self.assertLessEqual(abs(hi + lo - exact) + radius, Fraction(1, 10**14), row)

    def check_loaded_plate(self, outputs, expected, source):
        continuous = self.check_loaded_run(outputs, expected, source)
        data = continuous["observations.csv"]
        resumed = b"".join(
            line.replace(b"0,0,0,0,", b"0,0,7,0,", 1) for line in data.splitlines(keepends=True)
        )
        for role in ("cli", "python"):
            self.assertEqual(outputs[role, "save"], continuous | {"observations.csv": resumed})

    @unittest.skipUnless(CLI.stem == "uvlas_test_resume_cli", "requires both fixture writers")
    def test_public_resume(self):
        # Four fresh processes initially: CLI and Python for both uninterrupted
        # execution and capture. Each receiver starts only after its writer exits.
        case = flat_input(1)
        case["resources"]["checkpoint_temporary_bytes"] = 1 << 20
        # Bind an independent external displacement reference to this exact Case.
        reference = zero_displacement_reference(case)
        (self.root / "observations.json").write_bytes(reference)
        self.inputs(case)
        original = self.case.read_bytes()
        documents = self.si.read_bytes()
        invoke = self.invoke_recovery
        roles = ("cli", "python")

        def trial(role, action):
            folder = self.root / f"{role}-{action}"
            folder.mkdir()
            source = folder / "case.json"
            request = folder / "requests.json"
            source.write_bytes(original)
            request.write_bytes(documents)
            observations = folder / "observations.json"
            observations.write_bytes(reference)
            invoke(role, action, folder)
            self.assertEqual(observations.read_bytes(), reference)
            self.assertEqual(source.read_bytes(), original)
            self.assertEqual(request.read_bytes(), documents)
            if action == "save":
                folder = folder.rename(self.root / f"{role}-relocated")
                checkpoint = folder / "checkpoint-7"
                before = {p.name: p.read_bytes() for p in checkpoint.iterdir()}
                limit, elapsed, iterations, consumed = struct.unpack(
                    "<4Q", before["chunk-resume-budget-v1.bin"]
                )
                self.assertEqual((limit, iterations, consumed), (7_200_000_000_000, 1, 1))
                self.assertTrue(0 < elapsed < limit)
                base = folder / "input"
                base.mkdir()
                source = (folder / "case.json").rename(base / "case.json")
                request = folder / "requests.json"
                # A valid decoy in the working directory must never mask damage to
                # the reference beside the Case. Keep the SI document outside input/.
                decoy = folder / "observations.json"
                observations = base / "observations.json"

                def reject_reference(diagnostic):
                    inputs = (source, request, decoy)
                    if observations.exists():
                        inputs += (observations,)
                    saved = {p: p.read_bytes() for p in inputs}
                    invoke(role, "resume", folder, invalid=diagnostic)
                    self.assertEqual(saved, {p: p.read_bytes() for p in inputs})
                    self.assertEqual(before, {p.name: p.read_bytes() for p in checkpoint.iterdir()})

                reject_reference(b"reference acquisition")
                self.assertFalse(observations.exists())
                observations.write_bytes(reference + b" ")
                reject_reference(b"reference SHA-256 mismatch")
                # Re-sign all outer digests after changing only the condition.
                forged = encode(json.loads(reference) | {"condition_sha256": "0" * 64})
                observations.write_bytes(forged)
                adjusted = json.loads(original)
                declaration = adjusted["observations"][0]["comparison"]["reference"]["source"]
                declaration["sha256"] = hashlib.sha256(forged).hexdigest()
                source.write_bytes(encode(adjusted))
                rebound = json.loads(documents)
                rebound["source_sha256"] = hashlib.sha256(source.read_bytes()).hexdigest()
                rebound["source_byte_count"] = source.stat().st_size
                request.write_bytes(encode(rebound))
                reject_reference(b"observation reference format at reference node 2")
                observations.write_bytes(reference)
                decoy.write_bytes(forged)

                # Exercise both cumulative limits without changing the checkpoint.
                wall = min(1, elapsed / 1_000_000_000)
                for field, value in (
                    ("maximum_total_iterations", 0),
                    ("maximum_wall_seconds", wall),
                ):
                    adjusted = json.loads(original)
                    adjusted["resources"][field] = value
                    source.write_bytes(encode(adjusted))
                    request.write_bytes(encode(requests(source)))
                    invoke(role, "resume", folder, exhausted=True)
                    self.assertEqual(before, {p.name: p.read_bytes() for p in checkpoint.iterdir()})
                source.write_bytes(original)
                reordered = json.loads(documents)
                reordered["quantities"].reverse()
                request.write_bytes(encode(reordered))
                invoke(role, "resume", folder)
                self.assertEqual(before, {p.name: p.read_bytes() for p in checkpoint.iterdir()})
                self.assertEqual(source.read_bytes(), original)
                self.assertEqual(request.read_bytes(), encode(reordered))
                self.assertEqual(decoy.read_bytes(), forged)
            self.assertEqual(observations.read_bytes(), reference)
            return {p.name: p.read_bytes() for p in (source.parent / "results").iterdir()}

        with ThreadPoolExecutor(max_workers=4) as pool:
            tasks = {
                (role, action): pool.submit(trial, role, action)
                for role in roles
                for action in ("run", "save")
            }
            outputs = {key: task.result() for key, task in tasks.items()}
        continuous = outputs["cli", "run"]
        self.assertEqual(continuous, outputs["python", "run"])
        status = json.loads(continuous["status.json"])
        self.assertTrue(status["completed"])
        provenance = json.loads(continuous["provenance.json"])
        resolved = json.loads(continuous["resolved-case.json"])
        self.assertEqual(
            status["provenance_sha256"], hashlib.sha256(continuous["provenance.json"]).hexdigest()
        )
        self.assertEqual(
            provenance["resolved_case_sha256"],
            hashlib.sha256(continuous["resolved-case.json"]).hexdigest(),
        )
        self.assertEqual(
            provenance["original_case"]["sha256"], hashlib.sha256(original).hexdigest()
        )
        self.assertEqual(resolved["original_case_utf8"].encode(), original)
        csv_data = continuous["observations.csv"]
        self.assertEqual(csv_data.count(b"0,0,0,0,1,"), 3)
        for row in csv.DictReader(csv_data.decode().splitlines()):
            self.assertEqual(row["quantity"], "displacement")
            for word in ("value_hi", "value_lo", "radius"):
                self.assertEqual(row[word], "0")
        expected = continuous | {"observations.csv": csv_data.replace(b"0,0,0,0,1,", b"0,0,7,0,1,")}
        for role in roles:
            self.assertEqual(outputs[role, "save"], expected)

    @unittest.skipUnless(PROBE, "requires the checkpoint application probe")
    def test_checkpoint_processes(self):
        case = flat_input(1)
        case["resources"]["checkpoint_temporary_bytes"] = 1 << 20
        self.inputs(case)
        source = self.root / "saving"
        source.mkdir()
        original = self.case.read_bytes()
        (source / "case.json").write_bytes(original)
        (source / "requests.json").write_bytes(self.si.read_bytes())

        def probe(stage, folder):
            subprocess.run([PROBE, f"[.flat-app-{stage}]"], cwd=folder, check=True, timeout=3600)

        with ThreadPoolExecutor(max_workers=1) as pool:
            child = pool.submit(probe, "save", source)
            cli = self.invoke(self.case, "--si-requirements", self.si)
            child.result()
        self.assertEqual(cli.returncode, 0, cli.stderr)
        self.assertFalse((source / "results").exists())
        target = source.rename(self.root / "relocated")
        checkpoint = target / "checkpoint-7"
        files = {p.name: p.read_bytes() for p in checkpoint.iterdir()}
        chunks = json.loads(files["manifest.json"])["chunks"]
        self.assertEqual(len(chunks), 7)
        for chunk in chunks:
            payload = files[f"chunk-{chunk['name']}.bin"]
            self.assertEqual(len(payload), chunk["bytes"])
            self.assertEqual(hashlib.sha256(payload).hexdigest(), chunk["sha256"])
        limit, elapsed, iterations, consumed = struct.unpack(
            "<4Q", files["chunk-resume-budget-v1.bin"]
        )
        self.assertEqual((limit, iterations, consumed), (7_200_000_000_000, 1, 1))
        self.assertTrue(0 < elapsed < limit)
        for word in ("hi", "lo"):
            self.assertEqual(
                struct.unpack("<216d", files[f"chunk-flat-rhs-{word}-v2.bin"]), (0,) * 216
            )

        baseline = self.output.rename(self.root / "continuous")
        with ThreadPoolExecutor(max_workers=1) as pool:
            child = pool.submit(probe, "resume", target)
            result = uvlas.run(self.case, si_requirements=self.si)
            child.result()
        self.assertTrue(result.ok, result.diagnostic)
        restored = target / "results"
        self.assertEqual(uvlas.inspect_result(restored).value, result.value)
        self.assertEqual(files, {p.name: p.read_bytes() for p in checkpoint.iterdir()})
        self.assertEqual((target / "case.json").read_bytes(), original)
        self.assertEqual((target / "requests.json").read_bytes(), self.si.read_bytes())
        for name in ("status.json", "provenance.json", "resolved-case.json"):
            expected = (baseline / name).read_bytes()
            self.assertEqual((self.output / name).read_bytes(), expected)
            self.assertEqual((restored / name).read_bytes(), expected)
        csv_data = (baseline / "observations.csv").read_bytes()
        self.assertEqual((self.output / "observations.csv").read_bytes(), csv_data)
        self.assertEqual(csv_data.count(b"0,0,0,0,1,"), 3)
        self.assertEqual(
            (restored / "observations.csv").read_bytes(),
            csv_data.replace(b"0,0,0,0,1,", b"0,0,7,0,1,"),
        )

    def test_exhausted(self):
        self.check_run(0)

    def test_equilibrium(self):
        self.check_run(1)


if __name__ == "__main__":
    unittest.main()
