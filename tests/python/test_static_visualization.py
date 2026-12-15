"""IO4-05, FD-11, V-STATE. Check accepted layer surfaces against uniform extension."""

import hashlib
import json
import runpy
import tempfile
import unittest
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path

FIXTURE = runpy.run_path(str(Path(__file__).with_name("test_static_run.py")))
uvlas = FIXTURE["uvlas"]


enable_visualization = FIXTURE["enable_visualization"]


def read_files(directory):
    return {p.name: p.read_bytes() for p in directory.iterdir()}


def prepare_inputs(folder, kind):
    folder.mkdir()
    here = Path(__file__).resolve().parent
    load = runpy.run_path(str(here / f"{kind}_input.py"))[kind + "_input"]
    declare = load(folder, here.parent / "io/fixtures/r05-dead-traction-v1" / kind)

    def change(case):
        declare(case)
        enable_visualization(case)

    source, pressure, docs = FIXTURE["uniaxial_plate"](imported=change, separate=True)
    for name, data in (docs | {"case.json": source}).items():
        (folder / name).write_bytes(data)
    requests = FIXTURE["requests"](folder / "case.json")
    (folder / "requests.json").write_bytes(FIXTURE["encode"](requests))
    return pressure


def expected_observations(pressure):
    force = pressure / 50
    return [Fraction(3, 4 * 2**28), 0, 0, -force, 0, 0, 0, 3 * force, -force / 2]


class StaticVisualization(unittest.TestCase):
    def check_plate(self, files):
        # The analytic reference is independent of the retained solution. The
        # absolute checks allocate 1e-12 to lengths and dimensionless fields;
        # multiply by E for the stress check. Even the PK1/PK2 split must resolve.
        stretch = 1 + Fraction(1, 2**28)
        green = (stretch**2 - 1) / 2
        second = 200 * green
        first = stretch * second
        self.assertNotEqual(float(first), float(second))
        pvd = ET.fromstring(files["segment-0.pvd"])
        self.assertEqual(pvd.get("type"), "Collection")
        datasets = pvd.findall("./Collection/DataSet")
        self.assertEqual(len(datasets), 2)
        for part, dataset in enumerate(datasets):
            name = f"accepted-0-part-{part}.vtu"
            self.assertEqual(
                dataset.attrib, {"timestep": "0", "group": "", "part": str(part), "file": name}
            )
            mesh = ET.fromstring(files[name])
            self.assertEqual(mesh.get("type"), "UnstructuredGrid")
            metadata = {
                a.get("Name"): int(a.text)
                for a in mesh.findall("./UnstructuredGrid/FieldData/DataArray")
            }
            self.assertEqual(
                metadata,
                {
                    "time_s": 0,
                    "accepted_state_id": 0,
                    "segment": 0,
                    "component_id": 1,
                    "layer_id": 1,
                    "layer_side": part + 1,
                },
            )
            piece = mesh.find("./UnstructuredGrid/Piece")
            cells = int(piece.get("NumberOfCells"))
            count = int(piece.get("NumberOfPoints"))
            self.assertGreater(cells, 0)
            self.assertEqual(count, 3 * cells)
            arrays = {a.get("Name"): a for a in piece.findall(".//DataArray")}

            def values(key, n=1, *, arrays=arrays, count=count):
                a = arrays[key]
                self.assertEqual(a.get("type"), "Float64")
                self.assertEqual(int(a.get("NumberOfComponents", "1")), n)
                result = [Fraction(float(value)) for value in a.text.split()]
                self.assertEqual(len(result), n * count)
                return result

            self.assertEqual(
                list(map(int, arrays["connectivity"].text.split())), list(range(count))
            )
            self.assertEqual(
                list(map(int, arrays["offsets"].text.split())), list(range(3, count + 1, 3))
            )
            self.assertEqual(list(map(int, arrays["types"].text.split())), [5] * cells)
            reference = values("reference_position_m", 3)
            current = values("current_position_m", 3)
            self.assertEqual(values("layer_fraction"), [part] * count)
            tol = Fraction(1, 10**12)
            area = Fraction(0)
            for index in range(0, count * 3, 9):
                x, y, _, u, v, _, s, t, _ = reference[index : index + 9]
                twice = (u - x) * (t - y) - (v - y) * (s - x)
                self.assertGreater(twice, 0)
                area += twice / 2
            self.assertEqual(area, 1)
            for i in range(count):
                x, y, z = reference[3 * i : 3 * i + 3]
                self.assertTrue(0 <= x <= 1 and 0 <= y <= 1)
                self.assertEqual(z, Fraction(float(Fraction(2 * part - 1, 100))))
                for j, want in enumerate([x * stretch, y, z]):
                    self.assertLessEqual(abs(current[3 * i + j] - want), tol)
            for state in ("reference", "current"):
                for h in values(state + "_thickness_m"):
                    self.assertLessEqual(abs(h - Fraction(1, 50)), tol)
                for k, a in enumerate(values(state + "_normal", 3)):
                    self.assertLessEqual(abs(a - int(k % 3 == 2)), tol)
            for p, s in zip(
                values("stress_first_pk_total_world_Pa", 9)[::9],
                values("stress_second_pk_total_world_Pa", 9)[::9],
                strict=True,
            ):
                self.assertLessEqual(abs((p - s) - (first - second)), (first - second) / 1000)
            for field, axial in (
                ("strain_green_world_1", green),
                ("stress_second_pk_total_world_Pa", second),
                ("stress_first_pk_total_world_Pa", first),
                ("stress_cauchy_total_world_Pa", first),
            ):
                data = values(field, 9)
                for k, entry in enumerate(data):
                    self.assertLessEqual(
                        abs(entry - (axial if k % 9 == 0 else 0)),
                        tol * (200 if field.startswith("stress") else 1),
                    )

    def check_run(self, source, pressure, output):
        data = read_files(output)
        self.assertEqual(len(data), 7)
        self.assertEqual(uvlas.inspect_result(output).value, data["status.json"])
        FIXTURE["StaticRun"]().check_loaded_result(
            data, expected_observations(pressure), source, checkpoint="0"
        )
        self.check_plate(data)
        return data

    def test_imported_surfaces(self):
        kinds = ("gmsh", "nastran")

        def run(folder, kind, role):
            pressure = prepare_inputs(folder, kind)
            original = read_files(folder)
            source = original["case.json"]
            request = json.loads(original["requests.json"])
            self.assertEqual(request["source_sha256"], hashlib.sha256(source).hexdigest())
            self.assertEqual(len(request["quantities"]), {"gmsh": 275, "nastran": 273}[kind])
            FIXTURE["StaticRun"]().invoke_recovery(role, "run", folder, timeout=7300)
            for name, data in original.items():
                self.assertEqual((folder / name).read_bytes(), data)
            return self.check_run(source, pressure, folder / "results")

        with tempfile.TemporaryDirectory() as directory, ThreadPoolExecutor(max_workers=4) as pool:
            root = Path(directory)
            jobs = {
                (k, r): pool.submit(run, root / f"{k}-{r}", k, r)
                for k in kinds
                for r in ("cli", "python")
            }
            results = {key: t.result() for key, t in jobs.items()}
        for kind in kinds:
            self.assertEqual(results[kind, "cli"], results[kind, "python"])
        for name in (
            "observations.csv",
            "segment-0.pvd",
            "accepted-0-part-0.vtu",
            "accepted-0-part-1.vtu",
        ):
            self.assertEqual(results["gmsh", "cli"][name], results["nastran", "cli"][name])

    def test_static_layer_series(self):
        source, pressure, references = FIXTURE["uniaxial_plate"](
            imported=enable_visualization, separate=True
        )

        def execute(role, action):
            case = FIXTURE["StaticRun"]()
            parent = root / (role + "-" + action)
            parent.mkdir()
            for name, contents in references.items():
                (parent / name).write_bytes(contents)
            manifest = parent / "case.json"
            manifest.write_bytes(source)
            requirements = FIXTURE["encode"](FIXTURE["requests"](manifest))
            (parent / "requests.json").write_bytes(requirements)
            case.invoke_recovery(role, action, parent, timeout=7300)
            if action == "save":
                moved = root / (role + "-moved")
                moved.mkdir()
                checkpoint = (parent / "checkpoint-7").rename(moved / "checkpoint-7")
                saved = read_files(checkpoint)
                case.check_loaded_rhs(saved)
                (parent / "requests.json").rename(moved / "requests.json")
                parent = parent.rename(moved / "input")
                case.invoke_recovery(role, "resume", moved, timeout=7300)
                self.assertEqual(saved, read_files(checkpoint))
                self.assertEqual((moved / "requests.json").read_bytes(), requirements)
            for name, contents in (references | {"case.json": source}).items():
                self.assertEqual((parent / name).read_bytes(), contents)
            output = parent / "results"
            data = read_files(output)
            self.assertTrue(json.loads(data["status.json"])["completed"])
            self.assertEqual(uvlas.inspect_result(output).value, data["status.json"])
            self.check_plate(data)
            return data, saved if action == "save" else {}

        with tempfile.TemporaryDirectory() as folder, ThreadPoolExecutor(max_workers=4) as pool:
            root = Path(folder)
            launches = [
                pool.submit(execute, role, action)
                for action in ("run", "save")
                for role in ("cli", "python")
            ]
            (cli, _), (python, _), (resumed, a), (restored, b) = (job.result() for job in launches)
            fixture = FIXTURE["StaticRun"]()
            self.assertEqual(fixture.check_loaded_rhs(a), fixture.check_loaded_rhs(b))
            self.check_results(cli, python, resumed, restored, pressure=pressure, source=source)

    def check_results(self, cli, python, resumed, restored, *, pressure, source):
        self.assertEqual(len(cli), 7)
        expected = expected_observations(pressure)
        FIXTURE["StaticRun"]().check_loaded_plate(
            {
                ("cli", "run"): cli,
                ("python", "run"): python,
                ("cli", "save"): resumed,
                ("python", "save"): restored,
            },
            expected,
            source,
        )


if __name__ == "__main__":
    unittest.main()
