"""IO4-05, FD-11, V-STATE. Check accepted layer surfaces against uniform extension."""

import copy
import hashlib
import json
import math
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


def laminate(case):
    # An odd perturbation orthogonal to the three PG thickness modes.
    layers = case["model"]["shells"][0]["layers"]
    materials = case["model"]["materials"]
    template = layers.pop()
    material = materials.pop()
    for j, (lower, upper, young) in enumerate(
        [(-4, -1, 204), (-1, 0, 140), (0, 1, 260), (1, 4, 196)], 1
    ):
        item = copy.deepcopy(template)
        item.update(
            id=str(j),
            material=str(j),
            interval=[{"numerator": str(side), "denominator": "4"} for side in (lower, upper)],
        )
        layers.append(item)
        m = copy.deepcopy(material)
        m.update(id=str(j), young=young)
        materials.append(m)
    enable_visualization(case)
    case["output"]["visualization"]["layers"] = ["4", "3", "2", "1"]


def prepare_inputs(folder, kind):
    folder.mkdir()
    if kind in ("laminate", "interior"):

        def change(case):
            laminate(case)
            if kind == "interior":
                case["output"]["visualization"]["layers"] = ["3", "2"]

    else:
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
    def check_plate(self, files, *, kind="single"):
        # The analytic reference is independent of the retained solution. The
        # absolute checks allocate 1e-12 to lengths and dimensionless fields;
        # multiply by each layer modulus for the stress check. Even the PK1/PK2 split must resolve.
        stretch = 1 + Fraction(1, 2**28)
        green = (stretch**2 - 1) / 2
        laminated = kind in ("laminate", "interior")
        moduli = [204, 140, 260, 196] if laminated else [200]
        heights = [-100, -25, 0, 25, 100] if laminated else [-100, 100]
        for power in (1, 2, 3):
            integral = sum(
                (young - 200) * (hi**power - lo**power)
                for young, lo, hi in zip(moduli, heights[:-1], heights[1:], strict=True)
            )
            self.assertEqual(integral, 0)
        pvd = ET.fromstring(files["segment-0.pvd"])
        self.assertEqual(pvd.get("type"), "Collection")
        datasets = pvd.findall("./Collection/DataSet")
        selected = (1, 2) if kind == "interior" else range(len(moduli))
        self.assertEqual(len(datasets), 2 * len(selected))
        previous_upper = None
        for part, dataset in enumerate(datasets):
            ordinal, side = divmod(part, 2)
            layer = selected[ordinal]
            young = moduli[layer]
            second = young * green
            first = stretch * second
            self.assertNotEqual(float(first), float(second))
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
                    "layer_id": layer + 1,
                    "layer_side": side + 1,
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
            self.assertEqual(values("layer_fraction"), [side] * count)
            if side:
                previous_upper = reference, current
            elif ordinal:
                self.assertEqual(previous_upper, (reference, current))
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
                self.assertEqual(z, Fraction(float(Fraction(heights[layer + side], 10000))))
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
                        tol * (young if field.startswith("stress") else 1),
                    )

    def check_run(self, source, pressure, output, kind):
        data = read_files(output)
        self.assertEqual(len(data), {"laminate": 13, "interior": 9}.get(kind, 7))
        self.assertEqual(uvlas.inspect_result(output).value, data["status.json"])
        FIXTURE["StaticRun"]().check_loaded_result(
            data, expected_observations(pressure), source, checkpoint="0"
        )
        self.check_plate(data, kind=kind)
        return data

    def test_imported_surfaces(self):
        results = self.check_inputs({"gmsh": ("cli", "python"), "nastran": ("cli", "python")})
        for name in (
            "observations.csv",
            "segment-0.pvd",
            "accepted-0-part-0.vtu",
            "accepted-0-part-1.vtu",
        ):
            self.assertEqual(results["gmsh", "cli"][name], results["nastran", "cli"][name])

    def test_laminate_surfaces(self):
        results = self.check_inputs({"laminate": ("cli", "python"), "interior": ("cli",)})
        self.check_selection(results["laminate", "cli"], results["interior", "cli"])

    def check_selection(self, full, subset):
        self.assertEqual(full["observations.csv"], subset["observations.csv"])
        # The part number changes in PVD. Each VTU must preserve the layer,
        # side, full physical thickness and all of the recovered values.
        for index in range(4):
            self.assertEqual(
                full[f"accepted-0-part-{index + 2}.vtu"], subset[f"accepted-0-part-{index}.vtu"]
            )

        def samples(files, part, field):
            mesh = ET.fromstring(files[f"accepted-0-part-{part}.vtu"])
            array = mesh.find(f'.//DataArray[@Name="{field}"]')
            return [float(word) for word in array.text.split()]

        for state in ("reference", "current"):
            bottom = samples(full, 0, state + "_position_m")
            top = samples(full, 7, state + "_position_m")
            self.assertEqual(len(bottom), len(top))
            for part in range(4):
                thickness = samples(subset, part, state + "_thickness_m")
                self.assertEqual(3 * len(thickness), len(bottom))
                for k, h in enumerate(thickness):
                    point = slice(3 * k, 3 * k + 3)
                    self.assertLessEqual(abs(h - math.dist(bottom[point], top[point])), 1e-12)

    def check_inputs(self, kinds):
        def run(folder, kind, role):
            pressure = prepare_inputs(folder, kind)
            original = read_files(folder)
            source = original["case.json"]
            request = json.loads(original["requests.json"])
            self.assertEqual(request["source_sha256"], hashlib.sha256(source).hexdigest())
            self.assertEqual(
                len(request["quantities"]),
                {"gmsh": 275, "nastran": 273, "laminate": 426, "interior": 426}[kind],
            )
            FIXTURE["StaticRun"]().invoke_recovery(role, "run", folder, timeout=7300)
            for name, data in original.items():
                self.assertEqual((folder / name).read_bytes(), data)
            return self.check_run(source, pressure, folder / "results", kind)

        with tempfile.TemporaryDirectory() as directory, ThreadPoolExecutor(max_workers=4) as pool:
            root = Path(directory)
            jobs = {
                (k, r): pool.submit(run, root / f"{k}-{r}", k, r)
                for k, roles in kinds.items()
                for r in roles
            }
            results = {key: t.result() for key, t in jobs.items()}
        for kind, roles in kinds.items():
            if "python" in roles:
                self.assertEqual(results[kind, "cli"], results[kind, "python"])
        return results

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
