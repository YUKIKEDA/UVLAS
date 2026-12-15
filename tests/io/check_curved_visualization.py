"""IO4-05, V-USE, V-MAT: read a curved two-layer cylinder as a PVD collection."""

import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from fractions import Fraction
from pathlib import Path


def data(parent, name, kind="Float64", width=1):
    (array,) = parent.findall(f"DataArray[@Name='{name}']")
    assert array.attrib["type"] == kind
    assert int(array.get("NumberOfComponents", 1)) == width
    assert array.attrib["format"] == "ascii"
    cast = float if kind == "Float64" else int
    return tuple(map(cast, array.text.split()))


def check_part(path, part):
    root = ET.parse(path).getroot()
    assert root.tag == "VTKFile" and root.attrib["type"] == "UnstructuredGrid"
    (grid,) = root.findall("UnstructuredGrid")
    (fields,) = grid.findall("FieldData")
    assert data(fields, "time_s") == (0.125,)
    assert data(fields, "component_id", "UInt64") == (2**53 + 1,)
    assert data(fields, "segment", "UInt64") == (1,)
    assert data(fields, "accepted_state_id", "UInt64") == (7,)
    layer, upper = divmod(part, 2)
    assert data(fields, "layer_id", "UInt64") == (7 + layer,)
    assert data(fields, "layer_side", "UInt8") == (upper + 1,)
    (piece,) = grid.findall("Piece")
    assert (piece.get("NumberOfPoints"), piece.get("NumberOfCells")) == ("6", "4")
    (cells,) = piece.findall("Cells")
    assert data(cells, "types", "UInt8") == (5,) * 4
    assert data(cells, "offsets", "Int64") == (3, 6, 9, 12)
    assert data(cells, "connectivity", "Int64") == (0, 3, 1, 1, 3, 4, 1, 4, 2, 2, 4, 5)
    (points,) = piece.findall("Points")
    (fields,) = piece.findall("PointData")
    assert fields.get("Normals") == "current_normal"
    assert data(fields, "reference_thickness_m") == (0.5,) * 6
    assert data(fields, "current_thickness_m") == (0.5,) * 6
    assert data(fields, "layer_fraction") == (upper,) * 6
    reference = data(fields, "reference_position_m", width=3)
    current = data(points, "current_position_m", width=3)
    normal = data(fields, "reference_normal", width=3)
    rotated = data(fields, "current_normal", width=3)
    assert all(len(field) == 18 for field in (reference, current, normal, rotated))
    radius = Fraction(7 + layer + upper, 4)
    # The middle ray follows the 3-4-5 right triangle in the xz plane.
    for i in range(6):
        row = slice(3 * i, 3 * i + 3)
        nx = (1, Fraction(3, 5), 0)[i % 3]
        nz = (0, Fraction(4, 5), 1)[i % 3]
        x, z = float(radius * nx), float(radius * nz)
        y = i // 3
        assert reference[row] == (x, y, z)
        assert current[row] == (-2 * y, x, z)
        assert normal[row] == (float(nx), 0, float(nz))
        assert rotated[row] == (0, float(nx), float(nz))

    # F e_y=-2 e_x, det F=2. S is purely axial (Poisson ratio zero),
    # P=F S has only an xy entry, and sigma=P F^T/2 has only xx.
    young = (8, 20)[layer]
    strain = Fraction(2**2 - 1, 2)
    second = young * strain
    expected = {
        "strain_green_material_1": (4, strain),
        "stress_second_pk_elastic_world_Pa": (4, second),
        "stress_first_pk_elastic_world_Pa": (1, -2 * second),
        "stress_cauchy_elastic_world_Pa": (0, 2 * second),
    }
    assert len(fields.findall("DataArray")) == 6 + len(expected)
    for name, (component, value) in expected.items():
        tensor = tuple(value if i == component else 0 for i in range(9))
        assert data(fields, name, width=9) == tensor * 6, (part, name)
    return reference, current


def check(folder):
    (index,) = folder.glob("*.pvd")
    root = ET.parse(index).getroot()
    assert root.tag == "VTKFile" and root.get("type") == "Collection"
    datasets = root.findall("Collection/DataSet")
    assert len(datasets) == 4
    files = {p.name for p in folder.glob("*.vtu")}
    assert len(files) == 4
    faces = []
    for part, item in enumerate(datasets):
        assert (int(item.attrib["part"]), float(item.attrib["timestep"])) == (part, 0.125)
        name = item.attrib["file"]
        files.remove(name)
        faces.append(check_part(folder / name, part))
    assert faces[1] == faces[2]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required")
    with tempfile.TemporaryDirectory() as directory:
        subprocess.run(
            [Path(sys.argv[1]).resolve(strict=True)], cwd=directory, check=True, timeout=45
        )
        check(Path(directory))
