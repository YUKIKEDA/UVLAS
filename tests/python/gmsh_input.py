"""Construct the unit square corresponding to the loaded reference plate."""

import hashlib
import json


def gmsh_input(folder, fixture):
    mesh = (fixture / "plate.msh").read_text(encoding="ascii")
    start = mesh.index("17 1000 ")
    end = mesh.index("$EndEntities")
    mesh = mesh[:start] + "17 0 0 0 1000 1000 0 1 7 0\n" + mesh[end:]
    start = mesh.index("10 20 40 99\n") + len("10 20 40 99\n")
    end = mesh.index("$EndNodes")
    mesh = mesh[:start] + "0 0 0\n1000 0 0\n1000 1000 0\n0 1000 0\n" + mesh[end:]
    sidecar = json.loads((fixture / "plate-gmsh.json").read_bytes())
    sidecar["shells"][0]["full_thickness"] = 20
    record = json.loads((fixture / "case.json").read_bytes())["model"]["geometry"][1]
    for field, data in (("mesh", mesh.encode()), ("sidecar", json.dumps(sidecar).encode())):
        (folder / record[field]["path"]).write_bytes(data)
        record[field]["sha256"] = hashlib.sha256(data).hexdigest()

    def imported(case):
        case["model"]["geometry"].append(record)

    return imported
