"""Independent IO4-03 Bulk Data and authenticated mutation inputs."""

import copy
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] / "tests/io/fixtures"
PLATE = ROOT / "r05-dead-traction-v1/nastran"
CHAIN = ROOT / "nastran-weld-v1"


def fixed(name, fields, width=8, tail=""):
    return name.ljust(8) + "".join(str(v).rjust(width) for v in fields).ljust(64) + tail


def generate(output):
    source = json.loads((PLATE / "case.json").read_bytes())
    side = json.loads((PLATE / "plate-nastran.json").read_bytes())
    beam = json.loads((CHAIN / "case.json").read_bytes())
    beam_side = json.loads((CHAIN / "chain.json").read_bytes())
    chain = (CHAIN / "chain.bdf").read_text(encoding="ascii")

    def write(label, deck, table=side, case=source):
        dest = output / label
        dest.mkdir(exist_ok=True, parents=True)
        case = copy.deepcopy(case)
        for key, raw in (("deck", deck.encode()), ("sidecar", json.dumps(table).encode())):
            ref = case["model"]["geometry"][-1][key]
            ref["sha256"] = hashlib.sha256(raw).hexdigest()
            (dest / ref["path"]).write_bytes(raw)
        (dest / "observations.json").write_bytes((PLATE / "observations.json").read_bytes())
        (dest / "case.json").write_bytes(json.dumps(case).encode())

    # Forward RID reference. CP and CD intentionally differ. The outer
    # frame maps (x,y,z) to (100-y,x,z), the inner to (1000+z,x,y) mm.
    rectangular = (
        "CORD2R,1,2,1000,0,0,1001,0,0,1000,1,0\n"
        "CORD2R,2,,100,0,0,100,0,1,100,1,0\n"
        "GRID,99,,.1-1,1.,-2.D+0\n"
        "GRID,40,,1.0-5,1,2\n"
        "GRID,20,2,1,2,3,1\n"
        "GRID,10,1,1,2,3,2\n"
        "CQUAD4,701,90,10,20,40,99,0.0\n"
        "PSHELL,90,6,2.54\n"
        "MAT1,6,200000.,100000.,0.,7.85D-9\n"
    )
    # Same pressure and density in SI and in tonne/mm/s, with independently
    # identified membrane, bending and transverse-shear uses.
    layer = rectangular.replace("2.54\n", "2.54,6,1.,6\n").replace(
        "100000.,0.,7.85D-9", "80000.,.25,7.85D-9"
    )
    write("isotropic", layer)
    pascals = layer.replace("2.54,", ".00254,").replace(
        "200000.,80000.,.25,7.85D-9", "2.+11,8.0E10,.25,7850."
    )
    si = {**side, "units": {**side["units"], "length": "m", "mass": "kg"}}
    write("isotropic-si", pascals, si)
    write("isotropic-mass-unit", layer, {**side, "units": {**side["units"], "mass": "kg"}})
    write("isotropic-time-unit", layer, {**side, "units": {**side["units"], "time": "ms"}})
    for name, old, new in (
        ("young", "200000.", "200000.00000000001"),
        ("shear", "80000.", "80000.000000000001"),
        ("poisson", ".25,", ".250000000000000001,"),
        ("density", "7.85D-9", "7.85000000000000001D-9"),
        ("thickness", "2.54,", "2.540000000000000001,"),
        ("omitted", "80000.,.25,7.85D-9", ",.25,"),
        ("zero", "80000.,.25,7.85D-9", ",.25,0."),
        ("multiplier", "2.54,6,1.,6", "2.54,6,1.1,6"),
        ("nsm", "2.54,6,1.,6", "2.54,6,1.,6,,1."),
        ("offset", "40,99,0.0", "40,99,0.0,.01"),
        ("coupling", "2.54,6,1.,6", "2.54,6,1.,6,,\n,,,6"),
    ):
        if layer.count(old) != 1:
            raise ValueError(name)
        write("isotropic-" + name, layer.replace(old, new))
    write("nested-rectangular", rectangular)
    write("oblique", rectangular.replace("100,1,0", "103,4,0"))
    write("parallel-axis", rectangular.replace("100,1,0", "100,0,2"))
    write("irrational-axis", rectangular.replace("100,1,0", "101,1,0"))
    write("inches", rectangular, {**side, "units": {**side["units"], "length": "in"}})

    # The second half of GRID* intentionally precedes its owner.
    deck = "\r\n".join(
        [
            "$ synthetic sparse grids",
            fixed("*END", [0, 3], 16),
            fixed("GRID*", [10, 2, "0.000000000001", "1.D+2"], 16, "*END"),
            fixed("GRID", [20, 0, "1.0-5", 1, 2]),
            "GRID,40,3,1,1,0",
            "GRID,99,,0,1,0 $ trailing comment",
            "CORD2C,2,1,0,0,0,0,0,1",
            ",1,0,0",
            fixed("CORD2R", [1, 0, 0, 0, 0, 0, 0, 1], 8, "+ABC"),
            fixed("+ABC", [1, 0, 0]),
            "CORD2S,3,2,0,0,0,0,0,1,1,0,0",
            "CQUAD4,701,90,10,20,40,99,3,-.5",
            ",,1,1.,1.,1.,1.",
            "PSHELL,90,6,2.54,6,,6",
            "MAT1,6,200000.00000000001,80000.,.25,7.85D-9",
            "SPC,31,10,1,0.,40,6,0.0",
            "SPC1,32,23,10,THRU,40",
            "SPC1,33,4,99",
            "SPCADD,33,31,32",
        ]
    )
    side["supports"] = [
        {"set": "33", "grid": str(g), "components": cs, "support": "1"}
        for g, cs in ((10, [1, 2, 3]), (20, [2, 3]), (40, [2, 3, 6]))
    ]
    write("mixed", deck)
    for label, old, new in [
        ("missing-half", "*END", "*OTHER"),
        ("duplicate-grid", "GRID,99", "GRID,40"),
        ("duplicate-eid", "PSHELL,90", "CONM2,701,10,,1.\nPSHELL,90"),
        ("cycle", "CORD2R         1       0", "CORD2R         1       3"),
        (
            "missing-cd",
            "*END                   0               3",
            "*END                   0              77",
        ),
        ("missing-node", "10,20,40,99", "10,20,40,98"),
        ("repeat-node", "10,20,40,99", "10,20,40,20"),
        ("missing-axis", "99,3,-.5", "99,4,-.5"),
        ("wrong-property", "PSHELL,90,6,2.54,6,,6", "PBEAM,90,6,1.,1.,1."),
        ("missing-material", "2.54,6", "2.54,9"),
        ("ratio", ",,1,1.,1.", ",,1,0.,1."),
        ("exponent", "7.85D-9", "7.85D+"),
        ("nan", "80000.", "nan"),
        ("bad-motion", "40,6,0.0", "40,6,Inf"),
        ("repeat-component", "32,23", "32,22"),
        ("missing-set", "33,31,32", "33,31,34"),
        ("duplicate-set", "33,31,32", "33,31,32,31"),
        ("nested", "SPCADD,33", "SPCADD,31,32\nSPCADD,33"),
        ("id-size", "SPC1,33", "SPC1,123456789"),
        ("unsupported", "$ synthetic", "INCLUDE 'input.bdf'\n$ synthetic"),
        ("unadopted", "$ synthetic", "CELAS1,404,9,20\n$ synthetic"),
    ]:
        if old not in deck:
            raise ValueError(label)
        write(label, deck.replace(old, new, 1))
    for label in (
        "arity",
        "mid",
        "unknown-eid",
        "missing-grid",
        "missing-axis-component",
        "extra-component",
        "unknown-set",
        "omitted",
    ):
        variant = copy.deepcopy(side)
        if label == "arity":
            variant["shells"][0]["chart"]["vertices"].pop()
        if label == "mid":
            variant["materials"][0]["mid"] = "90"
        if label == "unknown-eid":
            variant["shells"][0]["element"] = "90"
        if label == "omitted":
            variant["shells"] = []
        if label == "missing-grid":
            variant["supports"].pop()
        if label == "missing-axis-component":
            variant["supports"][0]["components"].pop()
        if label == "extra-component":
            variant["supports"][1]["components"].append(4)
        if label == "unknown-set":
            variant["supports"][0]["set"] = "39"
        write(label, deck, variant)
    tri = copy.deepcopy(side)
    tri["shells"][0]["chart"]["vertices"].pop()
    tri_case = copy.deepcopy(source)
    tri_case["model"]["materials"][0].update(
        kind="orthotropic3d", young=[1, 2, 3], poisson=[0, 0, 0], shear=[1, 1, 1]
    )
    laminate = (
        deck.replace(
            "CQUAD4,701,90,10,20,40,99,3,-.5\r\n,,1,1.,1.,1.,1.", "CTRIA3,701,90,10,20,40,30.0"
        )
        .replace("PSHELL,90,6,2.54,6,,6", "PCOMP,90,,,,,,,,6,2.54,0.,YES")
        .replace("MAT1,6,200000.00000000001,80000.,.25,7.85D-9", "MAT8,6,1.,2.,0.,1.,1.,1.,7850.")
    )
    write("laminate", laminate, tri, tri_case)
    write("ply-count", laminate.replace("2.54,0.,YES", "2.54,0.,YES,6,2.54,0.,YES"), tri, tri_case)
    write("material-type", laminate, tri)
    direct = [
        {"set": "31", "grid": grid, "components": [axis], "support": "1"}
        for grid, axis in (("10", 1), ("40", 6))
    ]
    write("direct", deck, {**side, "supports": direct})
    # Two distinct MIDs, with source ply order opposite to the Case normal.
    tri_case["model"]["materials"].append({**source["model"]["materials"][0], "id": "2"})
    tri["materials"].append({"material": "2", "mid": "7"})
    layers = tri_case["model"]["shells"][0]["layers"]
    second = copy.deepcopy(layers[0])
    second.update(id="2", material="2")
    layers[0]["interval"][1]["numerator"] = "0"
    second["interval"][0]["numerator"] = "0"
    layers.append(second)
    stack = (
        laminate.replace("6,2.54,0.,YES", "7,1.27,0.,YES,6,1.27,0.,YES")
        + "\nMAT1,7,200000.,100000.,0.,7.85D-9"
    )
    write("wrong-order", stack, tri, tri_case)
    chart = tri["shells"][0]["chart"]
    chart["orientation"] = "reversed"
    chart["vertices"].reverse()
    write("reversed", stack, tri, tri_case)
    write("chain", chain, beam_side, beam)
    beam["model"]["masses"] = [
        {
            "kind": "particle",
            "id": "1",
            "mass": 1,
            "target": beam["model"]["supports"][0]["target"],
            "ledger": {"kind": "add", "source": "point", "owner": {"kind": "beam", "id": "1"}},
        }
    ]
    beam_side.update(
        masses=[{"element": "210", "mass": "1"}], joints=[{"element": "211", "joint": "1"}]
    )
    assembly = chain + "\nCONM2,210,11,-1,1.,0.,0.,0.\nRBE2,211,11,123,12,13,0.0\n"
    assembly = assembly.replace("PBEAM,22", "+,YESA,1.,.04,2.-5,2.-5,,3.-5\nPBEAM,22").replace(
        "3.0-5\n+,YESA", "3.0-5,\n+,YESA"
    )
    write("assembly", assembly, beam_side, beam)
    write("bad-member", assembly.replace("123,12,13", "123,12,11"), beam_side, beam)
    write("bad-mass", assembly.replace("210,11", "210,42"), beam_side, beam)
    write("bad-station", assembly.replace("YESA,1.", "YESA,.5"), beam_side, beam)
    write(
        "wrong-kind",
        assembly,
        {
            **beam_side,
            "masses": [{"element": "211", "mass": "1"}],
            "joints": [{"element": "210", "joint": "1"}],
        },
        beam,
    )


generate(Path(sys.argv[1]))
