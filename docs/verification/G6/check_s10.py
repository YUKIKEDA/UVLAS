"""Check the A5-03 selection against unmodified public metadata, offline."""

import json
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile


def require(ok: bool, field: str) -> None:
    if not ok:
        raise ValueError(field)


def check(directory: Path) -> None:
    runs = directory / "Run_Numbers.xlsx"
    root = Path(__file__).resolve().parents[3]
    record = json.loads(
        (root / "rd/acceptance/s10/records/s10-reference-metadata-result.json").read_text(
            encoding="utf-8"
        )
    )
    digest = record["artifacts"]["build/analysis/s10-reassessment/Run_Numbers.xlsx"]
    require(sha256(runs.read_bytes()).hexdigest() == digest, "run table")
    data = json.loads((directory / "public-inspection.json").read_text(encoding="utf-8"))
    require(
        data["source"] == "https://zenodo.org/records/19114860" and data["version"] == "v1",
        "version",
    )
    files = Counter(x["name"] for x in data["raw_inventory"])
    rows = {}
    with ZipFile(runs) as book:
        strings = [
            "".join(x.itertext()) for x in ElementTree.fromstring(book.read("xl/sharedStrings.xml"))
        ]
        sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
        for row in sheet.findall(".//{*}row"):
            values = {}
            for cell in row:
                text = cell.findtext("{*}v")
                if text:
                    values[cell.attrib["r"][0]] = (
                        strings[int(text)] if cell.get("t") == "s" else text
                    )
            rows[int(row.attrib["r"])] = values
    expected = [
        *((67 + i, "GVT", "GVT", 4004, 0, "0", "LE", i + 1) for i in range(7)),
        *((61 + i, "GVT", "GVT", 4003, 0, "0", "TE", i + 1) for i in range(6)),
        *((22 + i, "STATIC", "static", 4012, 3, str(20 + 10 * i), "TE", 1) for i in range(6)),
        (50, "FLUTTER", "Flutter", 4030, 0, "20p", "LE", 1),
        (103, "Wire_pull", "static_wire", 4110, 0, "20", "TE", 1),
    ]
    for index, kind, tag, run, angle, speed, side, version in expected:
        name = f"S10_raw_data_Type_{tag}_ID_{run}_rAoA_{angle}_vel_{speed}"
        name += f"_TipWeight_FPS_{side}_II_ver_{version}"
        row = rows[index]
        require(
            (row["B"], row["C"], row["D"], row["F"])
            == (name, kind, "-" if kind == "GVT" else str(angle), side),
            f"row {index}: {row}",
        )
        require(files[f"raw_data/{name}.mat"] == 1, name)
    decay = (directory / "4110.mat").read_bytes()
    require(
        sha256(decay).hexdigest()
        == "56f9e34ede97c07d5e3103cb52101c3fc7d3905cfb2c19232325b7beb749890f",
        "decay",
    )
    print(f"{len(expected)} records matched; experimental qualification pending")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
