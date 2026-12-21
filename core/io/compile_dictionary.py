"""Compile the normative FD tables into closed record descriptors for C++."""

import json
import re
import sys
from pathlib import Path

SPECS = Path(__file__).resolve().parents[2] / "docs/specs/foundation"


def members(text):
    # Only a top-level comma followed by a field name starts the next member.
    result = []
    for item in re.split(r",\s*(?=[a-z][a-z0-9_]*\??:)", text):
        key, kind = item.strip().split(":", 1)
        if not re.fullmatch(r"[a-z][a-z0-9_]*\??", key):
            raise ValueError(item)
        kind = kind.translate(str.maketrans("²³⁴", "234")).replace(
            "対応Ref<Shell/Beam/Mass>", "TargetRef"
        )
        result.append((key.rstrip("?"), kind, key.endswith("?")))
    return result


def tables():
    records = {}
    for source in ("case-schema-fields.md", "case-initial-physical-state-contract.md"):
        for line in (SPECS / source).read_text(encoding="utf-8").splitlines():
            if not line.startswith("| "):
                continue
            label, text = (s.strip() for s in line.split("|")[1:3])
            if not re.match("[A-Z]", label) or ":" not in text or label == "PointValue":
                continue
            family, _, branch = label.partition(" ")
            name = family.split("<")[0]
            if (name, branch) in records and label != "Perturbation physical":
                raise ValueError(label)
            records[name, branch] = members(text)
    # CS-02 defines the two common leaf records outside the FD tables.
    records["Rational", ""] = members("numerator:Text, denominator:Text")
    records["FileRef", ""] = members(
        "source_id:Id<Source>, path:Text, sha256:Digest, role:FileRole"
    )
    return records


def generate():
    records = tables()

    # Reachability through typed members (never match keys against raw JSON).
    def child(kind):
        while kind.startswith("List<"):
            kind = kind[5:-1]
        return kind.partition("<")[0]

    contains = {"FileRef"}
    while True:
        parents = {
            family
            for (family, _), items in records.items()
            if any(child(kind) in contains for _, kind, _ in items)
        }
        if parents <= contains:
            break
        contains |= parents
    fields = []
    rows = []
    for (name, branch), items in records.items():
        selector = ""
        options = ""
        if branch:
            if name == "InitialPoint":
                selector = "target.kind"
                options = branch
            else:
                selector = {
                    "LinearPolicy": "backend",
                    "ErrorGroup": "status",
                    "ExprNode": "op",
                }.get(name, "kind")
                key, tag, optional = items[0]
                if key != selector or optional or not tag.startswith("Tag{"):
                    raise ValueError((name, branch, items))
                options = tag[4:-1]
        rows.append((name, branch, selector, options, len(fields), len(items)))
        for key, original, optional in items:
            kind = original
            if kind == "List<Tag{同じ集合}>":
                kind = f"List<{items[1][1]}>"
            if not kind.isascii() or " " in kind:
                raise ValueError((name, key, kind))
            fields.append((key, kind, optional, child(kind) in contains))

    def array(kind, name, entries):
        lines = [f"constexpr {kind} {name}[] = {{"]
        lines.extend("    {" + ", ".join(map(json.dumps, row)) + "}," for row in entries)
        return "\n".join([*lines, "};", ""])

    return array("Field", "fields", fields) + array("Record", "records", rows)


if __name__ == "__main__":
    Path(sys.argv[1]).write_bytes(generate().encode("ascii"))
