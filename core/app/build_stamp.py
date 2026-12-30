"""Generate build provenance at build time, including uncommitted core inputs."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path


def git(root: Path, *args: str) -> str:
    return (
        subprocess.check_output(["git", "-C", str(root), *args], stderr=subprocess.DEVNULL)
        .decode("utf-8")
        .strip()
    )


def main() -> None:
    root = Path(__file__).resolve().parents[2]
    output, schema, settings, archive = map(Path, sys.argv[1:])
    try:
        commit = git(root, "rev-parse", "--verify", "HEAD")
        dirty = bool(git(root, "status", "--porcelain", "--untracked-files=normal"))
    except (OSError, subprocess.CalledProcessError, UnicodeError):
        commit, dirty = "unknown", True
    manifest = root / "vcpkg.json"
    inputs = [manifest, root / "vcpkg-configuration.json"]
    inputs.extend(
        f
        for f in (root / "core").rglob("*")
        if f.suffix in {".cpp", ".hpp", ".cmake", ".py"} or f.name == "CMakeLists.txt"
    )
    files = {f.relative_to(root).as_posix(): f for f in inputs}
    files["generated/schema_table.inc"] = schema
    content = hashlib.sha256()
    for name, path in sorted(files.items()):
        content.update(name.encode("utf-8") + b"\0")
        content.update(hashlib.sha256(path.read_bytes()).digest())
    stamp = {
        "version": json.loads(manifest.read_bytes())["version-string"],
        "commit": commit,
        "uncommitted_changes": dirty,
        "source_sha256": content.hexdigest(),
        "settings_sha256": hashlib.sha256(settings.read_bytes()).hexdigest(),
    }
    archive_hash = hashlib.sha256(archive.read_bytes()).hexdigest() if archive.is_file() else ""
    parts = [
        f'[[maybe_unused]] constexpr char archive_hash[] = "{archive_hash}";',
        f"constexpr bool known_commit = {str(commit != 'unknown').lower()};",
        "void add_stamp(Object& data) {",
    ]
    for name, value in sorted(stamp.items()):
        parts.append(f'    data.set("{name}", {json.dumps(value)});')
    parts.append("}")
    header = ("\n".join(parts) + "\n").encode()
    if not output.exists() or output.read_bytes() != header:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_bytes(header)


if __name__ == "__main__":
    main()
