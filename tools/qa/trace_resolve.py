"""Regenerate and stage a single untouched traceability conflict."""

import subprocess

from tools.qa import trace


def git(*args: str) -> bytes:
    return subprocess.check_output(["git", *args], cwd=trace.REPO)


def resolve() -> int:
    path = trace.MATRIX.relative_to(trace.REPO).as_posix()
    if git("diff", "--name-only", "--diff-filter=U", "-z") != path.encode() + b"\0":
        print("Expected exactly one conflict in", path)
        return 1
    stages = git("ls-files", "-u", "--", path).splitlines()
    if len(stages) != 3 or any(not row.startswith(b"100644 ") for row in stages):
        print("Expected a regular file modified on both sides")
        return 1
    if trace.MATRIX.is_symlink() or not trace.MATRIX.is_file():
        return 1
    if git("ls-files", "--others", "--exclude-standard", "-z"):
        print("Untracked files present")
        return 1
    git("diff", "--quiet", "--", ".", f":(exclude){path}")
    git("diff", "--quiet", "AUTO_MERGE", "--", path)
    original = trace.MATRIX.read_bytes()
    staged = False
    try:
        if trace.main(["matrix"]) or trace.main(["check"]):
            return 1
        git("add", "--", path)
        staged = True
    finally:
        if not staged:
            trace.MATRIX.write_bytes(original)
    return 0


def main() -> int:
    try:
        return resolve()
    except (OSError, subprocess.CalledProcessError) as error:
        print("Cannot safely stage the matrix:", error)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
