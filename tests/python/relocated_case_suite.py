"""IO4-01/02: exercise exactly the relocated inputs used to verify a private runtime."""

import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools/qa"))
from private_runtime_image import copy_case_validation_suite


def main():
    script, extension, cli, examples = (Path(arg).resolve(strict=True) for arg in sys.argv[1:])
    with tempfile.TemporaryDirectory() as workspace:
        work = Path(workspace)
        copied, data = copy_case_validation_suite(script, examples, work)
        # Move after copying and launch from an empty directory. Neither the
        # source directory nor the first temporary location is the working dir.
        moved = (work / "case-validation").rename(work / "移設先 case")
        runner = moved / copied.relative_to(work / "case-validation")
        cwd = work / "empty"
        cwd.mkdir()
        result = subprocess.run(
            [sys.executable, "-I", "-B", runner, extension, cli, data], cwd=cwd, check=False
        )
        return result.returncode


if __name__ == "__main__":
    sys.exit(main())
