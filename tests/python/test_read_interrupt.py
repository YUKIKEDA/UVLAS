"""IO4-01: Linux SIGINT before publishing CLI output and within a blocked pipe."""

import hashlib
import json
import os
import select
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

CLI = Path(sys.argv.pop(1)).resolve()
EXAMPLES = Path(sys.argv.pop(1))


def encode(value):
    return json.dumps(value, ensure_ascii=False).encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


class ReadInterrupt(unittest.TestCase):
    def test_interrupt(self):
        with tempfile.TemporaryDirectory() as workspace:
            root = Path(workspace)
            model = json.loads(EXAMPLES.read_bytes())["schema_examples"]["structural_static"]
            case = encode(model).ljust(512 << 10, b" ")
            resolved = b"{}".ljust(8 << 20, b" ")
            build = json.loads(subprocess.check_output([CLI, "--build-info"], timeout=10))
            provenance = encode(
                {
                    "build": build,
                    "original_case": {
                        "source_id": "0",
                        "byte_count": str(len(case)),
                        "sha256": digest(case),
                    },
                    "resolved_case_sha256": digest(resolved),
                }
            )
            status = encode(
                {
                    "completed": True,
                    "exit_code": 0,
                    "failure": None,
                    "last_accepted": None,
                    "provenance_sha256": digest(provenance),
                }
            )
            files = {
                "case.json": case,
                "status.json": status,
                "provenance.json": provenance,
                "resolved-case.json": resolved,
            }
            for name, content in files.items():
                (root / name).write_bytes(content)
            for command in ("validate", "si-catalog", "inspect"):
                args = [CLI, command, "." if command == "inspect" else "case.json"]
                with self.subTest(command=command):
                    self.interrupt_reader(root, args)
                    success = subprocess.run(
                        args, cwd=root, capture_output=True, timeout=20, check=False
                    )
                    self.assertEqual(success.returncode, 0, success.stderr)
                    self.assertTrue(success.stdout)
            self.interrupt_publisher(root)
            self.assertEqual({p.name: p.read_bytes() for p in root.iterdir()}, files)

    def stop_registered_reader(self, child):
        status = Path("/proc") / str(child.pid) / "status"

        def registered():
            caught = status.read_text().split("SigCgt:", 1)[1].split()[0]
            return int(caught, 16) & (1 << (signal.SIGINT - 1))

        deadline = time.monotonic() + 10
        while child.poll() is None:
            if registered():
                child.send_signal(signal.SIGSTOP)
                # A fast child may have started writing between the observation
                # and SIGSTOP. Verify the handler again with all threads stopped.
                while child.poll() is None:
                    events = os.WSTOPPED | os.WEXITED | os.WNOHANG | os.WNOWAIT
                    event = os.waitid(os.P_PID, child.pid, events)
                    if event is not None:
                        return event.si_code == os.CLD_STOPPED and registered()
                    self.assertLess(time.monotonic(), deadline)
                    time.sleep(0.0002)
                return False
            self.assertLess(time.monotonic(), deadline)
            time.sleep(0.0002)
        return False

    def interrupt_reader(self, root, args):
        for _ in range(3):
            with (
                tempfile.TemporaryFile() as output,
                subprocess.Popen(
                    args, cwd=root, stdout=output, stderr=subprocess.PIPE, start_new_session=True
                ) as child,
            ):
                try:
                    if not self.stop_registered_reader(child):
                        continue
                    child.send_signal(signal.SIGINT)
                    child.send_signal(signal.SIGCONT)
                    _, err = child.communicate(timeout=10)
                    self.assertEqual(child.returncode, 130, err)
                    self.assertIn(b"interrupted", err)
                    self.assertEqual(output.tell(), 0)
                    return
                finally:
                    if child.poll() is None:
                        child.kill()
        self.fail("reader did not expose a SIGINT handler before publishing")

    def interrupt_publisher(self, root):
        # A consumer that stops reading must not leave the CLI stuck in write().
        with subprocess.Popen(
            [CLI, "inspect", ".", "--resolved-case"],
            cwd=root,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            start_new_session=True,
            pipesize=4096,
        ) as child:
            try:
                self.assertTrue(select.select([child.stdout], [], [], 10)[0])
                self.assertEqual(child.stdout.read(1), b"{")
                child.send_signal(signal.SIGINT)
                self.assertEqual(child.wait(timeout=5), -signal.SIGINT)
            finally:
                if child.poll() is None:
                    child.kill()


if __name__ == "__main__":
    unittest.main()
