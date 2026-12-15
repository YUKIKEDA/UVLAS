"""IO4-01, IO4-06: interrupt a running child, never the test runner's process group."""

import os
import signal
import subprocess
import time
from pathlib import Path


def interrupt(test, executable, folder, command, *, case, requirements, checkpoint=None):
    args = [executable, command]
    if checkpoint is not None:
        args.extend([checkpoint, "--case"])
    args.extend([case, "--si-requirements", requirements])

    def snapshot():
        return {
            path.relative_to(folder): path.read_bytes() if path.is_file() else None
            for path in folder.rglob("*")
        }

    before = snapshot()
    with subprocess.Popen(
        args, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.PIPE, start_new_session=True
    ) as child:
        try:
            # Linux /proc field 14 is the process's user CPU time. Wait until the
            # child is computing, independent of contention with other CTest jobs.
            stat = Path("/proc") / str(child.pid) / "stat"
            ticks = os.sysconf("SC_CLK_TCK")
            deadline = time.monotonic() + 10
            while child.poll() is None:
                fields = stat.read_text().rsplit(")", 1)[1].split()
                if int(fields[11]) * 5 >= ticks:
                    child.send_signal(signal.SIGINT)
                    break
                test.assertLess(time.monotonic(), deadline)
                time.sleep(0.005)
            out, err = child.communicate(timeout=10)
        finally:
            if child.poll() is None:
                child.kill()
    test.assertEqual(child.returncode, 130, err)
    test.assertEqual(out, b"")
    test.assertTrue(err.startswith(f"{command}: interrupted at ".encode()), err)
    test.assertEqual(snapshot(), before)
