"""IO4-01, IO4-02, IO4-06: interrupt a running child, never the test runner's process group."""

import importlib
import os
import runpy
import signal
import subprocess
import sys
import threading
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


def interrupt_python(test, directory, folder, *, case, requirements, checkpoint, repeat_cli=None):
    """Run in an isolated child so signal state and cancellation belong to it."""
    before = {
        path.relative_to(folder): path.read_bytes() if path.is_file() else None
        for path in folder.rglob("*")
    }
    result = subprocess.run(
        [sys.executable, "-I", "-B", __file__, directory, case, requirements, checkpoint]
        + ([repeat_cli] if repeat_cli else []),
        cwd=folder,
        capture_output=True,
        start_new_session=True,
        timeout=90 if repeat_cli else 12,
        check=False,
    )
    test.assertEqual(result.returncode, 0, result.stderr)
    expected = b"prepare\nrun\nresume\nprepare owned\nrun owned\n"
    test.assertEqual(result.stdout, expected + (b"chain\n" if repeat_cli else b""))
    test.assertEqual(result.stderr, b"")
    test.assertEqual(
        before,
        {
            path.relative_to(folder): path.read_bytes() if path.is_file() else None
            for path in folder.rglob("*")
        },
    )


def check_python():
    directory, case, requirements, checkpoint = map(Path, sys.argv[1:5])
    sys.path.insert(0, str(directory))
    api = importlib.import_module("_uvlas")
    owner = api.load_case(case).value
    baseline = api.si_catalog(owner).value

    class Cancelled(Exception):
        pass

    def custom(_signum, _frame):
        if threading.current_thread() != threading.main_thread():
            raise AssertionError("wrong handler thread")
        raise Cancelled

    for owned in (False, True):
        handler = custom if owned else signal.default_int_handler
        expected = Cancelled if owned else KeyboardInterrupt
        signal.signal(signal.SIGINT, handler)
        for command in ("prepare", "run") if owned else ("prepare", "run", "resume"):
            stop = threading.Event()
            # Use CPU consumed by this process so other CTest jobs cannot
            # trigger the signal while this child is waiting for a timeslice.
            deadline = time.process_time() + 0.15

            def send(*, stop=stop, deadline=deadline):
                while not stop.wait(0.005):
                    if time.process_time() >= deadline:
                        os.kill(os.getpid(), signal.SIGINT)
                        return

            sender = threading.Thread(target=send)
            sender.start()
            try:
                if command == "resume":
                    reply = api.resume(checkpoint, case=case, si_requirements=requirements)
                else:
                    reply = getattr(api, command)(
                        owner if owned else case, si_requirements=requirements
                    )
            except expected:
                print(command + (" owned" if owned else ""), flush=True)
            else:
                raise AssertionError((command, reply.diagnostic))
            finally:
                stop.set()
                sender.join()
            if (case.parent / "results").exists():
                raise AssertionError(f"{command}: result published after interrupt")
            if (
                signal.getsignal(signal.SIGINT) is not handler
                or api.si_catalog(owner).value != baseline
            ):
                raise AssertionError("signal disposition or immutable case changed")


if __name__ == "__main__":
    check_python()
    if len(sys.argv) == 6:
        # Run in this exact interpreter, including the _uvlas already imported
        # by check_python. The beam test invokes the CLI only as a comparator.
        sys.argv = [__file__, sys.argv[1], sys.argv[5]]
        suite = runpy.run_path(str(Path(__file__).with_name("test_static_run.py")))
        suite["StaticRun"]("test_static_chain_run").debug()
        print("chain")
