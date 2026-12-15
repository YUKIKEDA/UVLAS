"""Compare serial and batched full-shape synthetic products, without campaign inputs."""
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
from resource import getrusage, RUSAGE_SELF
from time import perf_counter, process_time

import numpy as np

import inverse_defect as defect


def check(workers, matrix, lefts):
    raw = []

    def record(begin, j, *axes):
        raw.append((begin, j, *[sha256(a.tobytes()).hexdigest() for a in axes]))

    widths = np.empty((4*defect.ROW, defect.COLUMN))
    rows = [(k*defect.ROW, lefts[k], widths[k*defect.ROW:(k+1)*defect.ROW], None, [0])
            for k in range(4)]
    cpu, wall = process_time(), perf_counter()
    for begin in range(0, 4, workers):
        defect.fill_group(rows[begin:begin+workers], lambda j, k: matrix[:, j:k],
                          defect.COLUMN, defect.COLUMN, 38, 38, defect.INNER, record)
    timing = dict(workers=workers, wall_seconds=perf_counter()-wall,
                  cpu_seconds=process_time()-cpu, process_peak_kib=getrusage(RUSAGE_SELF).ru_maxrss)
    return timing, dict(bounds_sha256=raw, integer_caps=[row[-1][0] for row in rows],
                        widths_sha256=sha256(widths.tobytes()).hexdigest())


def main():
    if os.environ.get("OPENBLAS_NUM_THREADS") != "1" or platform.system() != "Linux":
        raise ValueError("Use Linux and one thread per BLAS call")
    defect.bound.binary64_environment()
    rng = np.random.default_rng(20261215)
    n = defect.recover.ROWS

    def words(shape):
        return [rng.integers(-2**38, 2**38, size=shape, dtype=np.int64) for _ in range(2)]

    right = words((n, defect.COLUMN))
    matrix = (right[0]+1j*right[1])/2**38
    del right
    lefts = [words((defect.ROW, n)) for _ in range(4)]
    expected = None
    measurements = []
    for workers in (1, 4, 4, 1, 1, 4):
        timing, result = check(workers, matrix, lefts)
        if expected is None:
            expected = result
        if result != expected:
            raise ValueError("Worker count changed an interval, exact cap or width")
        measurements.append(timing)
    return dict(scope="four synthetic row tiles and one shared operator panel",
                seed=20261215, shape=[defect.ROW, n, defect.COLUMN], numpy=np.__version__,
                os=platform.platform(), python=platform.python_version(), blas_threads=1,
                proof=defect.recover.digest(Path(defect.__file__)),
                arithmetic=defect.recover.digest(Path(defect.bound.__file__)),
                measurements=measurements, comparison=expected)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
