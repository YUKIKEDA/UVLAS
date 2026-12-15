"""A38: independent periodic heave and pitch of each wing; retain both final cycles."""

import csv
import math
import sys
from importlib.metadata import version
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from check import (
    AMPLITUDE,
    DRIVES,
    advance,
    geometry,
    make_state,
    release,
)
from sharpy.aero.models.aerogrid import Aerogrid
from sharpy.aero.utils import uvlmlib


def solve(grid, drive, n, dest):
    a, s, opt = make_state(grid, drive, n)
    dt = opt["dt"]
    history = []
    responses = []
    bound = []
    wake = []
    track = []
    err = []
    for i in range(11 * n + 1):
        old_bound = np.array(a.gamma)[:, -1].copy()
        old_wake = np.array([x[0].copy() for x in a.gamma_star])
        z, vel = advance(grid, drive, n, i, a, s, opt)
        if i > 0:
            err.append(release(a, z, vel, old_bound, old_wake, dt))
        Aerogrid.compute_gamma_dot(dt, a, history)
        history = [SimpleNamespace(gamma=[g.copy() for g in a.gamma])]
        uvlmlib.uvlm_calculate_unsteady_forces(a, s, opt)
        if i < 9 * n:
            continue
        values = []
        for w in range(2):
            f = a.forces[w] + a.dynamic_forces[w]
            m = np.cross(a.zeta[w].T - [0.375, 0.0, 0.0], f[:3].T) + f[3:].T
            values.extend([f[2].sum(), m[:, :, 1].sum()])
        responses.append(values)
        bound.append(np.array(a.gamma))
        wake.append([ww[0].copy() for ww in a.gamma_star])
        track.append([ww[:, 0].copy() for ww in a.zeta_star])
    data = np.array(responses)
    record = {
        "loads": data,
        "gamma": np.array(bound),
        "shed": np.array(wake),
        "front": np.array(track),
        "time_s": np.arange(9 * n, 11 * n + 1) * dt,
        "final_wake": np.array(a.zeta_star),
        "final_strength": np.array(a.gamma_star),
        "release": np.array(err),
    }
    assert all(np.isfinite(v).all() for v in record.values())
    np.savez_compressed(dest / f"{DRIVES[drive]}-{n}.npz", **record)
    print(
        drive,
        n,
        np.max(np.abs(data[n:] - data[: n + 1]), axis=0),
        np.max(np.array(err)[:, 2]),
        flush=True,
    )
    return data


def main():
    assert version("ic-sharpy") == "2.4"
    dest = Path(sys.argv[1])
    dest.mkdir(exist_ok=False)
    grid, _ = geometry()
    with (dest / "responses.csv").open("x") as fp:
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(
            [
                "steps",
                "drive",
                "output",
                "real",
                "imag",
                "amplitude",
                "phase_deg",
                "max_cycle_delta",
                "max_halfstep_delta",
            ]
        )
        for drive, name in enumerate(DRIVES):
            for n in (64, 128):
                data = solve(grid, drive, n, dest)
                now = data[n:-1]
                if n == 64:
                    coarse = now.copy()
                harmonic = np.fft.fft(now, axis=0)[1] * 2 / n / AMPLITUDE
                for j, key in enumerate(("main-Fz", "main-My", "tail-Fz", "tail-My")):
                    delta = np.max(abs(data[n:, j] - data[: n + 1, j]))
                    diff = np.max(abs(coarse[:, j] - now[::2, j])) if n == 128 else ""
                    value = harmonic[j]
                    writer.writerow(
                        [
                            n,
                            name,
                            key,
                            value.real,
                            value.imag,
                            abs(value),
                            math.degrees(np.angle(value)),
                            delta,
                            diff,
                        ]
                    )
                fp.flush()


if __name__ == "__main__":
    main()
