"""Compare recorded channels of S10 run 4110 offline. No release or calibration fit."""

import json
import sys
from pathlib import Path

import numpy as np
from check_s10 import check, require
from scipy.io import loadmat


def inspect(data):
    require(data["velocity"] == "20" and data["tip_weight_mass"] == "FPS_TE_II", "run")

    def array(key, *shape):
        values = data[key]
        require(values.shape == shape and np.isfinite(values).all(), key)
        return values

    # Compare the supplied channels with their actual columns, including the clock.
    signals = ("time", "AOA", "DynP", "vel")
    for hz, count in [(1000, 24855), (240, 5965)]:
        block = array(f"tunnel_data{hz}hz", count, 13)
        for name, column in zip(signals, (2, 3, 11, 12), strict=True):
            signal = array(f"{name}_{hz}hz", count)
            require(np.array_equal(signal, block[:, column - 1]), f"{name} {hz}")
        require(np.all(np.diff(block[:, 1]) > 0), f"time order {hz}")

    # No nearest-neighbour selection, resampling or inferred offset.
    common = {}
    for name in signals:
        a, b = data[f"{name}_1000hz"][::25], data[f"{name}_240hz"][::6]
        require(a.size == b.size == 995, f"nominal grid {name}")
        common[name] = float(np.max(np.abs(a - b)))

    raw = array("cam_data_unfitted", 5965, 98)
    require(np.array_equal(raw[:, 0], np.arange(33, 5998)), "camera frames")
    axes = raw[:, 2:].reshape(5965, 32, 3)
    converted = np.stack((axes[:, :, 2], -axes[:, :, 1], axes[:, :, 0]), axis=2)
    unfilled = array("cam_data_nofill", 5965, 32, 3)
    require(np.array_equal(converted, unfilled), "camera axis order and signs")
    delta = np.abs(array("cam_data", 5965, 32, 3) - unfilled)
    rows, markers = np.nonzero(np.any(delta != 0, axis=2))
    require(np.unique(rows).size == rows.size == 17, "changed frames")
    require(np.all(unfilled[rows, markers, 2] == 0), "third coordinate before filling")
    require(np.count_nonzero(delta) == 50, "changed components")
    indices, counts = np.unique(markers + 1, return_counts=True)
    require(indices.tolist() == [4, 19] and counts.tolist() == [1, 16], "changed markers")

    strains = array("strains_all", 24855, 30)
    for label, start in (("LE", 0), ("TE", 15)):
        side = array(f"strains_{label}", 24855, 15)
        require(np.array_equal(side, strains[:, start : start + 15]), f"strains {label}")

    tick = array("accelomer_1_data", 16755, 4)[:, -1]
    require(np.all(np.diff(tick) > 0), "inertial time order")
    for key, width in [("accelomer_2_data", 4), ("gyro_1_data", 3), ("gyro_2_data", 3)]:
        require(np.array_equal(tick, array(key, 16755, width)[:, -1]), key)
    return {
        "nominal_25_ms_max_abs_difference": common,
        "camera_raw_time_vs_240_hz_max_s": float(np.max(np.abs(raw[:, 1] - data["time_240hz"]))),
        "camera_changed_components_by_axis": np.count_nonzero(delta, axis=(0, 1)).tolist(),
        "camera_max_abs_difference_recorded_units": delta.max(axis=(0, 1)).tolist(),
        "inertial_min_max_step_s": [float(np.min(np.diff(tick))), float(np.max(np.diff(tick)))],
        "experimental_reference_qualified": False,
    }


if __name__ == "__main__":
    root = Path(sys.argv[1])
    check(root)  # Includes the frozen SHA-256 of the extracted MAT file.
    raw_data = loadmat(root / "4110.mat", simplify_cells=True)["raw_data_organized"]
    print(json.dumps(inspect(raw_data), indent=2, allow_nan=False))
