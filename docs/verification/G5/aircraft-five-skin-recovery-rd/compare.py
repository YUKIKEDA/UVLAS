"""Record the action in the specified coordinates for direct order-to-order comparisons."""

import json
import os
import sys
from pathlib import Path

import numpy as np
import verify


def run(wing):
    folder = Path(os.environ["OBSERVE"])

    def save(frame, event, value):
        if frame.f_code is verify.check.__code__ and event == "return" and value is not None:
            np.save(folder / f"{wing}-action.npy", frame.f_locals["loads"])

    sys.setprofile(save)
    try:
        data = verify.check(wing)
    finally:
        sys.setprofile(None)
    print(json.dumps(data, indent=2, allow_nan=False, default=lambda a: a.tolist()))


if __name__ == "__main__":
    run(sys.argv[1])
