"""Exercise terminal checks with one altered field at a time on a real sweep."""

import sys
from copy import deepcopy

from check_refinement import read_json
from check_terminal import check


def main(data, status):
    check(data, status)
    changes = [
        (("ok",), True),
        (("code",), 12),
        (("operation",), "arnoldi.actions"),
        (("coverage",), "resolved"),
        (("last_accepted",), 2),
        (("pending_trial",), status["accepted_trial"]),
        (("accepted_trial", "parent"), 0),
        (("unresolved_ranges", 0, "lower_m_s"), "7"),
        (("accepted_spectra",), status["accepted_spectra"][:2]),
    ]
    for i in range(3):
        point = ("accepted_spectra", i)
        changes.extend([((*point, "trial", "parent"), i + 1), ((*point, "step_s"), "1/16")])
        if i:
            changes.append(((*point, "displacement_groups"), []))
        for j in range(2):
            mode = (*point, "roots", j)
            for key, value in (("growth_sign", "stable"), ("real", [0, 0]), ("imag", [0, 0])):
                changes.append(((*mode, key), value))
            for key in ("growth_per_s", "angular_frequency_rad_s"):
                changes.append(((*mode, "principal", key), ["0", "0"]))
    for path, value in changes:
        altered = deepcopy(status)
        node = altered
        for k in path[:-1]:
            node = node[k]
        node[path[-1]] = value
        try:
            check(data, altered)
        except ValueError:
            continue
        raise AssertionError(path)
    print(f"rejected {len(changes)} mutations")


if __name__ == "__main__":
    sys.set_int_max_str_digits(11000)
    main(read_json(sys.argv[1]), read_json(sys.argv[2]))
