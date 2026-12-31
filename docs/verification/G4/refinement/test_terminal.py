"""Exercise terminal checks with one altered field at a time on a real sweep."""

from copy import deepcopy

from check_terminal import check, inputs


def main(data, status, legacy, budget_after):
    size = budget_after or 3
    check(data, status, legacy=legacy, budget_after=budget_after)
    changes = [
        (("ok",), True),
        (("code",), 9 if budget_after else 12),
        (("operation",), "arnoldi.actions"),
        (("coverage",), "resolved"),
        (("last_accepted",), size - 1),
        (("pending_trial",), status["accepted_trial"]),
        (("accepted_trial", "parent"), size),
        (("unresolved_ranges", 0, "lower_m_s"), "7"),
        (("accepted_spectra",), status["accepted_spectra"][:-1]),
    ]
    if budget_after:
        changes.extend(
            [
                (("pending_trial",), None),
                (("pending_trial", "speed_m_s"), "6"),
                (("unresolved_ranges", 0, "last_accepted_m_s"), "8"),
            ]
        )
    if not legacy:
        state = "reached_upper" if budget_after else "pending"
        changes.append((("unresolved_ranges", 0, "continuation"), state))
        for i in range(len(status["coverage_gaps"])):
            changes.append((("coverage_gaps", i), "unexpected"))
    for i in range(size):
        point = ("accepted_spectra", i)
        changes.extend([((*point, "trial", "parent"), i + 1), ((*point, "step_s"), "1/32")])
        if i:
            changes.append(((*point, "displacement_groups"), []))
        for j in range(2):
            mode = (*point, "roots", j)
            if not legacy:
                changes.append(((*mode, "at_static_boundary"), True))
                changes.append(((*mode, "multiplier_kind"), "zero"))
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
            check(data, altered, legacy=legacy, budget_after=budget_after)
        except ValueError:
            continue
        raise AssertionError(path)
    print(f"rejected {len(changes)} mutations")


if __name__ == "__main__":
    main(*inputs())
