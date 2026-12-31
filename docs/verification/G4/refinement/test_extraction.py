"""Analytic and mutation checks for check_extraction.py."""

from copy import deepcopy
from math import acos, isclose, pi

from check_extraction import Q, angle, arguments, inspect, relation, require, verify


def analytic():
    # Two orthonormal bases with complex off-diagonal overlaps ic, i.
    # Their principal angles are zero and acos(c). Compare both sides
    # of the 1 radian threshold, including orthogonal subspaces.
    zero = (Q(0), Q(0))
    one = (Q(1), Q(0))
    eye = [[one, zero], [zero, one]]
    for cosine in (Q(0), Q(1, 2), Q(3, 5), Q(1)):
        cross = [[zero, (Q(0), cosine)], [(Q(0), Q(1)), zero]]
        verdict, value = angle(eye, eye, cross)
        require(verdict == ("within" if cosine >= Q(3, 5) else "exceeds"), "decision")
        require(isclose(value, acos(cosine), abs_tol=1e-15), "angle in radians")
    # Mix both planes by complex, invertible changes of basis. The
    # largest angle remains acos(3/5), even with complex off-diagonals.
    two = (Q(2), Q(0))
    u = [[two, zero], [zero, two]]
    c = [[(Q(3, 5), Q(0)), (Q(0), Q(3, 5))], [(Q(0), Q(1)), one]]
    require(isclose(angle(eye, u, c)[1], acos(0.6), abs_tol=1e-15), "mixed columns")
    # Both columns nonorthogonal and scaled, spanning the same plane.
    g = [[one, (Q(0), Q(1))], [(Q(0), Q(-1)), (Q(2), Q(0))]]
    require(angle(g, g, g) == ("within", 0.0), "same complex plane")
    require(angle(eye, eye, [[zero, zero], [zero, zero]]) == ("exceeds", pi / 2), "zero")
    # A rotation and non-unit scale preserve conjugacy. A low-word
    # perturbation leaves only the multiplier evidence.
    left = {"z": [1, 0, 0, 2], "vector": [[1, 0, 1, 0], [2, 0, -1, 0]]}
    right = {"z": [1, 0, 0, -2], "vector": [[2, 0, 2, 0], [-2, 0, 4, 0]]}
    require(relation([left, right], 0, 1) == "exact", "conjugate up to 2i")
    require(relation([left, right, left], 0, 1) == "unconfirmed", "repeated root")
    right["vector"][0][1] = 2**-99
    require(relation([left, right], 0, 1) == "multiplier_only", "low word")


def main():
    args = arguments()
    analytic()
    left, right, report = args.reference, args.count, args.subsets

    def checked(a, b):
        return inspect(a, b, space=args.space, manufactured=args.manufactured)

    expected = checked(left, right)
    verify(expected, report)
    changes = 0

    def reject(fn, *args):
        nonlocal changes
        try:
            fn(*args)
        except ValueError:
            changes += 1
            return
        raise AssertionError("mutation escaped")

    reject(checked, right, left)
    for key in ("case_digest", "si_digest", "environment", "step", "mac", "angle"):
        reject(checked, left, {**right, key: left[key] if key.endswith("digest") else "2"})
    for root_id in range(len(right["points"][-1]["roots"])):
        changed = deepcopy(right)
        changed["points"][-1]["roots"][root_id]["vector"][-1][1] += 1
        reject(checked, left, changed)
    if not args.space:
        reject(verify, expected, report[1:])
    for k in range(1 if args.space else 6):

        def alter(*path, value, subset=k):
            changed = deepcopy(report)
            node = changed if args.space else changed[subset]
            for key in path[:-1]:
                node = node[key]
            node[path[-1]] = value
            reject(verify, expected, changed)

        if not args.space:
            alter("reference_conjugacy", value="unconfirmed")
            alter("observed_conjugacy", value="multiplier_only")
        group = ("groups", 0)
        alter(*group, "fine", value=[0, 0])
        alter(*group, "coarse", value=[1, 0])
        alter(*group, "angle", value="deficient")
        alter(*group, "pairs", value=[])
        for j in range(4):
            pair = (*group, "pairs", j)
            alter(*pair, "indices", value=[0, 4])
            alter(*pair, "turns", value=2)
            for name in ("coarse_hz", "fine_hz", "growth_difference", "delta_rad_s"):
                alter(*pair, name, value=["3", "4"])
            for load in ("force", "moment"):
                for key in ("mac", "real", "imag"):
                    alter(*pair, load, key, value=["3", "4"])
    print(f"rejected {changes} mutations")


if __name__ == "__main__":
    main()
