"""Compare an energy derivative against a direct FP64 Piola contraction."""

import json
from fractions import Fraction as Q
from pathlib import Path

from point import check, data

E = 200000000000
# Unit axial displacement over a two metre length, zero at the supported end.
# World y=2+2s. Each direction is an admissible displacement varying in s.
H = [Q(1, 2) if i == 4 else Q() for i in range(9)]
B = [[Q(1, 2) if i == 3 * axis + 1 else Q() for i in range(9)] for axis in range(3)]


def exact(F, w):
    def strain(A):
        return [
            sum(A[3 * k + i] * A[3 * k + j] for k in range(3)) / 2 - Q(i == j, 2)
            for i in range(3)
            for j in range(3)
        ]

    def potential(t, direction, s):
        A = [f + t * h + s * b for f, h, b in zip(F, H, direction)]
        return w * E * sum(x * x for x in strain(A)) / 2

    # Polarization by degree-four exact central stencils, no constitutive derivative used.
    def diff(func):
        return (func(-2) - 8 * func(-1) + 8 * func(1) - func(2)) / 12

    def force(t, b):
        return diff(lambda s: potential(t, b, s))

    return (
        strain(F),
        [force(0, b) for b in B],
        [diff(lambda t, b=b: force(t, b)) for b in B],
    )


def fp(A, w, omit=False):
    young = E
    half = Q(1, 2) if isinstance(w, Q) else 0.5
    G = [
        [sum(A[3 * k + i] * A[3 * k + j] for k in range(3)) for j in range(3)]
        for i in range(3)
    ]
    S = [young * (G[i][1] - (i == 1)) / 2 for i in range(3)]
    dS = [young * (A[3 + i] * half + (i == 1) * half * A[4]) / 2 for i in range(3)]
    P = [sum(A[3 * k + j] * S[j] for j in range(3)) * w / 2 for k in range(3)]
    D = [
        (
            sum(A[3 * k + j] * dS[j] for j in range(3))
            + (half * S[1] if k == 1 and not omit else 0)
        )
        * w
        / 2
        for k in range(3)
    ]
    return P, D


def error(v, r):
    return float(max(abs(Q(x) - y) for x, y in zip(v, r)))


def compare(F, point):
    w = point["w"]
    g, R, K = exact(F, w)
    check(fp(F, w) == (R, K))
    P2, D2 = fp(point["F64"], point["w64"])
    A = list(map(float, F))
    P, D = fp(A, float(w))
    steps = {}
    for k in (8, 12, 16, 20, 24, 28):
        h = 2.0**-k

        def at(t):
            return fp([a + t * float(x) for a, x in zip(A, H)], float(w))[0]

        fd = [(plus - minus) / (2 * h) for plus, minus in zip(at(h), at(-h))]
        steps[str(k)] = {"fd_N_m": fd, "abs_N_m": error(fd, K)}
    return {
        "F": F,
        "green": g,
        "force_N": R,
        "tangent_N_m": K,
        "fp_force_N": P,
        "fp_tangent_N_m": D,
        "full_force_difference_N": error(P2, R),
        "full_tangent_difference_N_m": error(D2, K),
        "full_force_N": P2,
        "full_tangent_N_m": D2,
        "force_difference_N": error(P, R),
        "tangent_difference_N_m": error(D, K),
        "missing_geometric_N_m": error(fp(A, float(w), True)[1], K),
        "missing_duffy_N": error(fp(A, float(w) / (1 - float(point["u"])))[0], R),
        "central_difference": steps,
    }


results = []
for state, point, F in data():
    out = compare(F, point)
    results.append(dict(state=state, point=point, **out))
    print(
        state,
        [float(v) for v in out["force_N"]],
        [float(v) for v in out["tangent_N_m"]],
    )
    print({k: v for k, v in out.items() if isinstance(v, float)})
    print({k: v["abs_N_m"] for k, v in out["central_difference"].items()})
check([r["state"] for r in results] == ["0", "1"])
check(results[0]["F"] == [1, 0, 0, 0, 1, 0, 0, 0, 1])
for case in results:
    for prefix in ("", "full_"):
        check(
            case[prefix + "force_difference_N"] < 1e-12
            and case[prefix + "tangent_difference_N_m"] < 1e-10
        )
    check(case["central_difference"]["20"]["abs_N_m"] < 1e-9)
trial = results[1]
check(trial["missing_geometric_N_m"] > 1e-4 and trial["missing_duffy_N"] > 1e-7)
check(
    trial["central_difference"]["24"]["abs_N_m"]
    > trial["central_difference"]["20"]["abs_N_m"]
)
Path("result.json").write_text(json.dumps(results, default=str, indent=2) + "\n")
