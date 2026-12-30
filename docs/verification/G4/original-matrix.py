"""J1 diagnostic. Pass --mapping to include the loaded fixture's PG input errors."""

import sys
from fractions import Fraction as Q
from pathlib import Path

N = 229
BITS = 192
S = 1 << BITS
Matrix = list[list[int]]


def enclose(value: str, width: str) -> tuple[int, int]:
    # No common-denominator reduction on multi-kilobyte integer strings.
    def scaled(text: str) -> tuple[int, int]:
        num, _, den = text.partition("/")
        a, b = int(num), int(den or "1")
        if b <= 0:
            raise ValueError("denominator")
        return divmod(S * a, b)

    c, rem = scaled(value)
    w, tail = scaled(width)
    if w < 0:
        raise ValueError("negative width")
    return c, w + int(tail != 0) + int(rem != 0)


def read(paths: list[str], mapping=False):
    entries = {}
    sites = {}
    residual = {}
    steps = {}
    for path in paths:
        with Path(path).open() as stream:
            for line in stream:
                parts = line.split()
                if not parts or parts[0] not in ("column", "entry", "site", "residual"):
                    continue
                tag, key, *data = parts
                j = int(key)
                if tag == "column":
                    if j in steps:
                        raise ValueError("duplicate column")
                    steps[j] = int(data[0])
                    entries[j], sites[j] = [], []
                elif tag == "entry":
                    entries[j].append(enclose(*data))
                elif tag == "residual":
                    if j in residual:
                        raise ValueError("duplicate equation")
                    residual[j] = enclose(*data)
                else:
                    if len(data) != 12:
                        raise ValueError("site")
                    sites[j].append([Q(x) for x in data])
    if any(x <= 0 for x in steps.values()):
        raise ValueError("missing P1 usage")
    if sorted(entries) != list(range(N)) or any(len(v) != N for v in entries.values()):
        raise ValueError("matrix shape")
    slots = list(range(216)) + [864] + [866 + 6 * i + k for i in range(4) for k in range(3)]
    if sorted(residual) != slots:
        raise ValueError("residual slots")
    if any(len(v) != 10 or v[:5] != sites[0][:5] for v in sites.values()):
        raise ValueError("inconsistent base geometry")
    for i in range(10):
        peak = [max(abs(v[i][k]) for v in sites.values()) for k in range(12)]
        print("site", i, *(f"{float(max(peak[j:j+3])):.6g}" for j in range(0, 12, 3)))
    print("P1 steps", sum(steps.values()))
    a, w = [
        [[entries[j][i][k] for j in range(N)] for i in range(N)] for k in (0, 1)
    ]
    c, u = [[residual[j][k] for j in slots] for k in (0, 1)]
    packing = None
    if mapping:
        from mapping_widths import propagate
        packing = propagate(paths, sites, w, u)
    return a, w, c, u, packing


def trial_inverse(a: Matrix) -> Matrix:
    # Approximate Gauss-Jordan with partial pivoting. Only the verified
    # defect of the returned R enters the bound, never its construction.
    rows = [r + [S * (i == j) for j in range(N)] for i, r in enumerate(a)]
    for j in range(N):
        p = max(range(j, N), key=lambda i: abs(rows[i][j]))
        rows[p], rows[j] = rows[j], rows[p]
        pivot = rows[j][j]
        if not pivot:
            raise ArithmeticError("unresolved pivot")
        base = rows[j] = [S * x // pivot for x in rows[j]]
        for i in range(N):
            if i != j:
                scale = rows[i][j]
                if scale:
                    rows[i] = [x - (scale * y >> BITS) for x, y in zip(rows[i], base, strict=True)]
    return [r[N:] for r in rows]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def compare(a: Matrix, w: Matrix, c: list[int], u: list[int], packing) -> None:
    # E and b have denominator S^2. Unit scales in native SI.
    r = trial_inverse(a)
    at, wt = list(zip(*a, strict=True)), list(zip(*w, strict=True))
    e, b = [], []
    for i, row in enumerate(r):
        mag = list(map(abs, row))
        e.append([
            abs((i == j) * S**2 - dot(row, at[j])) + dot(mag, wt[j])
            for j in range(N)
        ])
        b.append(abs(dot(row, c)) + dot(mag, u))
    # A mutated first column with additional uncertainty |A[:,0]|
    # includes an all-zero column. It must fail the contraction test.
    wide = sum(e[0]) + dot(list(map(abs, r[0])), list(map(abs, at[0])))
    if wide < S**2:
        raise ArithmeticError("missed a singular member")
    print("mutated first row sum", wide / S**2)
    q = max(map(sum, e))
    print("q", q / S**2)
    if q >= S**2:
        raise ArithmeticError("contraction unresolved")
    # Outward integer ceiling for v, stored with denominator S^2.
    v = [-((-max(b) * S**2) // (S**2 - q))] * N
    for _ in range(3):
        v = [b[i] - (-dot(e[i], v) // S**2) for i in range(N)]
    if any(b[i] * S**2 + dot(e[i], v) > v[i] * S**2 for i in range(N)):
        raise ArithmeticError("failed componentwise check")
    for name, group in (("plate", v[:216]), ("gamma", v[216:217]),
                        ("existing", v[217:223]), ("birth", v[223:])):
        print("conditional" if packing is None else "mapped", name, max(group) / S**2)
    if packing is not None:
        peak = Q(max(v[:216]), S**2)
        print("packed displacement", float(peak + packing))
        print("packed velocity", float(3*peak + packing))


if __name__ == "__main__":
    # The rational rows in this fixture exceed the decimal conversion default.
    sys.set_int_max_str_digits(50000)
    mapped = sys.argv[1:2] == ["--mapping"]
    compare(*read(sys.argv[2:] if mapped else sys.argv[1:], mapped))
