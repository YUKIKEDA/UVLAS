"""PG packing sensitivity for the loaded one- and two-panel G4 fixtures."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

# Bind the comparison to the exact columns, sites and mixed residual.
COLUMNS = "08966c5d7b3ccbb84e58c5e35b9961b84e40bcacb347b397a829348d9e336a92"
GEOMETRY = "576c8ef4159c2e47a54c90aebc2072516fea2360309b34b715cf8800e1bafc78"
S = 1 << 192


CASE_COLUMNS = "826c498de7ff7be6ea1e801e23c90c12cd787dedd4a53e4a75c253c345d267c6"
CASE_GEOMETRY = "b10eb4b5d8146e1906596db0cd6d482e4ce9267f386a5beecd215b7d546183fa"


def fixture(paths, panels):
    data = defaultdict(list)
    matrix, geometry = sha256(), sha256()
    for path in paths:
        with Path(path).open("rb") as stream:
            for line in stream:
                if line.startswith((b"column ", b"entry ", b"site ", b"residual ")):
                    matrix.update(line)
                elif line.startswith(b"map "):
                    geometry.update(line)
                    _, field, *values = line.decode().split()
                    kind = int if field in ("triangle", "edge") else Q
                    data[field].append(list(map(kind, values)))
    expected = (COLUMNS, GEOMETRY) if panels == 1 else (CASE_COLUMNS, CASE_GEOMETRY)
    if (matrix.hexdigest(), geometry.hexdigest()) != expected:
        raise ValueError("inconsistent G4 inputs or order")
    return data


def up(x):
    return Q(-(-x * S // 1), S)


def magnitude(v):
    return up(sum(map(abs, v), Q()))


def minus(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def cross(a, b):
    return [a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3)]


@dataclass(frozen=True)
class Bounds:
    # Euclidean upper bounds along the entire packing segment:
    # value, physical derivative, packing derivative, mixed derivative.
    a: Q = Q()
    h: Q = Q()
    d: Q = Q()
    m: Q = Q()

    def __add__(self, y):
        return Bounds(self.a + y.a, self.h + y.h, self.d + y.d, self.m + y.m)

    def __mul__(self, y):
        x = self
        return Bounds(
            x.a * y.a,
            x.h * y.a + x.a * y.h,
            x.d * y.a + x.a * y.d,
            x.m * y.a + x.h * y.d + x.d * y.h + x.a * y.m,
        )

    def compose(self, value, first, second):
        return Bounds(
            value,
            first * self.h,
            first * self.d,
            first * self.m + second * self.h * self.d,
        )


def verify_geometry(points, stations, triangles, base):
    # All targets are vertices, midpoints or free stations.
    # Their distances to any wake facet vertex remain below 4 times its
    # longest edge. No far-field quadrature switch on this path.
    radius = max(magnitude(v[:3]) for v in base)
    all_sites = [*points.values(), *(s[:3] for s in stations)]
    diameter = (
        max(magnitude(minus(p, q)) for p in all_sites for q in all_sites) + 2 * radius
    )
    for bound, a, b, c in triangles:
        u, v = minus(points[b], points[a]), minus(points[c], points[a])
        length = max(map(abs, u + v + minus(u, v))) - 2 * radius
        area = max(map(abs, cross(u, v))) - 2 * radius * (
            magnitude(u) + magnitude(v) + 2 * radius
        )
        # Bound facets use constant contour kernels at all distances.
        if area <= 0 or (not bound and diameter >= 4 * length):
            raise ArithmeticError("degenerate triangle or unverified near branch")
    print("diameter upper", float(diameter))


def column(data, base, errors, j):
    points = {i: v for i, *v in data["point"]}
    panels = len(data["station"])
    count = len(data["material"])
    first = 216 + panels
    radius, step, density = data["physics"][0]
    rate = 3 / (2 * step)
    gamma = max(abs(g[0]) for g in data["gamma"])
    dg = max(abs(g[1]) for g in data["gamma"])
    shape = data["shape"]
    if j == first + 3 * count:
        # The history perturbation acts only on a surviving previous
        # position. The parent field derivative is exactly zero.
        free = [magnitude(v) for v in data["free"]]
        direction = [
            up(sum(abs(row[k]) * z for row, z in zip(shape, free, strict=True)))
            for k in range(count + 3 * panels)
        ]
        wake = [magnitude(v[1:]) for v in data["material"]]
    else:
        dg = Q(216 <= j < first)
        direction = (
            list(map(abs, shape[j // 3])) if j < 216 else [Q()] * (count + 3 * panels)
        )
        wake = [Q(j >= first and (j - first) // 3 == i) for i in range(count)]
    strength = Bounds(abs(gamma), abs(dg))
    wind = Bounds(magnitude(data["wind"][0]))

    def mapped(i, field, value, h):
        d = magnitude(base[i][field : field + 3])
        m = magnitude(errors[i][field : field + 3])
        return Bounds(magnitude(value) + d, up(h) + m, d, m)

    x = {i: mapped(i, 0, points[i], direction[i]) for i in range(count)}
    speed = [mapped(i, 3, [], rate * direction[i]) for i in range(count)]
    for (i, *_), h in zip(data["material"], wake, strict=True):
        x[i] = Bounds(magnitude(points[i]), h)
    triangles = [
        (bound, (i, k, l), (x[i] + x[k]) * (x[i] + x[l]))
        for bound, i, k, l in data["triangle"]
    ]

    def field(target):
        velocity = Bounds()
        for _, ids, triangle in triangles:
            # Convex P1 interpolation, including the signed attached trace.
            nodes = [x[i] for i in ids]
            relative = target + Bounds(
                h=max(p.h for p in nodes),
                d=max(p.d for p in nodes),
                m=max(p.m for p in nodes),
            )
            inv = 1 / radius
            kernel = relative.compose(5 * inv**3, 33 * inv**4, 288 * inv**5)
            velocity += strength * triangle * kernel * Bounds(Q(1, 24))
        return velocity

    equations = []
    for k, station in enumerate(data["station"]):
        i = count + k
        loc, chord, span = direction[count + 3 * k : count + 3 * k + 3]
        probe = mapped(i, 0, station[:3], loc)
        a = mapped(i, 6, station[3:6], chord)
        b = mapped(i, 9, station[6:9], span)
        surface = mapped(i, 3, station[9:], rate * loc)
        area = a * b
        if max(map(abs, cross(station[3:6], station[6:9]))) - area.d < Q(1, 2):
            raise ArithmeticError("weak station normal")
        normal = area.compose(1, 2, 24)
        equations.append((normal * (wind + field(probe) + surface)).m)
    rho = Bounds(density)
    force = [Q()] * count
    # Each edge carries an oriented difference of at most two traces.
    for i, k in data["edge"]:
        midpoint = (x[i] + x[k]) * Bounds(Q(1, 2))
        relative = wind + field(midpoint) + (speed[i] + speed[k]) * Bounds(Q(1, 2))
        error = panels * (rho * strength * relative * (x[i] + x[k])).m
        for index in (i, k):
            force[index] += error / 2
    for bound, ids, triangle in triangles:
        if bound:
            # Equal base circulations at consecutive ages imply zero BDF2 rate.
            error = (rho * triangle * Bounds(h=rate * abs(dg))).m / 2
            for index in ids:
                force[index] += error / 3
    result = []
    for row in shape:
        error = sum(abs(row[i]) * force[i] for i in range(count))
        result.extend([error] * 3)
    result.extend(equations)
    for k, (i, *_) in enumerate(data["material"]):
        result.extend([field(x[i]).m * (1 if k < panels + 1 else step / 2)] * 3)
    return [int(up(v) * S) for v in result]


def controls(data, sites):
    # Physical columns and the mixed residual must receive no extra
    # width if both maps are exact.
    count = len(data["material"])
    size = count + len(data["station"])
    zero = [[Q()] * 12 for _ in range(size)]
    for j in (2, 216, 218 + len(data["station"]), len(sites)):
        if any(column(data, zero, zero, j)):
            raise ArithmeticError("nonzero width for exact input")
    # A station speed error only touches the normal equation.
    for panel in range(len(data["station"])):
        index = count + panel
        gap = max((v[size + index][5] for v in sites.values()), key=abs)
        speed = [row.copy() for row in zero]
        speed[index][5] = gap
        change = column(data, zero, speed, 2)
        observed = change.pop(216 + panel)
        if not gap or observed < abs(gap) * S or any(change):
            raise ArithmeticError("station speed error path")
    # Mixing derivative and value errors is necessary: a pure base
    # change propagates even with a perfectly mapped increment.
    base = sites[2][:size]
    if not all(column(data, base, zero, 216)[216:]):
        raise ArithmeticError("lost geometry dependence")
    # Reject a path that could cross to the far rule.
    outside = data["station"][0].copy()
    outside[0] += 10
    try:
        verify_geometry(
            {i: v for i, *v in data["point"]}, [outside], data["triangle"], base
        )
    except ArithmeticError:
        pass
    else:
        raise ArithmeticError("unverified branch accepted")
    print("mapping controls passed")


def propagate(paths, sites, widths, residual):
    panels = (len(sites) - 222) // 7
    data = fixture(paths, panels)
    if panels == 1:
        data["physics"] = [[Q(3, 4), Q(1, 2), Q(5, 4)]]
    size = len(data["material"]) + panels
    first = 216 + panels
    birth = first + 3 * (1 + panels)
    n = len(sites)
    base = sites[0][:size]
    verify_geometry(
        {i: v for i, *v in data["point"]}, data["station"], data["triangle"], base
    )
    controls(data, sites)
    maximum = [0] * n
    for j in range(n):
        delta = column(data, base, sites[j][size:], j)
        for i in range(n):
            maximum[i] = max(maximum[i], delta[i])
            widths[i][j] += delta[i]
    mixed = column(data, base, data["gap"], n)
    for i in range(n):
        residual[i] += mixed[i]
    for name, values in (("column", maximum), ("residual", mixed)):
        print(
            "added",
            name,
            *(
                max(block) / S
                for block in (
                    values[:216],
                    values[216:first],
                    values[first:birth],
                    values[birth:],
                )
            ),
        )
    return 3 / (2 * data["physics"][0][1]), data["gamma"][0][2]
