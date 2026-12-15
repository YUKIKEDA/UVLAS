"""Independent planar endpoint balance by direct material integration."""

from dataclasses import dataclass
from decimal import Decimal as D
from decimal import getcontext
from math import cos, pi
from sys import argv

getcontext().prec = 56
L, H = D("0.5"), D(1) / 512
rho = D("0.046")
inertia = rho * D("0.1") ** 2 / 12
axial, shear, bend = (
    D(20000),
    D("0.01666666666666666666666666666666667") * 10**6 / D("2.6"),
    D(200) / 12,
)


@dataclass(frozen=True)
class Pair:
    x: D = D(0)
    y: D = D(0)

    def __mul__(self, z):
        if isinstance(z, Pair):
            return Pair(self.x * z.x - self.y * z.y, self.x * z.y + self.y * z.x)
        return Pair(self.x * z, self.y * z)

    def __add__(self, z):
        return Pair(self.x + z.x, self.y + z.y)

    def __sub__(self, z):
        return Pair(self.x - z.x, self.y - z.y)

    def dot(self, z):
        return self.x * z.x + self.y * z.y

    def inverse(self):
        return Pair(self.x, -self.y) * (1 / self.dot(self))


ex, ey = Pair(D(1)), Pair(D(0), D(1))


def gauss(order):
    """Legendre rule on [0,1]; binary64 only seeds the root iterations."""
    for j in range(order):
        x = D(cos(pi * (j + 0.75) / (order + 0.5)))
        for _ in range(9):
            p, q = x, D(1)
            for k in range(2, order + 1):
                p, q = ((2 * k - 1) * x * p - (k - 1) * q) / k, p
            derivative = order * (q - x * p) / (1 - x * x)
            x -= p / derivative
        yield (1 + x) / 2, 1 / ((1 - x * x) * derivative**2)


def arc(angle, t):
    """Integral of exp(i*angle*s) and its first two angular derivatives."""
    integral, first, second = Pair(), Pair(), Pair()
    term = ex * t
    for n in range(30):
        integral += term * (D(1) / (n + 1))
        first += ey * term * (t / (n + 2))
        second -= term * (t**2 / (n + 3))
        term = term * ey * (angle * t / (n + 1))
    return integral, first, second


def cycle(angle):
    term, result = ex, ex
    for n in range(1, 31):
        term = term * ey * (angle / n)
        result += term
    return result


def rows(q, v, a, rule, particles, rigid):
    result = [D(0)] * 9
    for first in (0, 3):
        # In the plane one relative angle determines the entire centreline.
        def delta(x, first=first):
            return Pair(x[first + 3] - x[first], x[first + 4] - x[first + 1])

        chord = ex * L + delta(q)
        left, right = q[first + 2], q[first + 5]
        angle = right - left
        assert abs(angle) < D("0.2") and abs(left) < D("0.2")
        speed = v[first + 5] - v[first + 2]
        alpha = a[first + 5] - a[first + 2]
        total, tangent, curvature = arc(angle, D(1))
        inv = total.inverse()
        body = cycle(-left) * inv * (1 / L)
        strain = body * chord
        stress = Pair(axial * (strain.x - 1), shear * strain.y)
        twist = inv * tangent * strain
        virtual = [body * -1, body * ey * -1, twist - ey * strain, body, body * ey, twist * -1]
        local = [L * stress.dot(column) for column in virtual]
        local[2] -= bend * angle / L
        local[5] += bend * angle / L
        for t, weight, particle in rule:
            part, d1, d2 = arc(angle, t)
            f = part * inv
            g = (d1 - f * tangent) * inv
            k = (d2 - f * curvature - g * tangent * 2) * inv
            acceleration = (
                Pair(a[first], a[first + 1])
                + f * delta(a)
                + g * delta(v) * (2 * speed)
                + (g * alpha + k * speed**2) * chord
            )
            derivatives = [ex - f, ey * (ex - f), g * chord * -1, f, ey * f, g * chord]
            if particles or rigid:
                acceleration -= ey * D("2")
            mass = weight if particle else rho * L * weight
            for j, column in enumerate(derivatives):
                local[j] += mass * acceleration.dot(column)
            if particle:
                continue
            spin = inertia * L * weight * (a[first + 2] + t * alpha)
            local[2] += spin * (1 - t)
            local[5] += spin * t
        for j, value in enumerate(local):
            result[first + j] += value
    if rigid:
        # Centre of mass moves on a circle about the moving endpoint.
        lever = cycle(q[8]) * D("0.1")
        tangent = lever * ey
        centre = Pair(a[6], a[7]) + tangent * a[8] - lever * v[8]**2
        force = (centre - ey * D("2")) * D("0.01")
        result[6] += force.x
        result[7] += force.y
        result[8] += tangent.dot(force) + D("0.0002") * a[8]
    else:
        result[7] -= 6
    return result


def solve(evaluate):
    x = [D(0)] * 9
    for _ in range(12):
        force = evaluate(x)
        if max(map(abs, force[3:])) < D("1e-42"):
            return x, force[:3]
        system = [[] for _ in range(6)]
        for j in range(3, 9):
            changes = []
            eps = D("1e-18")
            for sign in (1, -1):
                trial = x.copy()
                trial[j] += sign * eps
                changes.append(evaluate(trial))
            for i, line in enumerate(system):
                line.append((changes[0][3 + i] - changes[1][3 + i]) / (2 * eps))
        for i, line in enumerate(system):
            line.append(-force[3 + i])
        for i, line in enumerate(system):
            system[i] = [y / line[i] for y in line]
            for j, other in enumerate(system):
                if i != j:
                    system[j] = [u - other[i] * v for u, v in zip(other, system[i], strict=True)]
        for i, line in enumerate(system):
            x[3 + i] += line[-1]
    raise ArithmeticError("planar residual did not converge")


def endpoint(order, particles=False, rigid=False, restart=False):
    rule = [(t, w, False) for t, w in gauss(order)]
    if particles:
        rule.append((D("0.25"), D("0.01"), True))
    zero = [D(0)] * 9
    initial, support = solve(lambda a: rows(zero, zero, a, rule, particles, rigid))

    def speed(q):
        return [3 * x / (2 * H) for x in q]

    def dynamic(q):
        v = speed(q)
        a = [3 * x / (2 * H) - y / 2 for x, y in zip(v, initial, strict=True)]
        return rows(q, v, a, rule, particles, rigid)

    q, _ = solve(dynamic)
    v = speed(q)
    a, reaction = solve(lambda values: rows(q, v, values, rule, particles, rigid))
    result = (initial[3:] + support if rigid else []) + q[3:] + v[3:] + a[3:] + reaction
    if restart:
        # BDF2 with zero initial displacement and velocity.
        def bdf2(x, old):
            return [(3 * u - 4 * w) / (2 * H) for u, w in zip(x, old, strict=True)]

        def second(x):
            rate = bdf2(x, q)
            return rows(x, rate, bdf2(rate, v), rule, particles, rigid)

        q2, _ = solve(second)
        v2 = bdf2(q2, q)
        a2, support2 = solve(lambda y: rows(q2, v2, y, rule, particles, rigid))
        result += q2[3:] + v2[3:] + a2[3:] + support2

        # New interval at half the step. Restart from physical acceleration.
        def first(x, old, derivative):
            return [3 * (u - w) / H - d / 2 for u, w, d in zip(x, old, derivative, strict=True)]

        def third(x):
            rate = first(x, q2, v2)
            return rows(x, rate, first(rate, v2, a2), rule, particles, rigid)

        q3, _ = solve(third)
        v3 = first(q3, q2, v2)
        a3, support3 = solve(lambda y: rows(q3, v3, y, rule, particles, rigid))
        result += q3[3:] + v3[3:] + a3[3:] + support3
    return result


if __name__ == "__main__":
    if argv[1:] not in ([], ["--particles"], ["--tip-body"], ["--tip-restart"]):
        raise SystemExit("expected [--particles | --tip-body | --tip-restart]")
    restart = argv[1:] == ["--tip-restart"]
    options = (argv[1:] == ["--particles"], restart or argv[1:] == ["--tip-body"], restart)
    base, refined = endpoint(8, *options), endpoint(12, *options)
    assert max(abs(x - y) for x, y in zip(base, refined, strict=True)) < D("1e-35")
    for value in refined:
        print("0" if value == 0 else f"{value:.32g}")
