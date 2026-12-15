"""Independent finite-core contour calculation for the two bare-start rows."""

from decimal import Decimal as D
from decimal import localcontext

PI = D(
    "3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067"
)


def sin(x):
    y = term = x
    for i in range(2, 180, 2):
        term *= -x * x / (i * (i + 1))
        y += term
    return y


def add(u, v):
    return tuple(x + y for x, y in zip(u, v, strict=True))


def sub(u, v):
    return tuple(x - y for x, y in zip(u, v, strict=True))


def mul(u, w):
    return tuple(x * w for x in u)


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def cross(u, v):
    x, y, z = u
    r, s, t = v
    return y * t - z * s, z * r - x * t, x * s - y * r


def segment(a, b, p):
    u = sub(b, a)
    r = sub(p, a)
    center = dot(r, u) / dot(u, u)
    d = sub(r, mul(u, center))
    c2 = dot(d, d) + D(1) / 64

    def F(s):
        return s / (c2 * (c2 + dot(u, u) * s * s).sqrt())

    return mul(cross(u, r), (F(1 - center) - F(-center)) / (4 * PI))


def shift(p, i, t):
    return add(p, (D(0), D(0), t / 4 if i == 0 else D(0)))


def ring(i, p, t):
    q = [shift(x, i, t) for x in CORNERS[i]]
    out = (D(0),) * 3
    for a, b in zip(q, q[1:] + q[:1], strict=True):
        out = add(out, segment(a, b, p))
    return out


def normal(i):
    u = cross(*FRAMES[i])
    return mul(u, 1 / dot(u, u).sqrt())


def flow(i, p, t):
    return D(1), D(0), (sin(p[1] - t) - (1 if i == 0 else 0)) / 4


def matrix(i, t):
    p = shift(QUERIES[i], i, t)
    return tuple(dot(normal(i), ring(j, p, t)) for j in range(2))


def residual(i, t):
    p = shift(QUERIES[i], i, t)
    return dot(GAMMA, matrix(i, t)) + dot(normal(i), flow(i, p, t))


def endpoint(i, s):
    a, b = CORNERS[i][3], CORNERS[i][2]
    return add(a, mul(sub(b, a), s))


def slip(i, s):
    p = endpoint(i, s)
    u = flow(i, p, D(0))
    for j in range(2):
        u = add(u, mul(ring(j, p, D(0)), GAMMA[j]))
    return u


def kernel(j, r, ds):
    square = dot(r, r) + D(1) / 64
    return dot(normal(j), cross(ds, r)) / (square * square.sqrt())


def integrand(i, s, h):
    # Displace the trailing edge by its slip. Differentiate the line integral
    # of the outer rim with its own tangent, including variation in slip.
    p = endpoint(i, s)
    u = slip(i, s)
    du = mul(sub(slip(i, s + h), slip(i, s - h)), 1 / (2 * h))
    tangent = sub(CORNERS[i][2], CORNERS[i][3])

    def arc(j, t):
        return kernel(j, sub(QUERIES[j], add(p, mul(u, t))), add(tangent, mul(du, t)))

    return tuple((arc(j, -h) - arc(j, h)) / (2 * h) for j in range(2))


def integral(i, n, h):
    # Closing the strip adds the line integral on the two short end pieces.
    def connector(j):
        return sum(
            sign * kernel(j, sub(QUERIES[j], endpoint(i, s)), slip(i, s))
            for sign, s in [(1, D(1)), (-1, D(0))]
        )

    ends = tuple(connector(j) for j in range(2))
    r = []
    # Romberg extrapolation on equally spaced nodes is independent of the
    # Gauss quadrature and the continuum bound in the C++ implementation.
    for k in range(n + 1):
        m = 2**k
        if k == 0:
            v = mul(add(integrand(i, D(0), h), integrand(i, D(1), h)), D(".5"))
        else:
            v = mul(r[0], D(".5"))
            for t in range(1, m, 2):
                v = add(v, mul(integrand(i, D(t) / m, h), D(1) / m))
        z = [v]
        for level in range(k):
            z.append(add(z[level], mul(sub(z[level], r[level]), D(1) / (4 ** (level + 1) - 1))))
        r = z
    return mul(add(ends, r[-1]), GAMMA[i] / (4 * PI))


def evaluate(digits, levels, step):
    with localcontext() as ctx:
        ctx.prec = digits
        h = D(step)
        values = {}
        for i, face in enumerate((8, 17)):
            for j, coefficient in enumerate(matrix(i, D(0))):
                values[f"A{face}_{(8, 17)[j]}"] = coefficient
            values[f"d{face}"] = (residual(i, h) - residual(i, -h)) / (2 * h)
            values[f"motion{face}"] = dot(GAMMA, sub(matrix(i, h), matrix(i, -h))) / (2 * h)
            values[f"field{face}"] = values[f"d{face}"] - values[f"motion{face}"]
        values["acceleration8"] = -normal(0)[2] * D("0.0762939453125")
        left = integral(1, levels, h)
        right = integral(0, levels, h)
        for j, face in enumerate((8, 17)):
            values[f"edge3_{face}"] = left[j]
            values[f"edge8_{face}"] = right[j]
            values[f"birth{face}"] = left[j] + right[j]
        return values


def dyadic(numerator, exponent):
    with localcontext() as ctx:
        ctx.prec = 160
        return D(numerator) / (1 << exponent)


# Inputs from the right-hand limit at t=0. No C++ output for A, d or the
# nascent wake integral is used. Gamma is held fixed in these partials.
# See tests/coupling/case_pg_support_motion_test.cpp, verify_mixed_wake_trial.
# The PG trailing vertex 105 retains y=-3-2**(-51), not the nominal -3.
# Faces 8 and 17, ordered as in the original nonpenetration operator.
CORNERS = (
    (
        (dyadic(15, 2), D(-1), D(5)),
        (dyadic(15, 2), D(0), dyadic(81, 4)),
        (dyadic(9, 1), D(0), dyadic(81, 4)),
        (dyadic(9, 1), D(-1), D(5)),
    ),
    (
        (dyadic(15, 2), D(-4), dyadic(79, 4)),
        (dyadic(15, 2), D(-3), D(5)),
        (dyadic(9, 1), dyadic(-6755399441055745, 51), D(5)),
        (dyadic(9, 1), D(-4), dyadic(79, 4)),
    ),
)
QUERIES = ((D("4.125"), D("-0.25"), D("5.046875")), (dyadic(17, 2), dyadic(-7, 1), dyadic(159, 5)))
FRAMES = (
    ((D(1), D(0), D(0)), (D(0), D(1), D("0.0625"))),
    (
        (
            dyadic(2251799813685247, 51),
            dyadic(-1580035399353297, 106),
            dyadic(-5676344102570365, 103),
        ),
        (dyadic(-5660842584682855, 106), D(1), dyadic(2251799813685253, 55)),
    ),
)
GAMMA = (
    dyadic(-96961341170357624254424504703329, 108),
    dyadic(1818289179628927165680955493954847, 114),
)

if __name__ == "__main__":
    small = evaluate(74, 11, "1e-19")
    large = evaluate(92, 12, "1e-24")
    for name, x in large.items():
        change = abs(small[name] - x)
        if change > D("1e-24"):
            raise ArithmeticError((name, change))
        print(f"{name} {x:.25f} {change:.2e}")
