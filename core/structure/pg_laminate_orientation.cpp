#include "structure/pg_laminate_orientation.hpp"

#include <algorithm>
#include <cstdlib>
#include <deque>
#include <utility>

namespace uvlas::structure::shell::detail {
namespace {
using Q = Rational;
using Z = boost::multiprecision::cpp_int;
using numeric::Code;
using numeric::Failure;
struct Work {
    OrientationLimits budget;
    const std::stop_token& stop;
    void visit() {
        if (stop.stop_requested())
            throw Failure(Code::Cancelled, "pg.orientation");
        if (!budget.visits)
            throw Failure(Code::ResourceExceeded, "pg.orientation.visits");
        --budget.visits;
    }
    void check(const Q& x) {
        visit();
        if (boost::multiprecision::msb(denominator(x)) >= budget.integer_bits ||
            (x != 0 && boost::multiprecision::msb(abs(numerator(x))) >= budget.integer_bits))
            throw Failure(Code::ResourceExceeded, "pg.orientation.width");
    }
    // Logical records plus both rounded integers per rational. Transient
    // arithmetic and allocator metadata are outside the storage quota.
    void storage(std::uint64_t count, std::uint64_t fixed, std::uint64_t rationals) {
        visit();
        const auto words = budget.integer_bits / 64 + (budget.integer_bits % 64 != 0 ? 1U : 0U);
        if (!words || !count || fixed > budget.bytes / count ||
            words > (budget.bytes / count - fixed) / (64 * rationals))
            throw Failure(Code::ResourceExceeded, "pg.orientation.storage");
        budget.bytes -= count * (fixed + words * 64 * rationals);
    }
};
Q exact(const Scalar& x, Work& work) {
    if (!boost::multiprecision::isfinite(x))
        throw Failure(Code::Nonfinite, "pg.orientation.position");
    int power = 0;
    if (x != 0)
        (void)frexp(x, &power);
    const auto magnitude = static_cast<std::uint64_t>(std::abs(static_cast<std::int64_t>(power)));
    if (magnitude > work.budget.integer_bits)
        throw Failure(Code::ResourceExceeded, "pg.orientation.exponent");
    const Q v(x);
    work.check(v);
    return v;
}
// Contract B(Tq) before interval evaluation. Otherwise cancellation between
// dense transformed columns destroys the enclosure even in rigid motion.
std::vector<PgTriple> coefficients(const PgTransform& transform, std::span<const Vec> x,
                                   Work& work) {
    const auto& b = transform.basis();
    work.storage(x.size(), sizeof(PgTriple), 3);
    work.storage(b.rows.size(), sizeof(PgTriple), 3);
    std::vector<PgTriple> raw(x.size()), result(b.rows.size());
    const Z denominator = Z(1) << transform.bits();
    for (std::size_t j = 0; j < x.size(); ++j) {
        const PgTriple q{exact(x[j][0], work), exact(x[j][1], work), exact(x[j][2], work)};
        for (std::size_t i = 0; i <= j; ++i) {
            work.visit();
            const auto& unit = transform.units()[j * (j + 1) / 2 + i];
            if (unit == 0)
                continue;
            const Q w(Z(unit), denominator);
            work.check(w);
            for (unsigned k = 0; k < 3; ++k) {
                raw[i][k] += w * q[k];
                work.check(raw[i][k]);
            }
        }
    }
    for (std::size_t j = 0; j < x.size(); ++j)
        for (const auto& term : b.basis[j]) {
            work.check(term.weight);
            auto& out = result.at(term.column);
            for (unsigned k = 0; k < 3; ++k) {
                out[k] += term.weight * raw[j][k];
                work.check(out[k]);
            }
        }
    return result;
}
struct I {
    Q lo, hi;
    void check(Work& w) const {
        w.check(lo);
        w.check(hi);
    }
};
I operator+(const I& x, const I& y) {
    return {x.lo + y.lo, x.hi + y.hi};
}
I operator-(const I& x, const I& y) {
    return {x.lo - y.hi, x.hi - y.lo};
}
I operator*(const I& x, const I& y) {
    const std::array<Q, 4> p{x.lo * y.lo, x.lo * y.hi, x.hi * y.lo, x.hi * y.hi};
    const auto [a, b] = std::ranges::minmax(p);
    return {a, b};
}
I operator*(const Q& x, const I& y) {
    if (x < 0)
        return {x * y.hi, x * y.lo};
    return {x * y.lo, x * y.hi};
}
I power(const I& x, unsigned n) {
    if (n == 0)
        return {1, 1};
    I out = x;
    for (unsigned i = 1; i < n; ++i)
        out = out * x;
    return out;
}
struct Jet {
    I value, ds, dt;
    void check(Work& w) const {
        value.check(w);
        ds.check(w);
        dt.check(w);
    }
};
Jet operator+(const Jet& x, const Jet& y) {
    return {x.value + y.value, x.ds + y.ds, x.dt + y.dt};
}
Jet operator*(const I& a, const Jet& x) {
    return {a * x.value, a * x.ds, a * x.dt};
}
Jet operator*(const Jet& x, const Jet& y) {
    return {x.value * y.value, x.ds * y.value + x.value * y.ds, x.dt * y.value + x.value * y.dt};
}
Jet monomial(const I& s, const I& t, unsigned i, unsigned j, unsigned scale) {
    const auto a = power(s, i), b = power(t, j);
    return {a * b, i == 0 ? I{} : Q(scale * i) * (power(s, i - 1) * b),
            j == 0 ? I{} : Q(scale * j) * (a * power(t, j - 1))};
}
Jet metric(const PgGraph& graph, const I& s, const I& t, Work& w) {
    Jet x{}, y{};
    for (const auto& [k, c] : graph.height) {
        const auto [i, j] = k;
        if (i > 0) {
            const Q a = c * i / graph.width;
            const auto u = monomial(s, t, i - 1, j, 1);
            x = x + I{a, a} * u;
            const Q b = -a * graph.sweep;
            y = y + I{b, b} * u;
        }
        if (j > 0) {
            const Q a = c * j;
            y = y + I{a, a} * monomial(s, t, i, j - 1, 1);
        }
        x.check(w);
        y.check(w);
    }
    auto g = Jet{{1, 1}, {}, {}} + x * x + y * y;
    if (g.value.lo < 1)
        g.value.lo = 1;
    g.check(w);
    return g;
}
// Positive outward bounds of g^(-3/2), with a fixed binary grid. Its
// width may prevent a sign proof, never change the sign of a certificate.
I inverse_root(const I& cube, Work& work) {
    constexpr unsigned bits = 192;
    const Z d = Z(1) << bits;
    const auto floor_root = [&](const Q& x) -> Z {
        return boost::multiprecision::sqrt(Z((denominator(x) << (2 * bits)) / numerator(x)));
    };
    const Z a = floor_root(cube.hi), b = floor_root(cube.lo);
    I value{Q(a, d), Q(b, d)};
    if (value.hi * value.hi * cube.lo < 1)
        value.hi += Q(1, d);
    value.check(work);
    return value;
}
struct Prism {
    std::array<PgPoint, 3> vertices;
    PgTriple height;
    Q lower, upper;
    unsigned phase{};
};
I determinant(const PgRankData& b, std::span<const PgTriple> rows, const PgVolumeTriangle& tri,
              const Prism& p, const Q& length, Work& w) {
    const auto [a, c] = std::ranges::minmax(p.vertices, {}, &PgPoint::s);
    const auto [d, e] = std::ranges::minmax(p.vertices, {}, &PgPoint::t);
    const auto [small, large] = std::ranges::minmax(p.height);
    const I s{a.s, c.s}, t{d.t, e.t};
    const auto g = metric(b.graph, s, t, w);
    const auto cube = g * g * g;
    cube.check(w);
    // tau=zeta*H/(2 L g^(3/2)) is strictly increasing with depth.
    // At fixed tau, x=R+tau*P+tau^2*g^3*C/2. The triangular coordinate
    // change removes thickness derivatives without dropping taper terms.
    const I tau = I{p.lower, p.upper} * I{small / (2 * length), large / (2 * length)} *
                  inverse_root(cube.value, w);
    tau.check(w);
    const unsigned scale = 4 * b.graph.n;
    const Q u0 = 2 * tri.cell_s + 1, v0 = 2 * tri.cell_t + 1;
    const I u = Q(scale) * s - I{u0, u0}, v = Q(scale) * t - I{v0, v0};
    std::array<std::array<Jet, 3>, 3> fields{};
    for (std::size_t i = 0; i < rows.size(); ++i) {
        w.visit();
        const auto& row = b.rows[i];
        if (row.s != tri.cell_s || row.t != tri.cell_t)
            continue;
        const auto m = monomial(u, v, row.power.first, row.power.second, scale);
        for (unsigned k = 0; k < 3; ++k) {
            const auto& x = rows[i][k];
            if (x == 0)
                continue;
            auto& jet = fields[static_cast<unsigned>(row.field)][k];
            jet = jet + I{x, x} * m;
            jet.check(w);
        }
    }
    const auto& [r, pair, quadratic] = fields;
    std::array<std::array<I, 3>, 3> jac{};
    for (unsigned i = 0; i < 3; ++i) {
        const auto c3 = cube * quadratic[i];
        const auto x = r[i] + tau * pair[i] + (Q(1, 2) * (tau * tau)) * c3;
        x.check(w);
        jac[i] = {x.ds, x.dt, pair[i].value + tau * c3.value};
        jac[i][2].check(w);
    }
    I det{};
    for (unsigned i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        det = det + jac[i][0] * (jac[j][1] * jac[k][2] - jac[k][1] * jac[j][2]);
    }
    det.check(w);
    return det;
}
Prism bisect(Prism& p, Work& work) {
    work.storage(1, sizeof(Prism), 11);
    p.phase = (p.phase + 1) % 3;
    auto q = p;
    if (p.phase == 0) {
        p.upper = (p.lower + p.upper) / 2;
        q.lower = p.upper;
        work.check(p.upper);
        return q;
    }
    unsigned edge = 0;
    Q longest = 0;
    for (unsigned i = 0; i < 3; ++i) {
        const auto& a = p.vertices[i];
        const auto& b = p.vertices[(i + 1) % 3];
        const Q length = (a.s - b.s) * (a.s - b.s) + (a.t - b.t) * (a.t - b.t);
        work.check(length);
        if (length > longest) {
            longest = length;
            edge = i;
        }
    }
    const auto j = (edge + 1) % 3;
    auto& a = p.vertices[edge];
    auto& b = q.vertices[j];
    a = {(a.s + b.s) / 2, (a.t + b.t) / 2};
    b = a;
    p.height[edge] = (p.height[edge] + p.height[j]) / 2;
    q.height[j] = p.height[edge];
    work.check(a.s);
    work.check(a.t);
    work.check(p.height[edge]);
    return q;
}
} // namespace
void certify_orientation(const PgTransform& transform, const Rational& length,
                         const PgPartitionData& p, std::span<const Vec> state,
                         OrientationLimits limits, const std::stop_token& stop) {
    Work w{limits, stop};
    const auto rows = coefficients(transform, state, w);
    for (const auto& tri : p.volumes) {
        w.storage(1, sizeof(Prism), 11);
        std::deque<Prism> queue;
        queue.push_back({tri.vertices, tri.thickness, tri.lower, tri.upper});
        while (!queue.empty()) {
            w.visit();
            auto prism = std::move(queue.front());
            queue.pop_front();
            const auto sign = [&](const Prism& box) {
                const auto range = determinant(transform.basis(), rows, tri, box, length, w);
                if (range.hi <= 0)
                    throw Failure(Code::GeometryInvalid, "pg.orientation.det");
                return range.lo > 0;
            };
            if (sign(prism))
                continue;
            // A hull crossing zero is inconclusive. Only a nonpositive
            // upper bound on a nonempty subdomain is an inversion witness.
            for (unsigned i = 0; i < 3; ++i) {
                const auto& a = prism.vertices[i];
                const auto& h = prism.height[i];
                for (const auto* z : {&prism.lower, &prism.upper})
                    sign({{a, a, a}, {h, h, h}, *z, *z});
            }
            if (!w.budget.splits)
                throw Failure(Code::PrecisionUnresolved, "pg.orientation.split");
            --w.budget.splits;
            queue.push_back(bisect(prism, w));
            queue.push_back(std::move(prism));
        }
    }
}
} // namespace uvlas::structure::shell::detail
