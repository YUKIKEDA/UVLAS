#include "aero/p1_interval.hpp"

#include <algorithm>
#include <cmath>
#include <new>

namespace uvlas::aero::detail {
namespace {
using namespace p1;
using numeric::Code;
struct Jet {
    Interval value{};
    std::array<Interval, 13> d{};
    Jet() = default;
    explicit Jet(Interval v) : value(v) {}
    Jet(Interval v, std::size_t column, Interval seed) : value(v) {
        d[column] = seed;
    }
};
template <class Rule>
Jet differentiated(Interval value, Rule rule) {
    Jet result(value);
    for (std::size_t i = 0; i < result.d.size(); ++i)
        result.d[i] = rule(i);
    return result;
}
Jet operator+(const Jet& a, const Jet& b) {
    return differentiated(a.value + b.value, [&](auto i) { return a.d[i] + b.d[i]; });
}
Jet operator-(const Jet& a, const Jet& b) {
    return differentiated(a.value - b.value, [&](auto i) { return a.d[i] - b.d[i]; });
}
Jet operator*(const Jet& a, const Jet& b) {
    return differentiated(a.value * b.value,
                          [&](auto i) { return a.d[i] * b.value + b.d[i] * a.value; });
}
Jet operator/(const Jet& a, const Jet& b) {
    auto q = a.value / b.value;
    return differentiated(q, [&](auto i) { return (a.d[i] - q * b.d[i]) / b.value; });
}
Jet root(const Jet& a, std::stop_token stop) {
    auto r = square_root(a.value, stop);
    auto twice = Interval(2) * r;
    return differentiated(r, [&](auto i) { return a.d[i] / twice; });
}
Jet logarithm(const Jet& a, const Interval& ln2, std::stop_token stop) {
    const auto base = Interval(1) + a.value;
    return differentiated(log_one_plus(a.value, ln2, stop), [&](auto i) { return a.d[i] / base; });
}
Jet azimuth(const Jet& y, const Jet& x, const Interval& circle, std::stop_token stop) {
    const auto denom = x.value * x.value + y.value * y.value;
    return differentiated(angle(y.value, x.value, circle, stop),
                          [&](auto i) { return (x.value * y.d[i] - y.value * x.d[i]) / denom; });
}
template <class T>
using Vector = std::array<T, 3>;
template <class T>
Vector<T> operator-(const Vector<T>& a, const Vector<T>& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
template <class T>
Vector<T> cross(const Vector<T>& a, const Vector<T>& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
template <class T>
T dot(const Vector<T>& a, const Vector<T>& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
using V = Vector<Jet>;
using Triangle = Vector<V>;
V operator+(const V& a, const V& b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
V operator*(const V& a, const Jet& b) {
    return {a[0] * b, a[1] * b, a[2] * b};
}
V operator/(const V& a, const Jet& b) {
    return {a[0] / b, a[1] / b, a[2] / b};
}
Integer checked(numeric::WordPair v) {
    if (!std::isfinite(v.hi) || !std::isfinite(v.lo))
        throw Code::Nonfinite;
    return exact(v);
}
using Raw = Vector<Integer>;
Raw coordinates(const Position& p) {
    return {checked(p[0]), checked(p[1]), checked(p[2])};
}
struct Geometry {
    Triangle x, r;
    Vector<Jet> distance;
    Vector<bool> outside;
    Jet core2;
    Interval ell, seed;
};
Geometry prepare(const NearTriangle& input, std::stop_token stop) {
    const Integer radius = checked(input.radius);
    if (radius <= 0)
        throw Code::InvalidInput;
    const auto q = coordinates(input.query);
    Vector<Raw> raw;
    for (std::size_t i = 0; i < 3; ++i)
        raw[i] = coordinates(input.vertices[i]);
    if (cross(raw[1] - raw[0], raw[2] - raw[0]) == Raw{})
        throw Code::GeometryInvalid;
    Geometry g;
    Integer length2 = 0;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto edge = raw[(i + 1) % 3] - raw[i];
        const Integer d = dot(edge, edge), p = dot(q - raw[i], edge);
        length2 = std::max(length2, d);
        g.outside[i] = p < 0 || p > d;
    }
    const int scale = static_cast<int>(boost::multiprecision::msb(length2) / 2) - 2148;
    g.ell = square_root(from_grid(length2, -4296), stop);
    g.seed = from_grid(Integer(1), -scale);
    const Jet core(from_grid(radius, -2148 - scale), 12, g.seed);
    g.core2 = core * core;
    V point;
    for (std::size_t j = 0; j < 3; ++j)
        point[j] = Jet(from_grid(q[j] - raw[0][j], -2148 - scale), j, g.seed);
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j)
            g.x[i][j] = Jet(from_grid(raw[i][j] - raw[0][j], -2148 - scale), 3 + 3 * i + j, g.seed);
        g.r[i] = point - g.x[i];
        g.distance[i] = root(dot(g.r[i], g.r[i]) + g.core2, stop);
    }
    return g;
}
struct Integral {
    Triangle boundary;
    V sheet;
};
void edge_term(Integral& sum, const Geometry& g, const V& normal, std::size_t i,
               const Interval& ln2, std::stop_token stop) {
    const auto j = (i + 1) % 3;
    const V edge = g.x[j] - g.x[i];
    const Jet length = root(dot(edge, edge), stop);
    const V t = edge / length;
    const auto& a = g.distance[i];
    const auto& b = g.distance[j];
    const Jet s = dot(g.r[i], t), z = s - length;
    const auto perpendicular = g.r[i] - t * s;
    const Jet k2 = dot(perpendicular, perpendicular) + g.core2;
    const Jet i0 =
        g.outside[i] ? length * (s + z) / (a * b * (s * b + z * a)) : (s / a - z / b) / k2;
    const V line = cross(t, perpendicular) * (i0 / (a + b));
    // The circulation contour traverses the positive boundary in reverse.
    sum.boundary[i] = sum.boundary[i] - line * b;
    sum.boundary[j] = sum.boundary[j] - line * a;
    // Use the differentiable identity for the jet, and a rationalized
    // gap for its value. No derivative of abs(s) is taken at an endpoint.
    Jet gap = a + b - length;
    const auto as = absolute(s.value), az = absolute(z.value);
    const auto excess = g.outside[i] ? as + az - length.value : Interval();
    gap.value = excess + k2.value / (a.value + as) + k2.value / (b.value + az);
    if (gap.value.low.m <= 0)
        throw Code::PrecisionUnresolved;
    const Jet line_integral = logarithm((length + length) / gap, ln2, stop);
    sum.sheet = sum.sheet + cross(t, normal) * line_integral;
}
Triangle evaluate(const Geometry& g, const Interval& circle, std::stop_token stop) {
    const auto area = cross(g.x[1] - g.x[0], g.x[2] - g.x[0]);
    const auto J = root(dot(area, area), stop);
    const V n = area / J;
    const auto d = dot(g.r[0], n);
    const auto h = root(d * d + g.core2, stop);
    Jet delta = g.distance[0] * g.distance[1] * g.distance[2];
    Integral sum;
    const auto ln2 = ln_two(stop);
    for (std::size_t i = 0; i < 3; ++i) {
        edge_term(sum, g, n, i, ln2, stop);
        delta = delta + (dot(g.r[i], g.r[(i + 1) % 3]) + g.core2) * g.distance[(i + 2) % 3];
    }
    const Jet half = azimuth(h * J, delta, circle, stop);
    const auto integral = sum.sheet + n * (d / h * (half + half));
    Triangle result;
    for (std::size_t i = 0; i < 3; ++i) {
        // n cross grad(beta_i) is the reversed opposite edge divided by J.
        const auto opposite = g.x[(i + 2) % 3] - g.x[(i + 1) % 3];
        result[i] = (sum.boundary[i] - cross(opposite / J, integral)) *
                    Jet(g.seed / (Interval(4) * circle));
    }
    return result;
}
} // namespace
numeric::Result<NearResult> finite_core_near(const NearTriangle& t, P1Accuracy a,
                                             std::stop_token stop) noexcept {
    try {
        check(stop);
        if (a.precision != P1Precision::Binary64 && a.precision != P1Precision::TwoWord)
            throw Code::PrecisionUnsupported;
        if (!(std::isfinite(a.basis_width) && a.basis_width >= 0 &&
              std::isfinite(a.derivative_width) && a.derivative_width >= 0))
            throw Code::InvalidInput;
        const auto g = prepare(t, stop);
        const auto jets = evaluate(g, pi(stop), stop);
        NearResult result{t, a, {}, {}};
        const auto square = g.ell * g.ell;
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j) {
                check(stop);
                const Jet& u = jets[i][j];
                result.basis[i][j] = enclose(u.value, g.ell, a.precision, a.basis_width);
                for (std::size_t k = 0; k < u.d.size(); ++k)
                    result.jacobian[i][j][k] =
                        enclose(u.d[k], square, a.precision, a.derivative_width);
            }
        return result;
    } catch (Code reason) {
        return std::unexpected(numeric::Failure(reason, "finite-core P1"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure(Code::ResourceExceeded, "finite-core P1"));
    } catch (...) {
        return std::unexpected(
            numeric::Failure(Code::PrecisionUnresolved, "finite-core P1 arithmetic"));
    }
}
} // namespace uvlas::aero::detail
