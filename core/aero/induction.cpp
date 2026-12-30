#include "aero/p1_gauss.hpp"
#include "aero/p1_meter.hpp"
#include "aero/query.hpp"

#include <algorithm>
#include <cmath>
#include <new>
#include <type_traits>

namespace uvlas::aero::detail {
namespace {
using namespace p1;
using numeric::Code;
struct Jet {
    Interval value{};
    std::array<Interval, 13> d{};
    Jet() = default;
    explicit Jet(Interval v) : value(v) {
        jet_instruction();
    }
    Jet(Interval v, std::size_t column, Interval seed) : value(v) {
        jet_instruction();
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
    ScalarFrame frame;
    return differentiated(a.value + b.value, [&](auto i) { return a.d[i] + b.d[i]; });
}
Jet operator-(const Jet& a, const Jet& b) {
    ScalarFrame frame;
    return differentiated(a.value - b.value, [&](auto i) { return a.d[i] - b.d[i]; });
}
Jet operator*(const Jet& a, const Jet& b) {
    ScalarFrame frame;
    return differentiated(a.value * b.value,
                          [&](auto i) { return a.d[i] * b.value + b.d[i] * a.value; });
}
Jet operator/(const Jet& a, const Jet& b) {
    ScalarFrame frame;
    auto q = a.value / b.value;
    return differentiated(q, [&](auto i) { return (a.d[i] - q * b.d[i]) / b.value; });
}
Jet root(const Jet& a, std::stop_token stop) {
    ScalarFrame frame;
    auto r = square_root(a.value, stop);
    auto twice = Interval(2) * r;
    return differentiated(r, [&](auto i) { return a.d[i] / twice; });
}
Jet logarithm(const Jet& a, const Interval& ln2, std::stop_token stop) {
    ScalarFrame frame;
    const auto base = Interval(1) + a.value;
    return differentiated(log_one_plus(a.value, ln2, stop), [&](auto i) { return a.d[i] / base; });
}
Jet azimuth(const Jet& y, const Jet& x, const Interval& circle, std::stop_token stop) {
    ScalarFrame frame;
    const auto denom = x.value * x.value + y.value * y.value;
    return differentiated(angle(y.value, x.value, circle, stop),
                          [&](auto i) { return (x.value * y.d[i] - y.value * x.d[i]) / denom; });
}
template <class T>
using Vector = std::array<T, 3>;
template <class T>
Vector<T> operator-(const Vector<T>& a, const Vector<T>& b) {
    if constexpr (!std::is_same_v<T, Jet>)
        exact_instruction(3);
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
template <class T>
Vector<T> cross(const Vector<T>& a, const Vector<T>& b) {
    if constexpr (!std::is_same_v<T, Jet>)
        exact_instruction(3 * (2 + 1));
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
template <class T>
T dot(const Vector<T>& a, const Vector<T>& b) {
    if constexpr (!std::is_same_v<T, Jet>)
        exact_instruction(3 + 2);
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
// Exact minimum over vertices, clipped segments and the orthogonal
// projection on the face. Sixth-degree comparisons of 3175-bit grid
// differences fit within 32768 bits. Equality stays on the analytic side.
using Wide = boost::multiprecision::number<boost::multiprecision::cpp_int_backend<
    32768, 32768, boost::multiprecision::signed_magnitude, boost::multiprecision::checked, void>>;
using WidePoint = Vector<Wide>;
WidePoint widen(const Raw& v) {
    return {Wide(v[0]), Wide(v[1]), Wide(v[2])};
}
struct Location {
    bool far, coplanar, contact;
};
Location locate(const Raw& point, const Vector<Raw>& triangle, const Integer& length2) {
    exact_instruction(1);
    const Wide limit = 16 * Wide(length2);
    const auto normal = widen(cross(triangle[1] - triangle[0], triangle[2] - triangle[0]));
    bool inside = true, close = false;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto r = widen(point - triangle[i]);
        const auto edge = widen(triangle[(i + 1) % 3] - triangle[i]);
        const auto rr = dot(r, r);
        exact_instruction(1);
        if (rr <= limit)
            close = true;
        const auto d = dot(edge, edge), s = dot(edge, r);
        exact_instruction(1);
        const bool positive = s > 0;
        if (positive || expanding())
            exact_instruction(1);
        const bool between = positive && s < d;
        if (between || expanding())
            exact_instruction(4);
        if (between && (rr - limit) * d <= s * s)
            close = true;
        exact_instruction(1);
        if (dot(normal, cross(edge, r)) < 0)
            inside = false;
    }
    const auto height = dot(normal, widen(point - triangle[0]));
    const bool projected = (!close && inside) || expanding();
    if (projected)
        exact_instruction(3);
    const bool beyond = projected && height * height > limit * dot(normal, normal);
    exact_instruction(2);
    const bool far = !close && (!inside || beyond);
    return {far, height == 0, inside && height == 0};
}
struct Geometry {
    bool far, ideal_plane;
    Triangle x, r;
    Vector<Jet> distance;
    Vector<bool> outside;
    Jet core2;
    Interval ell, seed;
};
Geometry prepare(const Resolved& input, Exclusions exclusions, bool constant,
                 std::stop_token stop) {
    const auto& radius = input.radius;
    const auto& q = input.point;
    const auto& raw = input.vertices;
    exact_instruction(3);
    if (cross(raw[1] - raw[0], raw[2] - raw[0]) == Raw{})
        throw Code::GeometryInvalid;
    Geometry g;
    Integer length2 = 0;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto edge = raw[(i + 1) % 3] - raw[i];
        const Integer d = dot(edge, edge), p = dot(q - raw[i], edge);
        length2 = std::max(length2, d);
        const bool negative = p < 0;
        exact_instruction(2 + ((!negative || expanding()) ? 1 : 0));
        g.outside[i] = negative || p > d;
    }
    const auto location = locate(q, raw, length2);
    if (location.contact != input.belongs || (radius == 0 && location.contact))
        throw Code::GeometryInvalid;
    g.far = !constant && location.far;
    g.ideal_plane = radius == 0 && location.coplanar;
    // Radius predicates, msb, three local point offsets and nine
    // triangle coordinates relative to the same exact origin.
    exact_instruction(2 + 1 + 3 + 3 * 3);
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
        if (!g.far && (!constant || !exclusions[i] || !exclusions[(i + 2) % 3]))
            g.distance[i] = root(dot(g.r[i], g.r[i]) + g.core2, stop);
    }
    return g;
}
// One unit kernel per surviving owner edge. The shared operator
// distributes these edge slots to signed physical strength columns.
Triangle contour(const Geometry& g, const Interval& circle, Exclusions excluded,
                 std::stop_token stop) {
    Triangle result{};
    const Jet factor(g.seed / (Interval(4) * circle));
    for (std::size_t i = 0; i < 3; ++i) {
        check(stop);
        if (excluded[i])
            continue;
        const auto j = (i + 1) % 3;
        const auto edge = g.x[j] - g.x[i];
        const auto d = dot(edge, edge);
        const auto p = dot(edge, g.r[i]), z = p - d;
        const auto c = cross(edge, g.r[i]);
        const auto& a = g.distance[i];
        const auto& b = g.distance[j];
        const auto integral = g.outside[i] ? (p + z) / (a * b * (p * b + z * a))
                                           : (p / a - z / b) / (dot(c, c) + g.core2 * d);
        result[i] = result[i] - c * (integral * factor);
    }
    return result;
}
struct Integral {
    Triangle boundary;
    V sheet;
};
void edge_term(Integral& sum, const Geometry& g, const V& normal, std::size_t i,
               const Interval& ln2, bool exclude, std::stop_token stop) {
    const auto j = (i + 1) % 3;
    const V edge = g.x[j] - g.x[i];
    const Jet length = root(dot(edge, edge), stop);
    const V t = edge / length;
    const auto& a = g.distance[i];
    const auto& b = g.distance[j];
    const Jet s = dot(g.r[i], t), z = s - length;
    const auto perpendicular = g.r[i] - t * s;
    const Jet k2 = dot(perpendicular, perpendicular) + g.core2;
    if (!exclude) {
        const Jet i0 =
            g.outside[i] ? length * (s + z) / (a * b * (s * b + z * a)) : (s / a - z / b) / k2;
        const V line = cross(t, perpendicular) * (i0 / (a + b));
        // The circulation contour traverses the positive boundary in reverse.
        sum.boundary[i] = sum.boundary[i] - line * b;
        sum.boundary[j] = sum.boundary[j] - line * a;
    }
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
Triangle evaluate(const Geometry& g, const Interval& circle, Exclusions exclusions,
                  std::stop_token stop) {
    const auto area = cross(g.x[1] - g.x[0], g.x[2] - g.x[0]);
    const auto J = root(dot(area, area), stop);
    const V n = area / J;
    const auto d = dot(g.r[0], n);

    Jet delta = g.distance[0] * g.distance[1] * g.distance[2];
    Integral sum;
    const auto ln2 = ln_two(stop);
    for (std::size_t i = 0; i < 3; ++i) {
        edge_term(sum, g, n, i, ln2, exclusions[i], stop);
        delta = delta + (dot(g.r[i], g.r[(i + 1) % 3]) + g.core2) * g.distance[(i + 2) % 3];
    }
    Jet coefficient;
    if (g.ideal_plane) {
        // Outside the closed facet, Omega/h -> 2J/Delta. The exact
        // value d=0 must not erase its normal derivative.
        auto height = d;
        height.value = Interval();
        if (delta.value.low.m <= 0)
            throw Code::PrecisionUnresolved;
        coefficient = height * ((J + J) / delta);
    } else {
        const auto h = root(d * d + g.core2, stop);
        const Jet half = azimuth(h * J, delta, circle, stop);
        coefficient = d / h * (half + half);
    }
    const auto integral = sum.sheet + n * coefficient;
    Triangle result;
    for (std::size_t i = 0; i < 3; ++i) {
        // n cross grad(beta_i) is the reversed opposite edge divided by J.
        const auto opposite = g.x[(i + 2) % 3] - g.x[(i + 1) % 3];
        result[i] = (sum.boundary[i] - cross(opposite / J, integral)) *
                    Jet(g.seed / (Interval(4) * circle));
    }
    return result;
}
Jet scaled(const Jet& a, const Interval& factor) {
    ScalarFrame frame;
    return differentiated(a.value * factor, [&](auto i) { return a.d[i] * factor; });
}
// In the local coordinates prepared above x[0].value is exactly zero.
// Each axis depends only on that axis of the target and the three vertices.
// Keep -seed + seed*(beta1+beta2) in the original interval order.
V displacement(const Geometry& g, const Vector<Interval>& beta) {
    ScalarFrame frame;
    const auto& negative_seed = g.r[0][0].d[3]; // d(target.x - x0.x)/d(x0.x)
    const auto origin = negative_seed + g.seed * (beta[1] + beta[2]);
    const auto first = negative_seed * beta[1];
    const auto second = negative_seed * beta[2];
    V r;
    for (std::size_t a = 0; a < 3; ++a) {
        r[a] = Jet(g.r[0][a].value - g.x[1][a].value * beta[1] - g.x[2][a].value * beta[2]);
        r[a].d[a] = g.seed;
        r[a].d[3 + a] = origin;
        r[a].d[6 + a] = first;
        r[a].d[9 + a] = second;
    }
    return r;
}
Jet distance_squared(const V& r) {
    ScalarFrame frame;
    Jet square(r[0].value * r[0].value + r[1].value * r[1].value + r[2].value * r[2].value);
    // The two product-rule terms have identical outward-rounded endpoints.
    // The other axes and the radius column contribute exact zero.
    for (std::size_t i = 0; i < 12; ++i) {
        const auto& x = r[i % 3];
        const auto term = x.d[i] * x.value;
        square.d[i] = term + term;
    }
    return square;
}
V divide_kernel(const V& numerator, const Jet& d, std::stop_token stop) {
    ScalarFrame frame;
    const auto square = differentiated(d.value * d.value, [&](auto i) {
        const auto term = d.d[i] * d.value;
        return term + term;
    });
    // Interval division already multiplies by an outward reciprocal.
    // Division of the exact unit gives the same two endpoints. Form each
    // reciprocal once and reuse it in every column, including radius.
    const auto value = square_root(d.value, stop);
    const auto slope = Interval(1) / (Interval(2) * value);
    const auto radical = differentiated(value, [&](auto i) { return d.d[i] * slope; });
    const auto denominator = square * radical;
    const auto inverse = Interval(1) / denominator.value;
    V kernel;
    for (std::size_t a = 0; a < 3; ++a) {
        ScalarFrame component;
        const auto& x = numerator[a];
        const auto q = x.value * inverse;
        kernel[a] =
            differentiated(q, [&](auto i) { return (x.d[i] - q * denominator.d[i]) * inverse; });
    }
    return kernel;
}
void sample(Triangle& sum, const Geometry& g, const V& area, const Interval& factor, const Node& u,
            const Node& v, std::stop_token stop) {
    const auto tail = Interval(1) - u.coordinate;
    const Vector<Interval> beta{tail * (Interval(1) - v.coordinate), u.coordinate,
                                tail * v.coordinate};
    const V r = displacement(g, beta);
    const Jet square = distance_squared(r), d = square + g.core2;
    const Jet dn = dot(r, area);
    const V numerator = area * (square - g.core2 - g.core2) - r * (dn + dn + dn);
    const V kernel = divide_kernel(numerator, d, stop);
    const auto weight = factor * tail * u.weight * v.weight;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto w = weight * beta[i];
        for (std::size_t a = 0; a < 3; ++a)
            sum[i][a] = sum[i][a] + scaled(kernel[a], w);
    }
}
Triangle integrate(const Geometry& g, const V& area, const Interval& factor,
                   std::span<const Node> nodes, std::stop_token stop) {
    Triangle sum;
    if (expanding())
        return sum; // expanded separately once, then reused at 208 points
    for (const Node& u : nodes)
        for (const Node& v : nodes) {
            check(stop);
            sample(sum, g, area, factor, u, v, stop);
        }
    return sum;
}
void project(P1Result& result, const Triangle& jets, const Interval& ell, std::stop_token stop) {
    const auto square = ell * ell;
    const auto& a = result.request;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            check(stop);
            const Jet& u = jets[i][j];
            result.basis[i][j] = enclose(u.value, ell, a.precision, a.basis_width);
            for (std::size_t k = 0; k < u.d.size(); ++k)
                result.jacobian[i][j][k] = enclose(u.d[k], square, a.precision, a.derivative_width);
        }
}
void far_result(P1Result& fine, const Geometry& g, const Interval& circle, std::stop_token stop) {
    // One oriented area vector J*n includes both factors and their derivatives.
    const auto area = cross(g.x[1] - g.x[0], g.x[2] - g.x[0]);
    const auto factor = g.seed / (Interval(4) * circle);
    project(fine, integrate(g, area, factor, gauss12(), stop), g.ell, stop);
    auto coarse = fine;
    project(coarse, integrate(g, area, factor, gauss8(), stop), g.ell, stop);
    auto& diagnostics = fine.difference.emplace();
    for (std::size_t i = 0; i < 3; ++i) {
        diagnostics.basis[i] = compare_rules(fine.basis[i], coarse.basis[i], g.ell, stop);
        for (std::size_t k = 0; k < 13; ++k) {
            Components a, b;
            for (std::size_t j = 0; j < 3; ++j) {
                a[j] = fine.jacobian[i][j][k];
                b[j] = coarse.jacobian[i][j][k];
            }
            diagnostics.jacobian[i][k] = compare_rules(a, b, g.ell * g.ell, stop);
        }
    }
}
KernelProgram larger(KernelProgram a, KernelProgram b) {
    return {std::max(a.steps, b.steps), std::max(a.jet_slots, b.jet_slots),
            std::max(a.scalar_slots, b.scalar_slots), std::max(a.exact_slots, b.exact_slots)};
}
Counter bytes(const KernelSchedule& schedule, const KernelProgram& p) {
    return checked_add(
        checked_add(schedule.header_bytes, checked_product(p.jet_slots, schedule.jet_bytes)),
        checked_add(checked_product(p.scalar_slots, schedule.scalar_bytes),
                    checked_product(p.exact_slots, schedule.exact_bytes)));
}
} // namespace
const KernelSchedule& kernel_schedule() {
    // Symbolic execution uses the same jets, primitives and output loops
    // as evaluation. No users' coordinates or strength data enter this cache.
    static const KernelSchedule schedule = [] {
        Meter meter(std::numeric_limits<Counter>::max());
        meter.symbolic = true;
        Resolved input{};
        const Integer one = Integer(1) << 2148;
        input.vertices[1][0] = one;
        input.vertices[2][1] = one;
        input.radius = one;
        P1Result result{};
        result.request.precision = P1Precision::TwoWord;
        KernelSchedule out{};
        out.jet_bytes = sizeof(Jet);
        out.scalar_bytes = sizeof(Interval);
        out.exact_bytes = sizeof(Wide);
        out.header_bytes = sizeof(Meter) + sizeof(Resolved);
        // Per-edge costs add independently; both uniform choices span
        // every mixed outside/inside case. No cancellation is presumed.
        for (bool outside : {false, true}) {
            input.point[2] = one;
            for (bool constant : {false, true}) {
                auto g = prepare(input, {}, constant, {});
                g.outside.fill(outside);
                const auto circle = pi({});
                if (constant) {
                    project(result, contour(g, circle, {}, {}), g.ell, {});
                    out.contour = larger(out.contour, meter.take());
                } else {
                    project(result, evaluate(g, circle, {}, {}), g.ell, {});
                    out.analytic = larger(out.analytic, meter.take());
                }
            }
        }
        input.point[2] = one * 64;
        const auto g = prepare(input, {}, false, {});
        far_result(result, g, pi({}), {});
        out.gauss = meter.take();
        Triangle sums{};
        sample(sums, g, g.r[0], g.seed, gauss12()[0], gauss12()[0], {});
        out.sample = meter.take();
        const Counter points = checked_add(checked_product(gauss12().size(), gauss12().size()),
                                           checked_product(gauss8().size(), gauss8().size()));
        out.gauss.steps = checked_add(out.gauss.steps, checked_product(points, out.sample.steps));
        out.gauss.jet_slots =
            checked_add(out.gauss.jet_slots, checked_add(out.sample.jet_slots, 2 * 3 * 3));
        out.gauss.scalar_slots = checked_add(out.gauss.scalar_slots, out.sample.scalar_slots);
        return out;
    }();
    return schedule;
}
numeric::Result<P1Cost> plan_p1(Counter contours, Counter wake, Counter queries) noexcept {
    try {
        const auto& s = kernel_schedule();
        if ((!contours && !wake) || !queries)
            return P1Cost{};
        const auto full = larger(s.analytic, s.gauss);
        auto need = contours ? s.contour : KernelProgram{};
        if (wake)
            need = larger(need, full);
        const auto steps =
            checked_product(queries, checked_add(checked_product(contours, s.contour.steps),
                                                 checked_product(wake, full.steps)));
        const auto calls = checked_product(queries, checked_add(contours, wake));
        // Same 32768-bit scratch forecast as the local geometry packet.
        return P1Cost{steps, bytes(s, need), checked_product(calls, sizeof(P1Result)),
                      7 * 32768 / 8};
    } catch (Code code) {
        return std::unexpected(numeric::Failure(code, "P1 program"));
    } catch (...) {
        return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "P1 program"));
    }
}
numeric::Result<P1Result> evaluate_p1(const P1Query& t, P1Accuracy a,
                                      std::stop_token stop) noexcept {
    return p1::evaluate_terms(t, a, {}, false, stop);
}
P1Branch p1::classify(const Resolved& resolved) {
    Integer length2 = 0;
    const auto& vertices = resolved.vertices;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto edge = detail::operator-(vertices[(i + 1) % 3], vertices[i]);
        length2 = std::max(length2, dot(edge, edge));
    }
    return locate(resolved.point, vertices, length2).far ? P1Branch::Gauss12 : P1Branch::Analytic;
}
numeric::Result<P1Result> p1::evaluate_terms(const P1Query& t, P1Accuracy a, Exclusions exclusions,
                                             bool constant, std::stop_token stop,
                                             Resolved* workspace,
                                             const QueryCounts* station) noexcept {
    try {
        check(stop);
        if (a.precision != P1Precision::Binary64 && a.precision != P1Precision::TwoWord)
            throw Code::PrecisionUnsupported;
        if (!(std::isfinite(a.basis_width) && a.basis_width >= 0 &&
              std::isfinite(a.derivative_width) && a.derivative_width >= 0))
            throw Code::InvalidInput;
        const auto reservation = plan_p1(constant ? 1 : 0, constant ? 0 : 1);
        if (!reservation)
            return std::unexpected(reservation.error());
        admit(*reservation, a.budget);
        std::optional<Resolved> local;
        auto& resolved = workspace ? *workspace : local.emplace();
        resolved = resolve(t, stop);
        if (station) {
            if (!constant || resolved.radius == 0 || !std::holds_alternative<FreePoint>(t.source))
                throw Code::InvalidInput;
            resolved.belongs =
                std::ranges::find(station->interior_hits, t.target) != station->interior_hits.end();
        }
        Meter meter(reservation->steps);
        const auto g = prepare(resolved, exclusions, constant, stop);
        const auto circle = pi(stop);
        P1Result result{t,
                        resolved.support,
                        resolved.belongs ? Incidence::Verified : Incidence::Detached,
                        a,
                        constant ? P1Branch::Contour
                        : g.far  ? P1Branch::Gauss12
                                 : P1Branch::Analytic,
                        std::nullopt,
                        {},
                        {}};
        if (constant)
            project(result, contour(g, circle, exclusions, stop), g.ell, stop);
        else if (g.far)
            far_result(result, g, circle, stop);
        else
            project(result, evaluate(g, circle, exclusions, stop), g.ell, stop);
        result.usage = {*reservation, meter.program.steps, constant, !constant && !g.far, g.far};
        return result;
    } catch (Code reason) {
        return std::unexpected(numeric::Failure(reason, "P1 query"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure(Code::ResourceExceeded, "P1 query"));
    } catch (...) {
        return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "P1 query arithmetic"));
    }
}
} // namespace uvlas::aero::detail
