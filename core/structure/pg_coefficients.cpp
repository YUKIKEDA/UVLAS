#include "structure/pg_coefficients.hpp"

#include "numeric/owned_array.hpp"

#include <algorithm>
#include <array>
#include <new>
#include <utility>

namespace uvlas::structure {
namespace {
using Q = Rational;
using Poly = Coefficients;
using Triple = std::array<Poly, 3>;
using Powers = std::array<Poly, 5>;

void collect(Poly& a, Power key, const Q& x) {
    if (x == 0)
        return;
    auto [it, fresh] = a.try_emplace(key, x);
    if (fresh)
        return;
    it->second += x;
    if (it->second == 0)
        a.erase(it);
}
Poly constant(const Q& c) {
    Poly result;
    collect(result, {0, 0}, c);
    return result;
}
Poly operator+(Poly a, const Poly& b) {
    for (const auto& [k, x] : b)
        collect(a, k, x);
    return a;
}
Poly operator-(Poly a, const Poly& b) {
    for (const auto& [k, x] : b)
        collect(a, k, -x);
    return a;
}
Poly operator*(Poly a, const Q& c) {
    if (c == 0)
        return {};
    for (auto& item : a)
        item.second *= c;
    return a;
}
Poly operator*(const Poly& a, const Poly& b) {
    Poly result;
    for (const auto& [i, x] : a)
        for (const auto& [j, y] : b)
            collect(result, {i.first + j.first, i.second + j.second}, x * y);
    return result;
}

unsigned& exponent(Power& k, PgAxis axis) {
    return axis == PgAxis::S ? k.first : k.second;
}
Poly derivative(const Poly& a, PgAxis axis) {
    Poly result;
    for (const auto& [k, x] : a) {
        auto key = k;
        auto& d = exponent(key, axis);
        if (d != 0) {
            const auto n = d--;
            collect(result, key, x * n);
        }
    }
    return result;
}

// Integrate a univariate from -1, or keep its completed endpoint value.
Poly integral(const Poly& a, PgAxis axis, bool completed) {
    Poly result;
    for (const auto& [k, x] : a) {
        auto key = k;
        const auto n = ++exponent(key, axis);
        const Q c = x / n;
        collect(result, {0, 0}, n % 2 == 0 ? -c : c);
        collect(result, completed ? Power{0, 0} : key, c);
    }
    return result;
}
Poly variable(PgAxis axis) {
    Power key{};
    exponent(key, axis) = 1;
    return {{key, 1}};
}
Powers powers(const Poly& coordinate) {
    Powers result;
    result[0] = constant(1);
    for (std::size_t i = 1; i < result.size(); ++i)
        result[i] = result[i - 1] * coordinate;
    return result;
}
Poly coordinate(unsigned n, unsigned cell, PgAxis axis) {
    return (constant(2 * cell + 1) + variable(axis)) * Q(1, 4 * n);
}

// Open uniform knot vector. Repeated knots contribute no zero-denominator
// branch. The containing interval fixes the side even at its endpoints.
numeric::Array<Poly> basis(unsigned n, unsigned cell, unsigned degree, unsigned repeat,
                           const Poly& z) {
    numeric::Array<unsigned> knots(degree + 1, 0);
    for (unsigned j = 1; j < n; ++j)
        knots.insert(knots.end(), repeat, j);
    knots.insert(knots.end(), degree + 1, n);
    numeric::Array<Poly> b(knots.size() - 1);
    b[degree + repeat * (cell / 2)] = constant(1);
    const Poly x = z * Q(n);
    for (unsigned d = 1; d <= degree; ++d) {
        for (std::size_t i = 0; i + 1 < b.size(); ++i) {
            Poly value;
            if (knots[i] < knots[i + d])
                value = b[i] * (x - constant(knots[i])) * Q(1, knots[i + d] - knots[i]);
            if (knots[i + 1] < knots[i + d + 1])
                value = value + b[i + 1] * (constant(knots[i + d + 1]) - x) *
                                    Q(1, knots[i + d + 1] - knots[i + 1]);
            b[i] = std::move(value);
        }
        b.pop_back();
    }
    return b;
}
struct Metric {
    Poly f, fx, fy, xx, xy, yy, g;
};

Metric metric(const PgGraph& graph, const Powers& s, const Powers& t) {
    Metric m;
    for (const auto& [k, x] : graph.height)
        m.f = m.f + s[k.first] * t[k.second] * x;
    m.fx = derivative(m.f, PgAxis::S) * Q(4 * graph.n / graph.width);
    m.fy = derivative(m.f, PgAxis::T) * Q(4 * graph.n) - m.fx * graph.sweep;
    m.xx = m.fx * m.fx;
    m.xy = m.fx * m.fy;
    m.yy = m.fy * m.fy;
    m.g = constant(1) + m.xx + m.yy;
    return m;
}

void tensor(PgCell& out, const PgGraph& graph, const Powers& s, const Powers& t, PgKind kind) {
    const unsigned degree = kind == PgKind::Quadratic ? 1 : 2;
    const unsigned repeat = kind == PgKind::Director ? 2 : 1;
    const auto bx = basis(graph.n, out.s, degree, repeat, s[1]);
    const auto by = basis(graph.n, out.t, degree, repeat, t[1]);
    unsigned index = 0;
    for (const auto& x : bx)
        for (const auto& y : by) {
            PgColumn column{kind, index++, PgAxis::S, 0, 0, {}, {}, {}};
            if (kind == PgKind::Position)
                column.r = x * y;
            else if (kind == PgKind::Director)
                column.p = out.g * (x * y);
            else
                column.c = x * y;
            out.columns.push_back(std::move(column));
        }
}

Triple lift(const PgGraph& graph, const Metric& m, const Powers& along, const Powers& across,
            PgAxis axis, const Powers& moments) {
    Poly j, jt, jst;
    for (const auto& [k, x] : graph.height) {
        const auto i = axis == PgAxis::S ? k.first : k.second;
        const auto h = axis == PgAxis::S ? k.second : k.first;
        j = j + moments[i] * across[h] * x;
        if (h) {
            jt = jt + moments[i] * across[h - 1] * Q(x * h);
            jst = jst + moments[i + 1] * across[h - 1] * Q(x * h);
        }
    }
    auto first = j - m.f * moments[0];
    auto second = jst - along[1] * jt;
    if (axis == PgAxis::T)
        std::swap(first, second);
    auto x = first * Q(1 / graph.width);
    return {x, second - x * graph.sweep, along[1] * moments[0] - moments[1]};
}
Triple normal_change(const PgGraph& graph, const Metric& m, const Triple& v) {
    Triple dx, dy;
    for (unsigned j = 0; j < 3; ++j) {
        dx[j] = derivative(v[j], PgAxis::S) * Q(4 * graph.n / graph.width);
        dy[j] = derivative(v[j], PgAxis::T) * Q(4 * graph.n) - dx[j] * graph.sweep;
    }
    const auto tx = dx[2] - m.fx * dx[0] - m.fy * dx[1];
    const auto ty = dy[2] - m.fx * dy[0] - m.fy * dy[1];
    return {m.xy * ty - (constant(1) + m.yy) * tx, m.xy * tx - (constant(1) + m.xx) * ty,
            Poly{} - m.fx * tx - m.fy * ty};
}

void pairs(PgCell& out, const PgGraph& graph, const Metric& m, const Powers& s, const Powers& t) {
    const auto offset = out.columns.size();
    const unsigned n = graph.n;
    out.columns.resize(offset + std::size_t{96} * n);
    for (const auto axis : {PgAxis::S, PgAxis::T}) {
        const bool swap = axis == PgAxis::T;
        const unsigned cell = swap ? out.t : out.s;
        std::array<Poly, 8> legendre;
        legendre[0] = constant(1);
        legendre[1] = variable(axis);
        for (unsigned k = 1; k < 7; ++k)
            legendre[k + 1] =
                (legendre[1] * legendre[k] * Q(2 * k + 1) - legendre[k - 1] * Q(k)) * Q(1, k + 1);
        for (unsigned origin = 0; origin < 2 * n; ++origin) {
            const auto sigma = powers(coordinate(n, origin, axis));
            for (unsigned k = 0; k < 8; ++k) {
                Triple v, p;
                // A completed interval integrates against the whole Legendre
                // polynomial. Moments below k vanish by orthogonality. Keep
                // column IDs even before their support or for an exact zero.
                if (cell == origin || (cell > origin && k <= 4)) {
                    Powers moments;
                    for (unsigned i = cell == origin ? 0U : k; i <= 4; ++i)
                        moments[i] =
                            integral(sigma[i] * legendre[k] * Q(1, 4 * n), axis, cell > origin);
                    v = lift(graph, m, swap ? t : s, swap ? s : t, axis, moments);
                    p = normal_change(graph, m, v);
                }
                for (unsigned j = 0; j < 3; ++j) {
                    const auto index =
                        offset + std::size_t{j * (32 * n) + (swap ? 16 * n : 0) + 8 * origin + k};
                    out.columns[index] = {PgKind::Pair,    j, axis, origin, k, std::move(v[j]),
                                          std::move(p[j]), {}};
                }
            }
        }
    }
}

// Inputs are bounded independently of machine word size. D=16! * num(w)
// * product(input denominators) has at most 45+(m+4)b bits. Every term
// of P uses at most five graph factors and five factors 1/w. Affine
// substitutions, derivatives, Legendre coefficients and moments contribute
// at most 40 further D factors. Reserve room for two unreduced operands.
std::uint64_t bits(const Q& x) {
    const auto a = numerator(x);
    const auto b = denominator(x);
    return 1 + std::max(a == 0 ? 0U : boost::multiprecision::msb(abs(a)),
                        boost::multiprecision::msb(b));
}

std::size_t admit(const PgGraph& graph, unsigned s, unsigned t, PgLimits limits) {
    const std::uint64_t n = graph.n;
    if ((n != 1 && n != 2 && n != 4) || s >= 2 * n || t >= 2 * n || graph.width <= 0 ||
        graph.height.size() > 15)
        throw PgError::InvalidInput;
    auto b = std::max({bits(graph.x0), bits(graph.width), bits(graph.sweep)});
    for (const auto& [k, x] : graph.height) {
        if (k.first > 4 || k.second > 4 - k.first)
            throw PgError::InvalidInput;
        b = std::max(b, bits(x));
    }
    const std::uint64_t r = (n + 2) * (n + 2) + 1, d = (2 * n + 1) * (2 * n + 1) + 3,
                        c = (n + 1) * (n + 1);
    const auto count = r + d + c + 96 * n;
    // A total-degree-m polynomial has (m+1)(m+2)/2 canonical terms.
    const auto terms = 28 + 15 * r + 66 * d + 6 * c + 96 * n * (91 + 231);
    const auto bytes = sizeof(PgCell) + sizeof(PgColumn) * count + sizeof(Poly::value_type) * terms;
    if (limits.degree < 20 || count > limits.columns || terms > limits.terms ||
        bytes > limits.payload_bytes || b > limits.integer_bits ||
        128 * (45 + (graph.height.size() + 4) * b + 32) > limits.integer_bits)
        throw PgError::ResourceExceeded;
    return static_cast<std::size_t>(count);
}
} // namespace

std::expected<PgCell, PgError> pg_cell(const PgGraph& graph, unsigned s, unsigned t,
                                       PgLimits limits) noexcept {
    try {
        const auto count = admit(graph, s, t, limits);
        const auto u = powers(coordinate(graph.n, s, PgAxis::S));
        const auto v = powers(coordinate(graph.n, t, PgAxis::T));
        const auto m = metric(graph, u, v);
        PgCell out{s, t, m.g, {}};
        out.columns.reserve(count);
        tensor(out, graph, u, v, PgKind::Position);
        out.columns.push_back({PgKind::Reference, 0, PgAxis::S, 0, 0, m.f, {}, {}});
        tensor(out, graph, u, v, PgKind::Director);
        const Triple normal{m.g * m.fx * Q(-1), m.g * m.fy * Q(-1), m.g};
        for (unsigned j = 0; j < 3; ++j)
            out.columns.push_back({PgKind::Normal, j, PgAxis::S, 0, 0, {}, normal[j], {}});
        pairs(out, graph, m, u, v);
        tensor(out, graph, u, v, PgKind::Quadratic);
        return out;
    } catch (PgError error) {
        return std::unexpected(error);
    } catch (const std::bad_alloc&) {
        return std::unexpected(PgError::ResourceExceeded);
    } catch (...) {
        return std::unexpected(PgError::InternalError);
    }
}
} // namespace uvlas::structure
