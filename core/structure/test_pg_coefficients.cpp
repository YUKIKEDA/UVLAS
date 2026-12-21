// SH-D01, SH-D02. Independent exact tables in cell coordinates.
// These tests never derive the expected coefficients from the product basis.
#include "structure/pg_coefficients.hpp"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <stdexcept>

namespace {
using namespace uvlas::structure;
using Q = Rational;
using Poly = Coefficients;
constexpr PgLimits budget{20, 530, 200000, 1'000'000, 64'000'000};

void term(Poly& p, Power k, const Q& x) {
    p[k] += x;
    if (p[k] == 0)
        p.erase(k);
}
Poly sum(Poly a, const Poly& b, const Q& factor = 1) {
    for (const auto& [key, x] : b)
        term(a, key, factor * x);
    return a;
}
Poly mul(const Poly& a, const Poly& b, const Q& factor = 1) {
    Poly p;
    for (const auto& [i, x] : a)
        for (const auto& [j, y] : b)
            term(p, {i.first + j.first, i.second + j.second}, factor * x * y);
    return p;
}
const Poly& unit_poly() {
    static const Poly unit{{{0, 0}, 1}};
    return unit;
}

Q power(const Q& x, unsigned n) {
    Q q = 1;
    for (unsigned i = 0; i < n; ++i)
        q *= x;
    return q;
}
unsigned binomial(unsigned a, unsigned b) {
    unsigned v = 1;
    for (unsigned i = 1; i <= b; ++i)
        v = v * (a + 1 - i) / i;
    return v;
}
Power key(bool t, unsigned degree) {
    return t ? Power{0, degree} : Power{degree, 0};
}
// Affine power (center+scale*u)^m expanded in closed form.
Poly affine(bool t, const Q& center, const Q& scale, unsigned m) {
    Poly value;
    for (unsigned i = 0; i <= m; ++i)
        term(value, key(t, i), binomial(m, i) * power(center, m - i) * power(scale, i));
    return value;
}
Poly coordinate(bool t, unsigned n, unsigned c, unsigned m) {
    return affine(t, Q(2 * c + 1, 4 * n), Q(1, 4 * n), m);
}

// Coefficients from Rodrigues' formula for 16*L_k. Integrate each
// monomial from -1 to the query coordinate (or +1 for a later cell).
constexpr int table[8][8] = {{16},
                             {0, 16},
                             {-8, 0, 24},
                             {0, -24, 0, 40},
                             {6, 0, -60, 0, 70},
                             {0, 30, 0, -140, 0, 126},
                             {-5, 0, 105, 0, -315, 0, 231},
                             {0, -35, 0, 315, 0, -693, 0, 429}};
Poly moment(bool t, unsigned n, unsigned cell, unsigned origin, unsigned k, unsigned m) {
    Poly result;
    if (cell < origin)
        return result;
    for (unsigned i = 0; i <= m; ++i) {
        const Q b = Q(binomial(m, i), 64 * n) * power(Q(2 * origin + 1, 4 * n), m - i) *
                    power(Q(1, 4 * n), i);
        for (unsigned j = 0; j <= k; ++j) {
            const unsigned degree = i + j + 1;
            const Q coefficient = b * table[k][j] / degree;
            term(result, key(t, cell == origin ? degree : 0), coefficient);
            term(result, {0, 0}, (degree % 2 == 1 ? 1 : -1) * coefficient);
        }
    }
    return result;
}

Poly partial(const Poly& p, bool t, unsigned n) {
    Poly result;
    for (const auto& [k, x] : p) {
        const unsigned degree = t ? k.second : k.first;
        if (degree)
            term(result, {k.first - (t ? 0U : 1U), k.second - (t ? 1U : 0U)}, 4 * n * degree * x);
    }
    return result;
}
Poly dy(const Poly& p, const PgGraph& g) {
    return sum(partial(p, true, g.n), partial(p, false, g.n), -g.sweep / g.width);
}
Poly dx(const Poly& p, const PgGraph& g) {
    return mul(unit_poly(), partial(p, false, g.n), Q(1) / g.width);
}
void equal(const Poly& actual, const Poly& expected) {
    if (actual != expected)
        throw std::runtime_error("exact coefficient mismatch");
}

void paired(const PgGraph& graph, const PgCell& cell, Power f) {
    const auto n = graph.n;
    const auto r = (n + 2) * (n + 2) + 1;
    const auto base = r + (2 * n + 1) * (2 * n + 1) + 3;
    const auto z =
        mul(coordinate(false, n, cell.s, f.first), coordinate(true, n, cell.t, f.second));
    const auto fx = dx(z, graph), fy = dy(z, graph);
    const auto g = sum(sum(unit_poly(), mul(fx, fx)), mul(fy, fy));
    equal(cell.g, g);
    equal(cell.columns.at(r - 1).r, z);
    equal(cell.columns.at(base - 3).p, mul(g, fx, -1));
    equal(cell.columns.at(base - 2).p, mul(g, fy, -1));
    equal(cell.columns.at(base - 1).p, g);
    for (const bool t : {false, true}) {
        const auto a = t ? f.second : f.first, b = t ? f.first : f.second;
        const auto along = t ? cell.t : cell.s, other = t ? cell.s : cell.t;
        const auto x = coordinate(t, n, along, 1);
        const auto y = coordinate(!t, n, other, b);
        for (unsigned origin = 0; origin < 2 * n; ++origin)
            for (unsigned k = 0; k <= 7; ++k) {
                const auto integrate = [&](unsigned m) {
                    return moment(t, n, along, origin, k, m);
                };
                // For f=x^a*y^b the two primitives separate.
                const auto m0 = integrate(0), ma = integrate(a);
                const Poly along_v = mul(y, sum(ma, mul(coordinate(t, n, along, a), m0), -1));
                Poly across_v;
                if (b)
                    across_v = mul(coordinate(!t, n, other, b - 1),
                                   sum(integrate(a + 1), mul(x, ma), -1), b);
                const Poly vx = mul(unit_poly(), t ? across_v : along_v, Q(1) / graph.width);
                const Poly vy = sum(t ? along_v : across_v, vx, -graph.sweep);
                const Poly vz = sum(mul(x, m0), integrate(1), -1);
                const auto column = [&](unsigned j) -> const PgColumn& {
                    const auto idx = base + 32 * n * j + (t ? 16 * n : 0) + 8 * origin + k;
                    const auto& c = cell.columns.at(idx);
                    if (c.kind != PgKind::Pair || c.index != j ||
                        c.axis != (t ? PgAxis::T : PgAxis::S) || c.origin != origin ||
                        c.degree != k || !c.c.empty())
                        throw std::runtime_error("paired column provenance");
                    return c;
                };
                const auto& cx = column(0);
                const auto& cy = column(1);
                const auto& cz = column(2);
                equal(cx.r, vx);
                equal(cy.r, vy);
                equal(cz.r, vz);
                if (n == 1) {
                    const Poly vs = mul(unit_poly(), cx.r, graph.width);
                    const Poly vt = sum(cy.r, cx.r, graph.sweep);
                    const auto ex = sum(partial(vs, false, n),
                                        mul(partial(z, false, n), partial(cz.r, false, n)));
                    const auto ey =
                        sum(partial(vt, true, n), mul(partial(z, true, n), partial(cz.r, true, n)));
                    equal(t ? ey : ex, {});
                    equal(sum(partial(vs, true, n), partial(vt, false, n)),
                          mul(partial(z, !t, n), partial(cz.r, t, n), -1));
                    if (a == 0 && b == 2 && origin == along && k == 0)
                        REQUIRE_FALSE((t ? ex : ey).empty());
                    for (const auto* field : {&cx.r, &cy.r, &cz.r})
                        equal(partial(partial(*field, false, n), true, n),
                              partial(partial(*field, true, n), false, n));
                }
                // Check the three original director equations without using
                // the product's explicit solution for the normal variation.
                equal(cz.p, sum(mul(fx, cx.p), mul(fy, cy.p)));
                const auto tangent = [&](auto diff) {
                    return sum(sum(mul(fx, diff(vx, graph)), mul(fy, diff(vy, graph))),
                               diff(vz, graph), -1);
                };
                equal(sum(cx.p, mul(fx, cz.p)), mul(g, tangent(dx)));
                equal(sum(cy.p, mul(fy, cz.p)), mul(g, tangent(dy)));
            }
    }
}

// Piecewise Bernstein coefficients of the open quadratic bases. Only
// the first/last spans carry undivided endpoint squares in the C1 basis.
Poly basis(unsigned n, unsigned cell, unsigned index, bool t, PgKind kind) {
    const auto span = cell / 2;
    const auto offset = kind == PgKind::Director ? 2 * span : span;
    const Q center = Q(1 + 2 * (cell % 2), 4);
    const auto degree = kind == PgKind::Quadratic ? 1U : 2U;
    auto left = affine(t, 1 - center, Q(-1, 4), degree);
    auto right = affine(t, center, Q(1, 4), degree);
    if (kind == PgKind::Position && span > 0)
        left = mul(unit_poly(), left, Q(1, 2));
    if (kind == PgKind::Position && span + 1 < n)
        right = mul(unit_poly(), right, Q(1, 2));
    if (index == offset)
        return left;
    if (index == offset + degree)
        return right;
    if (degree == 2 && index == offset + 1)
        return sum(sum(unit_poly(), left, -1), right, -1);
    return {};
}

void basic(unsigned n, const PgCell& cell) {
    const auto r = (n + 2) * (n + 2) + 1;
    const auto d = (2 * n + 1) * (2 * n + 1) + 3;
    const auto c = (n + 1) * (n + 1);
    REQUIRE(cell.columns.size() == r + d + 96 * n + c);
    for (const auto kind : {PgKind::Position, PgKind::Director, PgKind::Quadratic}) {
        const unsigned width = kind == PgKind::Position   ? n + 2
                               : kind == PgKind::Director ? 2 * n + 1
                                                          : n + 1;
        const unsigned start = kind == PgKind::Position   ? 0
                               : kind == PgKind::Director ? r
                                                          : r + d + 96 * n;
        Poly unity;
        for (unsigned j = 0; j < width * width; ++j) {
            const auto& col = cell.columns.at(start + j);
            if (col.kind != kind || col.index != j)
                throw std::runtime_error("basic column order");
            const auto product = mul(basis(n, cell.s, j / width, false, kind),
                                     basis(n, cell.t, j % width, true, kind));
            const auto value = kind == PgKind::Director ? mul(cell.g, product) : product;
            equal(col.r, kind == PgKind::Position ? value : Poly{});
            equal(col.p, kind == PgKind::Director ? value : Poly{});
            equal(col.c, kind == PgKind::Quadratic ? value : Poly{});
            unity = sum(unity, product);
        }
        equal(unity, unit_poly());
    }
}
} // namespace

TEST_CASE("SH-D01 direct lifts for the entire quartic monomial family", "[pg][SH-D01]") {
    for (unsigned i = 0; i <= 4; ++i)
        for (unsigned j = 0; i + j <= 4; ++j) {
            const PgGraph graph{1, 0, Q(4, 5), Q(3, 20), {{{i, j}, 1}}};
            for (unsigned s = 0; s < 2; ++s)
                for (unsigned t = 0; t < 2; ++t) {
                    CAPTURE(i, j, s, t);
                    const auto cell = pg_cell(graph, s, t, budget);
                    REQUIRE(cell);
                    paired(graph, *cell, {i, j});
                }
        }
}

TEST_CASE("SH-D02 open C1 and C0 bases, hats and carried curvature", "[pg][SH-D02]") {
    for (const unsigned n : {1U, 2U, 4U}) {
        const PgGraph graph{n, 0, Q(4, 5), Q(3, 20), {{{1, 1}, 1}}};
        for (unsigned s = 0; s < 2 * n; ++s)
            for (unsigned t = 0; t < 2 * n; ++t) {
                CAPTURE(n, s, t);
                const auto cell = pg_cell(graph, s, t, budget);
                REQUIRE(cell);
                basic(n, *cell);
                paired(graph, *cell, {1, 1});
            }
    }
}

TEST_CASE("Invalid PG inputs and exhausted budgets do not yield a partial cell", "[pg][SH-D01]") {
    const PgGraph graph{1, 0, 1, 0, {}};
    const auto failure = [](const auto& cell, PgError expected) {
        REQUIRE_FALSE(cell.has_value());
        REQUIRE(cell.error() == expected);
    };
    failure(pg_cell(graph, 0, 2, budget), PgError::InvalidInput);
    auto invalid = graph;
    invalid.width = 0;
    failure(pg_cell(invalid, 0, 0, budget), PgError::InvalidInput);
    invalid = graph;
    invalid.height[{3, 2}] = 1;
    failure(pg_cell(invalid, 0, 0, budget), PgError::InvalidInput);
    constexpr PgLimits exact{20, 122, 31906, 10368,
                             sizeof(PgCell) + 122 * sizeof(PgColumn) +
                                 31906 * sizeof(Poly::value_type)};
    const auto saved = pg_cell(graph, 0, 0, exact);
    REQUIRE(saved);
    const auto snapshot = saved->columns.at(86).r;
    for (const auto field : {&PgLimits::columns, &PgLimits::degree, &PgLimits::integer_bits,
                             &PgLimits::payload_bytes, &PgLimits::terms}) {
        auto limit = exact;
        --(limit.*field);
        failure(pg_cell(graph, 0, 0, limit), PgError::ResourceExceeded);
    }
    REQUIRE_FALSE(snapshot.empty());
    REQUIRE(saved->columns.at(86).r == snapshot);
    REQUIRE(pg_cell(graph, 1, 1, budget));
}
