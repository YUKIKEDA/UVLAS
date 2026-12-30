#include "structure/pg_dictionary.hpp"
#include "structure/pg_dictionary_plan.hpp"
#include "structure/test_pg_oracle.hpp"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <stop_token>
#include <utility>

namespace {
using namespace pg_oracle;
using namespace uvlas::structure;
using uvlas::numeric::Code;
constexpr PgLimits budget{21, 933, 10'000'000, 1'000'000, 2'000'000'000};

struct Field {
    Poly r, p, c;
    bool operator==(const Field&) const = default;
};
Field apply_map(const PgCell& cell, const PgMap& map) {
    Field out;
    for (const auto& w : map) {
        const auto& col = cell.columns.at(w.column);
        out.r = sum(std::move(out.r), col.r, w.weight);
        out.p = sum(std::move(out.p), col.p, w.weight);
        out.c = sum(std::move(out.c), col.c, w.weight);
    }
    return out;
}

// The shifted Rodrigues formula gives the monomial coefficients directly.
// No cellwise Legendre transformation, local integration or carry is used.
Poly primitive(unsigned n, unsigned s, unsigned k, unsigned m) {
    Poly result;
    for (unsigned j = 0; j <= k; ++j) {
        const auto degree = j + m + 1;
        const Q weight(binomial(k, j) * binomial(k + j, j), degree);
        result = sum(std::move(result), coordinate(false, n, s, degree),
                     (k - j) % 2 == 0 ? weight : -weight);
    }
    return result;
}

void fields(const PgDictionaryData& data, const PgCell& cell) {
    const auto& g = data.graph;
    const auto n = g.n;
    const auto s = coordinate(false, n, cell.s, 1), t = coordinate(true, n, cell.t, 1);
    const auto required = [&](unsigned i) { return apply_map(cell, data.required.at(i)); };
    const auto x = sum(sum(mul(unit_poly(), unit_poly(), g.x0), s, g.width), t, g.sweep);
    Poly f;
    for (const auto& [k, a] : g.height)
        f = sum(std::move(f),
                mul(coordinate(false, n, cell.s, k.first), coordinate(true, n, cell.t, k.second)),
                a);
    REQUIRE(required(0) == Field{x, {}, {}});
    REQUIRE(required(1) == Field{t, {}, {}});
    REQUIRE(required(2) == Field{f, {}, {}});
    for (const auto& map : data.translation)
        REQUIRE(apply_map(cell, map) == Field{unit_poly(), {}, {}});
    const auto fx = dx(f, g), fy = dy(f, g);
    const auto metric = sum(sum(unit_poly(), mul(fx, fx)), mul(fy, fy));
    REQUIRE(required(27) == Field{{}, mul(metric, fx, -1), {}});
    REQUIRE(required(28) == Field{{}, mul(metric, fy, -1), {}});
    REQUIRE(required(29) == Field{{}, metric, {}});
    for (unsigned k = 0; k < 8; ++k) {
        CAPTURE(k);
        const auto a = required(3 + k), b = required(11 + k), c = required(19 + k);
        std::array<Poly, 5> moments;
        for (unsigned j = 0; j <= 4; ++j)
            moments[j] = primitive(n, cell.s, k, j);
        Poly vs = mul(f, moments[0], -1), vt;
        for (const auto& [index, coefficient] : g.height) {
            const auto [i, j] = index;
            vs = sum(std::move(vs), mul(moments[i], coordinate(true, n, cell.t, j)), coefficient);
            if (j != 0)
                vt = sum(std::move(vt),
                         mul(sum(moments[i + 1], mul(s, moments[i]), -1),
                             coordinate(true, n, cell.t, j - 1)),
                         coefficient * j);
        }
        const auto vz = sum(mul(s, moments[0]), moments[1], -1);
        const auto vx = mul(unit_poly(), vs, 1 / g.width);
        const auto vy = sum(vt, vx, -g.sweep);
        equal(a.r, vx);
        equal(b.r, vy);
        equal(c.r, vz);
        equal(c.p, sum(mul(fx, a.p), mul(fy, b.p)));
        const auto tangent = [&](auto diff) {
            return sum(sum(mul(fx, diff(vx, g)), mul(fy, diff(vy, g))), diff(vz, g), -1);
        };
        equal(sum(a.p, mul(fx, c.p)), mul(metric, tangent(dx)));
        equal(sum(b.p, mul(fy, c.p)), mul(metric, tangent(dy)));
        REQUIRE((a.c.empty() && b.c.empty() && c.c.empty()));
    }
}

Poly boundary(const Poly& p) {
    Poly value;
    for (const auto& [k, x] : p)
        term(value, {0, k.second}, power(-1, k.first) * x);
    return value;
}
void verify_extensions(const PgDictionaryData& data) {
    const auto n = data.graph.n, side = 2 * n;
    unsigned next = data.original_columns;
    std::vector<unsigned> multiplicity(next);
    const auto& columns = data.cells.front().columns;
    for (const auto kind : {PgKind::AnchorR, PgKind::AnchorP}) {
        const auto member = kind == PgKind::AnchorR ? &PgColumn::r : &PgColumn::p;
        for (unsigned i = 0; i < data.original_columns; ++i) {
            bool present = false;
            for (unsigned t = 0; t < side; ++t)
                present = present || !boundary(data.cells[t].columns[i].*member).empty();
            if (!present)
                continue;
            const auto& column = columns.at(next);
            REQUIRE(column.kind == kind);
            REQUIRE(column.index == i);
            const auto& w = data.extension.at(i).at(multiplicity[i]++);
            REQUIRE(w.column == next);
            REQUIRE(w.weight == 1);
            ++next;
        }
    }
    REQUIRE(next == columns.size());
    for (const auto& cell : data.cells) {
        REQUIRE(cell.columns.size() == next);
        const auto ell = sum(unit_poly(), coordinate(false, n, cell.s, 1), -1);
        for (unsigned i = 0; i < data.original_columns; ++i) {
            const auto& original = data.cells.at(cell.t).columns.at(i);
            const auto expected = [&](const Poly& p) { return mul(ell, boundary(p)); };
            const auto actual = apply_map(cell, data.extension.at(i));
            equal(actual.r, expected(original.r));
            equal(actual.p, expected(original.p));
            equal(actual.c, expected(original.c));
            if (original.kind != PgKind::Quadratic && multiplicity[i] != data.extension[i].size())
                throw std::runtime_error("duplicate or missing lift");
        }
        fields(data, cell);
    }
}

TEST_CASE("All original traces and mandatory PG fields reconstructed exactly",
          "[pg][SH-D03][SH-D05]") {
    for (const unsigned n : {1U, 2U, 4U}) {
        CAPTURE(n);
        const auto dictionary = PgDictionary::make(
            {n, Q(-1, 3), Q(4, 5), Q(3, 20), {{{1, 1}, 1}, {{0, 2}, Q(-1, 2)}, {{3, 1}, Q(1, 7)}}},
            budget);
        REQUIRE(dictionary);
        const auto& data = dictionary->data();
        const auto plan = plan_dictionary(n, 3, budget);
        REQUIRE(plan);
        CHECK(plan->columns == (n == 1 ? 228U : n == 2 ? 451U : 933U));
        CHECK(data.cells.front().columns.size() <= plan->columns);
        REQUIRE(data.cells.size() == 4 * n * n);
        REQUIRE(data.original_columns == (n == 1 ? 122U : n == 2 ? 246U : 530U));
        verify_extensions(data);
    }
}

TEST_CASE("PG anchor maps retain all quartic monomials and duplicate traces",
          "[pg][SH-D01][SH-D02]") {
    for (unsigned i = 0; i <= 4; ++i)
        for (unsigned j = 0; i + j <= 4; ++j) {
            CAPTURE(i, j);
            const auto dictionary =
                PgDictionary::make({1, 0, Q(4, 5), Q(3, 20), {{{i, j}, 1}}}, budget);
            REQUIRE(dictionary);
            verify_extensions(dictionary->data());
        }
}

TEST_CASE("PG dictionary rejects short budgets and cancellation without publication",
          "[pg][N4-08]") {
    PgGraph graph{1, 0, 1, 0, {}};
    constexpr std::uint64_t terms = 142104;
    constexpr auto bytes = sizeof(PgDictionaryData) +
                           4 * (sizeof(PgCell) + 350 * sizeof(PgColumn)) + 122 * sizeof(PgMap) +
                           7784 * sizeof(PgWeight) + sizeof(Poly::value_type) * terms;
    constexpr PgLimits limits{21, 228, terms, 10368, bytes};
    const auto plan = plan_dictionary(1, 0, limits);
    REQUIRE(plan);
    CHECK(plan->payload_bytes == bytes);
    auto short_budget = limits;
    --short_budget.payload_bytes;
    const auto failed_plan = plan_dictionary(1, 0, short_budget);
    REQUIRE_FALSE(failed_plan);
    CHECK(failed_plan.error().code == Code::ResourceExceeded);
    const auto dictionary = PgDictionary::make(graph, limits);
    REQUIRE(dictionary);
    for (const auto member : {&PgLimits::degree, &PgLimits::columns, &PgLimits::terms,
                              &PgLimits::integer_bits, &PgLimits::payload_bytes}) {
        auto small = limits;
        --(small.*member);
        const auto failed = PgDictionary::make(graph, small);
        REQUIRE_FALSE(failed);
        CHECK(failed.error().code == Code::ResourceExceeded);
    }
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = PgDictionary::make(graph, limits, cancel.get_token());
    REQUIRE_FALSE(stopped);
    CHECK(stopped.error().code == Code::Cancelled);
    graph.width = 0;
    const auto invalid = PgDictionary::make(graph, limits);
    REQUIRE_FALSE(invalid);
    CHECK(invalid.error().code == Code::InvalidInput);
    REQUIRE(dictionary->data().graph.width == 1);
    verify_extensions(dictionary->data());
}
} // namespace
