#include "structure/pg_rank.hpp"
#include "structure/pg_rank_integer.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <utility>

namespace {
using namespace uvlas::structure;
using uvlas::numeric::Code;
using Q = Rational;
using Column = std::map<PgRow, Q>;
using Polygon = std::vector<PgPoint>;
constexpr PgLimits dictionary_budget{21, 933, 10000000, 1000000, 2000000000};
constexpr PgRankLimits budget{16, 1000, 1'000'000'000, 128, 4};
Polygon square() {
    return {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
}
PgGraph chart(unsigned n) {
    return {n, -Q(1, 3), Q(4, 5), Q(3, 20), {{{1, 1}, 1}, {{0, 2}, -Q(1, 2)}, {{3, 1}, Q(1, 7)}}};
}
void add_scaled(Column& a, const Column& b, const Q& weight) {
    for (const auto& [k, x] : b) {
        a[k] += weight * x;
        if (a[k] == 0)
            a.erase(k);
    }
}
Column combine(const std::vector<Column>& matrix, const PgMap& weights) {
    Column out;
    for (const auto& w : weights)
        add_scaled(out, matrix.at(w.column), w.weight);
    return out;
}
// Ordinary rational column elimination, with the first nonzero monomial
// pivot. No integer scaling, modular reduction or product pivot rows.
bool independent(std::map<PgRow, Column>& pivots, Column col) {
    while (!col.empty()) {
        const auto [key, coefficient] = *col.begin();
        auto it = pivots.find(key);
        if (it == pivots.end()) {
            for (auto& entry : col)
                entry.second /= coefficient;
            pivots.emplace(key, std::move(col));
            return true;
        }
        add_scaled(col, it->second, -coefficient);
    }
    return false;
}
void check(const PgDictionaryData& d, const PgRankData& rank, const std::vector<Q>& areas) {
    REQUIRE(rank.area == areas);
    const auto full = d.cells.front().columns.size();
    REQUIRE(rank.source.size() == full);
    std::vector<Column> raw(full), trace(full);
    const std::array fields{&PgColumn::r, &PgColumn::p, &PgColumn::c};
    for (unsigned i = 0; i < d.cells.size(); ++i) {
        const auto& cell = d.cells[i];
        for (unsigned j = 0; j < full; ++j)
            for (unsigned f = 0; f < 3; ++f) {
                for (const auto& [k, x] : cell.columns[j].*fields[f]) {
                    const auto field = static_cast<PgField>(f);
                    if (areas.at(i) > 0)
                        raw[j][{field, cell.s, cell.t, k}] = x;
                    if (cell.s == 0) {
                        const PgRow row{field, 0, cell.t, {0, k.second}};
                        trace[j][row] += x * (k.first % 2 == 0 ? 1 : -1);
                    }
                }
            }
    }
    REQUIRE(std::ranges::is_sorted(rank.rows));
    REQUIRE(rank.selected.size() == rank.basis.size());
    REQUIRE(rank.maps.size() == 33 + full + d.original_columns);
    REQUIRE(rank.coordinates.size() == rank.maps.size());
    std::vector<Column> basis(rank.selected.size());
    for (unsigned i = 0; i < basis.size(); ++i)
        for (const auto& w : rank.basis[i])
            basis[i][rank.rows.at(w.column)] = w.weight;
    std::map<PgRow, Column> pivots;
    unsigned selected = 0, quadratic = 0;
    for (unsigned j = 0; j < rank.maps.size(); ++j) {
        CAPTURE(j);
        PgMap expected;
        if (j < 30)
            expected = d.required.at(j);
        else if (j < 33)
            expected = d.translation.at(j - 30);
        else if (j < 33 + full)
            expected = {{j - 33, 1}};
        else {
            const auto source = static_cast<unsigned>(j - 33 - full);
            expected = {{source, 1}};
            for (const auto& w : d.extension.at(source))
                expected.push_back({w.column, -w.weight});
            REQUIRE(combine(trace, rank.maps[j]).empty());
        }
        REQUIRE(
            std::ranges::equal(expected, rank.maps[j], [](const PgWeight& a, const PgWeight& b) {
                return a.column == b.column && a.weight == b.weight;
            }));
        const auto target = combine(raw, expected);
        REQUIRE(combine(basis, rank.coordinates[j]) == target);
        if (j < 33 + full && independent(pivots, target)) {
            REQUIRE(rank.selected.at(selected) == j);
            REQUIRE(basis.at(selected) == target);
            if (target.begin()->first.field == PgField::C)
                ++quadratic;
            ++selected;
        }
        if (j == 32)
            REQUIRE(rank.required_rank == selected);
    }
    REQUIRE(selected == rank.selected.size());
    REQUIRE(quadratic == rank.quadratic_rank);
}
TEST_CASE("Active PG space and all maps agree with rational elimination",
          "[pg][SH-D03][SH-D05][SH-D07]") {
    for (const unsigned n : {1U, 2U, 4U}) {
        CAPTURE(n);
        const auto d = PgDictionary::make(chart(n), dictionary_budget);
        REQUIRE(d);
        const Q edge = 1 - Q(1, 2 * n);
        const Polygon domain =
            n == 1 ? square() : Polygon{{edge, edge}, {1, edge}, {1, 1}, {edge, 1}};
        const auto rank = PgRank::make(*d, domain, budget);
        REQUIRE(rank);
        std::vector<Q> areas(std::size_t{4} * n * n, n == 1 ? Q(1, 4) : Q(0));
        areas.back() = Q(1, 4 * n * n);
        check(d->data(), rank->data(), areas);
    }
}
TEST_CASE("PG positive area excludes contact and retains disconnected and tiny pieces",
          "[pg][SH-D07]") {
    const auto d = PgDictionary::make({1, 0, 1, 0, {}}, dictionary_budget);
    REQUIRE(d);
    const Q eighth(1, 8);
    Polygon u{
        {0, 0},          {1, 0},          {1, eighth},    {eighth, eighth}, {eighth, 3 * eighth},
        {1, 3 * eighth}, {1, 4 * eighth}, {0, 4 * eighth}};
    std::ranges::reverse(u);
    const auto rank = PgRank::make(*d, u, budget);
    REQUIRE(rank);
    check(d->data(), rank->data(), {Q(5, 32), 0, Q(1, 8), 0});
    const Q h(1, boost::multiprecision::cpp_int(1) << 180);
    const Polygon sliver{{1 - h, 1 - h}, {1, 1 - h}, {1, 1}};
    const auto thin = PgRank::make(*d, sliver, budget);
    REQUIRE(thin);
    check(d->data(), thin->data(), {0, 0, 0, h * h / 2});
}
TEST_CASE("PG rank retries denominator primes and respects exact work and cancellation",
          "[pg][N4-02][N4-08]") {
    const auto d = PgDictionary::make({1, Q(1, 2147483647), 1, 0, {}}, dictionary_budget);
    REQUIRE(d);
    const auto p = square();
    const auto rank = PgRank::make(*d, p, budget);
    REQUIRE(rank);
    REQUIRE(rank->data().prime == 2147483629U);
    auto limits = budget;
    limits.actions = rank->data().actions;
    REQUIRE(PgRank::make(*d, p, limits));
    --limits.actions;
    auto fails = [&](const Polygon& poly, PgRankLimits l, Code code,
                     const std::stop_token& stop = {}) {
        const auto value = PgRank::make(*d, poly, l, stop);
        REQUIRE_FALSE(value);
        REQUIRE(value.error().code == code);
    };
    fails(p, limits, Code::ResourceExceeded);
    const auto bytes = PgRank::denominator_bytes();
    fails(p, {16, 1000, budget.actions, 128, 4, bytes - 1}, Code::ResourceExceeded);
    const auto same = PgRank::make(*d, p, {16, 1000, budget.actions, 128, 4, bytes});
    REQUIRE(same);
    REQUIRE(same->data().selected == rank->data().selected);
    REQUIRE(same->data().actions == rank->data().actions);
    fails(p, {16, 1000, budget.actions, 128, 1}, Code::RankUnresolved);
    fails(p, {3, 1000, budget.actions, 128, 4}, Code::ResourceExceeded);
    fails(p, {16, 3, budget.actions, 128, 4}, Code::ResourceExceeded);
    fails({{0, 0}, {1, 1}, {0, 1}, {1, 0}}, budget, Code::GeometryInvalid);
    fails({{0, 0}, {1, 0}, {Q(1, 2), 0}, {0, 1}}, budget, Code::GeometryInvalid);
    fails({{0, 0}, {1, 0}, {2, 1}}, budget, Code::InvalidInput);
    std::stop_source cancel;
    cancel.request_stop();
    fails(p, budget, Code::Cancelled, cancel.get_token());
    REQUIRE(rank->data().domain == p);
}
TEST_CASE("A modular dependency cannot hide a missing row or borrow a later pivot",
          "[pg][SH-D05][N4-02]") {
    using namespace uvlas::structure::rank_detail;
    // Modulo p, column 1 appears to equal column 0. Over Q their
    // difference is (0,p). Column 2 can span it, but occurs too late.
    const Int p = 2147483647;
    Matrix input{{1, 1}, {1, 1}, {{{0, 1}}, {{0, 1}, {1, p}}}, 2};
    const std::stop_token stop;
    for (const bool later : {false, true}) {
        CAPTURE(later);
        if (later) {
            input.columns.push_back({{1, 1}});
            input.scale.push_back(1);
            ++input.selectable;
        }
        PgRankData out{};
        out.rows = {{PgField::R, 0, 0, {0, 0}}, {PgField::R, 0, 0, {1, 0}}};
        Work short_work{{16, 1000, budget.actions, 1, 1}, stop};
        REQUIRE_THROWS_AS(certify(input, out, short_work), Code);
        REQUIRE(out.basis.empty());
        Work work{budget, stop};
        certify(input, out, work);
        REQUIRE(out.prime == 2147483629U);
        REQUIRE(out.selected == std::vector<unsigned>{0, 1});
        if (later) {
            REQUIRE(out.coordinates[2].size() == 2);
            REQUIRE(out.coordinates[2][0].weight == -Q(1, 2147483647));
            REQUIRE(out.coordinates[2][1].weight == Q(1, 2147483647));
        }
    }
}
TEST_CASE("PG reuses a proved denominator only within budget and with exact rows",
          "[pg][SH-D05][N4-02][N4-08]") {
    using namespace uvlas::structure::rank_detail;
    // y=(1,1/1000,-70001/1000) in an integer row. At one digit the last
    // numerator exceeds sqrt(p/2), but D*y is exactly recoverable for D=1000.
    Matrix input{{1}, {1, 1, 1}, {{{0, 1000}}, {{0, 1}}, {{0, -70001}}}, 3};
    const std::stop_token stop;
    const auto bytes = PgRank::denominator_bytes();
    const auto run = [&](std::uint64_t capacity, std::uint64_t actions) {
        Work work{{16, 1000, actions, 1, 1, capacity}, stop};
        PgRankData out{};
        out.rows = {{PgField::R, 0, 0, {0, 0}}};
        certify(input, out, work);
        REQUIRE(out.selected == std::vector<unsigned>{0});
        REQUIRE(out.coordinates.size() == 3);
        for (std::size_t i = 0; i < 3; ++i) {
            REQUIRE(out.coordinates[i].size() == 1);
            const auto& entry = out.coordinates[i].front();
            REQUIRE(entry.column == 0);
            REQUIRE(entry.weight * 1000 == Q(input.columns[i].front().value));
        }
        return work.used;
    };
    const auto rejects = [&](std::uint64_t capacity, std::uint64_t actions, Code expected) {
        try {
            run(capacity, actions);
        } catch (Code code) {
            REQUIRE(code == expected);
            return;
        }
        FAIL("accepted invalid recovery");
    };
    REQUIRE(bytes > 1);
    rejects(bytes - 1, budget.actions, Code::ResourceExceeded);
    rejects(0, budget.actions, Code::RankUnresolved);
    const auto actions = run(bytes, budget.actions);
    REQUIRE(run(bytes, actions) == actions);
    rejects(bytes, actions - 1, Code::ResourceExceeded);
    // The same residue as the successful solve must fail the original row.
    input.columns.back().front().value -= 2147483647;
    rejects(bytes, budget.actions, Code::RankUnresolved);
}
TEST_CASE("PG rejects false coordinates before the provisional denominator overflows",
          "[pg][SH-D05][N4-02][N4-08]") {
    using namespace uvlas::structure::rank_detail;
    using Big = boost::multiprecision::cpp_int;
    // For p=2^31-1 and a=i*p^14, (1-a+a^2)(1+a)=1+a^3.
    // At digit 32 the integer 1-a+a^2 appears to be 1/(1+a).
    // At digit 64 the exact integer itself fits the recovery bound.
    const Big p14 = boost::multiprecision::pow(Big(2147483647), 14);
    const std::stop_token stop;
    for (unsigned count : {12U, 18U, 20U}) {
        CAPTURE(count);
        const bool true_fraction = count == 12;
        Matrix m{};
        PgRankData base{};
        Big lcm = 1, largest = 0;
        std::vector<Term> target;
        for (unsigned i = 0; i < count; ++i) {
            const Big a = p14 * (i + 1), den = 1 + a, num = 1 - a + a * a;
            lcm = boost::multiprecision::lcm(lcm, den);
            largest = num;
            m.row_scale.emplace_back(1);
            m.scale.emplace_back(1);
            m.columns.push_back({{i, true_fraction ? Int(den) : Int(1)}});
            target.push_back({i, true_fraction ? Int(1) : Int(num)});
            base.rows.push_back({PgField::R, 0, 0, {i, 0}});
        }
        m.selectable = count + 1;
        m.columns.push_back(target);
        m.scale.emplace_back(1);
        if (count == 20) {
            REQUIRE(lcm >= (Big(1) << 8192));
        } else {
            REQUIRE(lcm < (Big(1) << 8192));
            REQUIRE(lcm >= (Big(1) << 4096));
            if (!true_fraction)
                REQUIRE(lcm * largest >= (Big(1) << 8192));
        }
        Work work{{16, 1000, budget.actions, 64, 1, PgRank::denominator_bytes()}, stop};
        certify(m, base, work);
        REQUIRE(base.selected.size() == count);
        REQUIRE(base.digits == (true_fraction ? 32 : 64));
        const auto& result = base.coordinates.back();
        REQUIRE(result.size() == count);
        for (unsigned i = 0; i < count; ++i) {
            REQUIRE(result[i].column == i);
            REQUIRE(result[i].weight * Q(m.columns[i][0].value) == Q(target[i].value));
        }
    }
}
TEST_CASE("PG fixed integer overflow leaves the source intact", "[pg][N4-08]") {
    const Q x0(1, boost::multiprecision::cpp_int(1) << 1600);
    const auto d = PgDictionary::make({1, x0, 1, 0, {}}, dictionary_budget);
    REQUIRE(d);
    const auto rank = PgRank::make(*d, square(), budget);
    REQUIRE_FALSE(rank);
    REQUIRE(rank.error().code == Code::ResourceExceeded);
    REQUIRE(d->data().graph.x0 == x0);
}
} // namespace
