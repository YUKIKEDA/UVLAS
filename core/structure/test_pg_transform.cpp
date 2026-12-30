#include "structure/pg_initial.hpp"
#include "structure/pg_transform.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <map>
#include <utility>

namespace {
using namespace uvlas::structure;
using uvlas::numeric::Code;
using Q = Rational;
using Z = boost::multiprecision::cpp_int;
using Column = std::map<unsigned, Q>;
PgRank&& transfer_on_success(PgRank& rank) noexcept {
    return std::move(rank);
}
constexpr PgTransformLimits budget{1'000'000'000, 10'000'000'000};
constexpr PgLimits dictionary_budget{21, 933, 10'000'000, 1'000'000, 2'000'000'000};

PgDictionary dictionary() {
    auto d = PgDictionary::make(
        {1, -Q(1, 3), Q(4, 5), Q(3, 20), {{{1, 1}, 1}, {{0, 2}, -Q(1, 2)}, {{3, 1}, Q(1, 7)}}},
        dictionary_budget);
    REQUIRE(d);
    return std::move(*d);
}
PgRank select(const PgDictionary& d) {
    const std::array<PgPoint, 4> domain{{{0, 0}, {Q(1, 2), 0}, {Q(1, 2), Q(1, 2)}, {0, Q(1, 2)}}};
    auto rank = PgRank::make(d, domain, {4, 4, 1'000'000'000, 128, 4});
    REQUIRE(rank);
    REQUIRE(rank->data().required_rank >= 3);
    REQUIRE(rank->data().selected.size() > rank->data().required_rank);
    return std::move(*rank);
}
struct Identity {
    std::vector<PgBound> gram;
    std::vector<PgUnit> candidate;
    Identity(const PgRank& rank, unsigned gb, unsigned tb) {
        const PgUnit g = PgUnit(1) << gb;
        for (std::size_t j = 0; j < rank.data().selected.size(); ++j) {
            gram.insert(gram.end(), j, PgBound{0, 0});
            gram.push_back({g, g});
            candidate.insert(candidate.end(), j, 0);
            candidate.push_back(PgUnit(1) << tb);
        }
    }
};
Column sparse(const PgMap& values) {
    Column result;
    for (const auto& [i, v] : values) {
        REQUIRE(v != 0);
        REQUIRE(result.emplace(i, v).second);
    }
    return result;
}
void add(Column& target, const Column& source, const Q& coefficient) {
    if (coefficient == 0)
        return;
    for (const auto& [i, x] : source) {
        target[i] += coefficient * x;
        if (target.at(i) == 0)
            target.erase(i);
    }
}
Q entry(const Column& c, unsigned i) {
    const auto it = c.find(i);
    return it == c.end() ? Q(0) : it->second;
}
// Independent polynomial reconstruction on the only active cell. Read
// R, P and C directly from the raw dictionary, bypassing B and W.
Column original(const PgDictionaryData& d, const PgRankData& rank, unsigned k) {
    const auto& map = k < 30 ? d.required.at(k) : d.translation.at(k - 30);
    const std::array fields{&PgColumn::r, &PgColumn::p, &PgColumn::c};
    Column out;
    for (const auto& w : map) {
        const auto& col = d.cells.front().columns.at(w.column);
        for (unsigned f = 0; f < 3; ++f)
            for (const auto& [powers, x] : col.*fields.at(f)) {
                const PgRow row{static_cast<PgField>(f), 0, 0, powers};
                const auto it = std::ranges::lower_bound(rank.rows, row);
                REQUIRE(it != rank.rows.end());
                REQUIRE(*it == row);
                const auto i = static_cast<unsigned>(it - rank.rows.begin());
                out[i] += w.weight * x;
                if (out.at(i) == 0)
                    out.erase(i);
            }
    }
    return out;
}
void verify(const PgDictionaryData& d, const PgTransform& t) {
    const auto& b = t.basis();
    const auto r = static_cast<unsigned>(b.selected.size());
    // R = [2 1 -1; 0 1 1/2; 0 0 1/2] plus the identity.
    // Its inverse has rows (1/2,-1/2,3/2), (0,1,-1), (0,0,2).
    std::vector<Column> cols;
    for (unsigned j = 0; j < r; ++j) {
        const auto actual = t.column(j);
        REQUIRE(actual);
        cols.push_back(sparse(*actual));
        Column want;
        if (j == 0)
            add(want, sparse(b.basis[0]), Q(1, 2));
        else if (j == 1) {
            add(want, sparse(b.basis[0]), -Q(1, 2));
            add(want, sparse(b.basis[1]), 1);
        } else if (j == 2) {
            add(want, sparse(b.basis[0]), Q(3, 2));
            add(want, sparse(b.basis[1]), -1);
            add(want, sparse(b.basis[2]), 2);
        } else
            want = sparse(b.basis[j]);
        REQUIRE(cols.back() == want);
    }
    for (unsigned k = 0; k < 33; ++k) {
        CAPTURE(k);
        const auto actual = t.required(k);
        REQUIRE(actual);
        const auto coords = sparse(*actual);
        const auto w = sparse(b.coordinates.at(k));
        REQUIRE(entry(coords, 0) == 2 * entry(w, 0) + entry(w, 1) - entry(w, 2));
        REQUIRE(entry(coords, 1) == entry(w, 1) + entry(w, 2) / 2);
        REQUIRE(entry(coords, 2) == entry(w, 2) / 2);
        for (unsigned i = 3; i < r; ++i)
            REQUIRE(entry(coords, i) == entry(w, i));
        Column rebuilt;
        for (const auto& [i, x] : coords) {
            REQUIRE(i < b.required_rank);
            add(rebuilt, cols.at(i), x);
        }
        REQUIRE(rebuilt == original(d, b, k));
    }
    const auto bad_col = t.column(r);
    REQUIRE_FALSE(bad_col);
    REQUIRE(bad_col.error().code == Code::InvalidInput);
    const auto bad_field = t.required(33);
    REQUIRE_FALSE(bad_field);
    REQUIRE(bad_field.error().code == Code::InvalidInput);
}
TEST_CASE("PG transform preserves the selected basis and all 33 fields on separate grids",
          "[pg][SH-D03]") {
    const auto d = dictionary();
    auto rank = select(d);
    Identity m(rank, 2, 1);
    // Packed R^t R with both signs off the diagonal.
    const std::array gram{16, 8, 8, -8, -2, 6};
    const std::array inverse{1, -1, 2, 3, -2, 4};
    for (std::size_t i = 0; i < gram.size(); ++i) {
        m.gram[i] = {gram[i], gram[i]};
        m.candidate[i] = inverse[i];
    }
    const auto generated =
        PgTransform::generate(transfer_on_success(rank), m.gram, 2, 96, 1, budget);
    REQUIRE(generated);
    REQUIRE(generated->bits() == 1);
    REQUIRE(std::ranges::equal(generated->units(), m.candidate));
    const auto given = PgTransform::certify(select(d), m.gram, 2, m.candidate, 1, budget);
    REQUIRE(given);
    m.candidate.front() = 0;
    m.gram.front() = {0, 0};
    REQUIRE(std::ranges::equal(given->units(), generated->units()));
    verify(d.data(), *generated);
}
TEST_CASE("PG initial fields on a clipped curved patch recover all 33 dictionary maps",
          "[pg][FD-08][SH-D03]") {
    const auto d = dictionary();
    auto rank = select(d);
    Identity m(rank, 2, 1);
    const auto t =
        PgTransform::certify(transfer_on_success(rank), m.gram, 2, m.candidate, 1, budget);
    REQUIRE(t);
    constexpr PgTraceLimits cap{10000, 1000000, 10'000'000'000, 2'000'000'000, 32768};
    const auto& b = t->basis();
    constexpr std::array fields{&PgPolynomialField::r, &PgPolynomialField::p,
                                &PgPolynomialField::c};
    for (unsigned k = 0; k < 33; ++k) {
        CAPTURE(k);
        PgCellField cell{0, 0, {}};
        for (const auto& [i, x] : original(d.data(), b, k)) {
            const auto& row = b.rows.at(i);
            (cell.field.*fields.at(static_cast<unsigned>(row.field)))
                .push_back({row.power, {0, x, 0}});
        }
        std::vector<PgCellField> local{cell};
        const auto result = initial_increment(*t, PgPolynomialField{}, local, cap);
        REQUIRE(result);
        const auto coords = t->required(k);
        REQUIRE(coords);
        PgValues want(b.selected.size());
        for (const auto& term : *coords)
            want.at(term.column)[1] = term.weight;
        REQUIRE(result->velocity == want);
        REQUIRE(result->displacement == PgValues(want.size()));
        local.push_back({0, 1, {}});
        const auto extra = initial_increment(*t, PgPolynomialField{}, local, cap);
        REQUIRE_FALSE(extra);
        REQUIRE(extra.error().code == Code::InvalidInput);
    }
}
TEST_CASE("PG interval congruence uses both row sums and the exact decimal threshold",
          "[pg][SH-D03][N4-02]") {
    const auto d = dictionary();
    auto rank = select(d);
    Identity m(rank, 100, 0);
    const PgUnit threshold = PgUnit((Z(1) << 100) / Z("100000000000000000000"));
    const auto check = [&] {
        const auto result =
            PgTransform::certify(transfer_on_success(rank), m.gram, 100, m.candidate, 0, budget);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::PrecisionUnresolved);
        REQUIRE_FALSE(rank.data().selected.empty());
    };
    m.gram[1] = {-threshold - 1, threshold + 1};
    check();
    // The midpoint gives exactly I; the original endpoints still fail.
    const auto generated =
        PgTransform::generate(transfer_on_success(rank), m.gram, 100, 90, 80, budget);
    REQUIRE_FALSE(generated);
    REQUIRE(generated.error().code == Code::PrecisionUnresolved);
    // Each entry is small enough. Only the middle row sees both.
    const PgUnit unit = PgUnit(1) << 33;
    m.gram[1] = {-unit, 0};
    m.gram[4] = {0, unit};
    check();
    m.gram[4] = {0, 0};
    m.gram[1] = {-threshold, threshold};
    REQUIRE(PgTransform::certify(transfer_on_success(rank), m.gram, 100, m.candidate, 0, budget));
}
TEST_CASE("PG factor and candidate ties round to even independently", "[pg][SH-D03][N4-02]") {
    const auto d = dictionary();
    for (const unsigned f : {80U, 96U})
        for (const unsigned odd : {1U, 3U}) {
            CAPTURE(f, odd);
            auto rank = select(d);
            const auto t = f == 80 ? 96U : 80U;
            Identity m(rank, 162, t);
            // R01 = odd / 2^81. R11=1 before either rounding step.
            const PgUnit off = PgUnit(odd) << 81;
            m.gram[1] = {off, off};
            m.gram[2].lo += odd * odd;
            m.gram[2].hi = m.gram[2].lo;
            const auto result =
                PgTransform::generate(transfer_on_success(rank), m.gram, 162, f, t, budget);
            REQUIRE(result);
            const PgUnit expected = odd == 1 ? PgUnit(0) : -(PgUnit(2) << (t - 80));
            REQUIRE(result->units()[1] == expected);
        }
}
TEST_CASE("PG interval and candidate failures preserve the rank owner", "[pg][SH-D03][N4-08]") {
    const auto d = dictionary();
    auto rank = select(d);
    const auto selected = rank.data().selected;
    Identity m(rank, 0, 0);
    const auto reject = [&](Code code, std::span<const PgBound> g, std::span<const PgUnit> t,
                            unsigned gb, unsigned tb, PgTransformLimits limits = budget,
                            const std::stop_token& stop = {}) {
        const auto result =
            PgTransform::certify(transfer_on_success(rank), g, gb, t, tb, limits, stop);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
        REQUIRE(rank.data().selected == selected);
    };
    reject(Code::InvalidInput, std::span(m.gram).subspan(1), m.candidate, 0, 0);
    reject(Code::InvalidInput, m.gram, std::span(m.candidate).subspan(1), 0, 0);
    m.gram[1] = {1, -1};
    reject(Code::InvalidInput, m.gram, m.candidate, 0, 0);
    m.gram[1] = {0, 0};
    m.candidate[2] = -1;
    reject(Code::RankUnresolved, m.gram, m.candidate, 0, 0);
    m.candidate[2] = 0;
    reject(Code::RankUnresolved, m.gram, m.candidate, 0, 0);
    m.candidate[2] = 1;
    m.candidate[1] = -1;
    reject(Code::PrecisionUnresolved, m.gram, m.candidate, 0, 0);
    m.candidate[1] = 0;
    reject(Code::ResourceExceeded, m.gram, m.candidate, 1536, 0);
    reject(Code::ResourceExceeded, m.gram, m.candidate, 0, 1536);
    reject(Code::ResourceExceeded, m.gram, m.candidate, 0, 0, {0, budget.actions});
    reject(Code::ResourceExceeded, m.gram, m.candidate, 0, 0, {budget.bytes, 0});
    std::stop_source cancel;
    cancel.request_stop();
    reject(Code::Cancelled, m.gram, m.candidate, 0, 0, budget, cancel.get_token());
    const auto generate = [&](Code code, unsigned f, PgTransformLimits limits = budget,
                              const std::stop_token& stop = {}) {
        const auto result =
            PgTransform::generate(transfer_on_success(rank), m.gram, 0, f, 0, limits, stop);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
        REQUIRE(rank.data().selected == selected);
    };
    generate(Code::ResourceExceeded, 1536);
    generate(Code::ResourceExceeded, 72, {0, budget.actions});
    generate(Code::ResourceExceeded, 72, {budget.bytes, 0});
    generate(Code::Cancelled, 72, budget, cancel.get_token());
    m.gram[0] = {-1, -1};
    generate(Code::PrecisionUnresolved, 72);
    m.gram[0] = {4, 4};
    generate(Code::RankUnresolved, 72); // inverse diagonal 1/2 rounds to even zero
    m.gram[0] = {2, 2};
    generate(Code::PrecisionUnresolved, 2);
    const auto refined =
        PgTransform::generate(transfer_on_success(rank), m.gram, 0, 112, 96, budget);
    REQUIRE(refined);
    const Z v(refined->units()[0]);
    // 1/sqrt(2) rounded on the output grid, checked by squaring
    // adjacent half-integers rather than reproducing the factorization.
    REQUIRE((2 * v - 1) * (2 * v - 1) < (Z(1) << 193));
    REQUIRE((2 * v + 1) * (2 * v + 1) > (Z(1) << 193));
}
TEST_CASE("Negative transform entries reverse both interval products", "[pg][SH-D03]") {
    const auto d = dictionary();
    auto rank = select(d);
    // M = [1,1;1,2], T = [1,-1;0,1]. Equal independent radii h
    // on the first block give row sums 3h and 6h. At h=2^-69 only
    // the second one exceeds 10^-20. Missing either reversal hides it.
    Identity m(rank, 69, 0);
    const PgUnit one = PgUnit(1) << 69;
    m.gram[0] = {one - 1, one + 1};
    m.gram[1] = m.gram[0];
    m.gram[2] = {2 * one - 1, 2 * one + 1};
    m.candidate[1] = -1;
    const auto rejected =
        PgTransform::certify(transfer_on_success(rank), m.gram, 69, m.candidate, 0, budget);
    REQUIRE_FALSE(rejected);
    REQUIRE(rejected.error().code == Code::PrecisionUnresolved);
    m.gram[2] = {2 * one, 2 * one};
    // Removing the last radius leaves at most 5h in that row.
    REQUIRE(PgTransform::certify(transfer_on_success(rank), m.gram, 69, m.candidate, 0, budget));
}
TEST_CASE("PG identity on the maximum legal grids remains representable", "[pg][N4-08]") {
    const auto d = dictionary();
    auto rank = select(d);
    const Identity m(rank, 1535, 1535);
    const auto r =
        PgTransform::generate(transfer_on_success(rank), m.gram, 1535, 1535, 1535, budget);
    REQUIRE(r);
    REQUIRE(std::ranges::equal(r->units(), m.candidate));
}
} // namespace
