#include "numeric/verified_comparison.hpp"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <chrono>
#include <iostream>
#include <limits>
#include <string>

namespace {
using namespace uvlas::numeric;
using Q = boost::multiprecision::cpp_rational;
using Z = boost::multiprecision::cpp_int;
using Entry = ComparisonEntry;
using Check = VerifiedComparison;
constexpr EigenStamp stamp{1, 2, 3, 4, 5, 6, 7, 8};
constexpr ComparisonLimits cap{236, 64 * 1024 * 1024, 100000000, 4096};
template <class T>
void denied(const Result<T>& result, Code reason) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == reason);
}
TEST_CASE("One frozen comparison encloses independent right actions at every corner",
          "[N4-07][J1-D05]") {
    const Q w(1, 64);
    const std::array<Entry, 4> base{{{1, w}, {3, w}, {2, w}, {-1, w}}};
    auto a = base;
    const auto op = Check::prepare(stamp, 2, a, cap);
    REQUIRE(op);
    a = {};
    REQUIRE(op->contraction() > 0);
    REQUIRE(op->contraction() < 1);
    const Q low(1, Z(1) << 60);
    using Column = std::array<Entry, 2>;
    for (const auto& c : {Column{{{1 + low, w}, {-2, w}}}, Column{{{3, w}, {low, w}}}, Column{}}) {
        const auto bound = op->bound(stamp, c, cap);
        REQUIRE(bound);
        REQUIRE(bound->absolute.size() == 2);
        for (unsigned mask = 0; mask < 64; ++mask) {
            std::array<Q, 6> x;
            for (unsigned i = 0; i < 6; ++i) {
                const auto& e = i < 4 ? base[i] : c[i - 4];
                x[i] = e.center + ((mask >> i) & 1U ? 1 : -1) * e.radius;
            }
            const auto& [p, q, r, s, u, v] = x;
            const Q det = p * s - q * r;
            REQUIRE(bool(abs((u * s - q * v) / det) <= bound->absolute[0]));
            REQUIRE(bool(abs((p * v - r * u) / det) <= bound->absolute[1]));
        }
    }
}
TEST_CASE("Physical residuals retain low words and widen non-grid centers and half-widths",
          "[N4-07]") {
    const Entry a{1, 0};
    const auto op = Check::prepare(stamp, 1, {&a, 1}, cap);
    REQUIRE(op);
    REQUIRE(op->contraction() == 0);
    const Q low(1, Z(1) << 60), gap(1, Z(1) << 200), grid(1, Z(1) << 192);
    auto single = [&](Entry c, Q expected) {
        const auto out = op->bound(stamp, {&c, 1}, cap);
        REQUIRE(out);
        REQUIRE(out->absolute.at(0) == expected);
    };
    single({-1 - low, 0}, 1 + low);
    single({-gap, 0}, 2 * grid);
    single({0, gap}, grid);
    single({gap, 0}, grid);
    single({0, 0}, 0);
}
TEST_CASE("Reuse rejects stale bindings, singular intervals, exhausted quotas and overflow",
          "[N4-07][N4-08]") {
    std::array<Entry, 1> a{{{1, 0}}};
    auto op = Check::prepare(stamp, 1, a, cap);
    REQUIRE(op);
    auto out = op->bound(stamp, a, cap);
    REQUIRE(out);
    for (auto field : {&EigenStamp::model, &EigenStamp::trial, &EigenStamp::generation,
                       &EigenStamp::layout, &EigenStamp::scales, &EigenStamp::precision,
                       &EigenStamp::transform, &EigenStamp::backend}) {
        auto stale = stamp;
        ++(stale.*field);
        denied(op->bound(stale, a, cap), Code::StaleGeneration);
    }
    for (auto field : {&ComparisonLimits::bytes, &ComparisonLimits::actions,
                       &ComparisonLimits::order, &ComparisonLimits::input_bits}) {
        ComparisonLimits build{1, op->preparation_bytes(), op->preparation_actions(), 1},
            apply{1, out->bytes, out->actions, 1};
        REQUIRE(Check::prepare(stamp, 1, a, build));
        REQUIRE(op->bound(stamp, a, apply));
        --(build.*field);
        --(apply.*field);
        denied(Check::prepare(stamp, 1, a, build), Code::ResourceExceeded);
        denied(op->bound(stamp, a, apply), Code::ResourceExceeded);
    }
    std::stop_source stop;
    stop.request_stop();
    denied(Check::prepare(stamp, 1, a, cap, stop.get_token()), Code::Cancelled);
    denied(op->bound(stamp, a, cap, stop.get_token()), Code::Cancelled);
    auto clock =
        ExecutionBudget::start(ExecutionBudget::Clock::now() - std::chrono::seconds(1), {1, 10});
    REQUIRE(clock);
    denied(Check::prepare(stamp, 1, a, cap, {}, &*clock), Code::ResourceExceeded);
    denied(op->bound(stamp, a, cap, {}, &*clock), Code::ResourceExceeded);
    auto big = cap;
    big.order = std::numeric_limits<std::size_t>::max();
    denied(Check::prepare(stamp, std::numeric_limits<std::size_t>::max(), a, big),
           Code::ResourceExceeded);
    denied(Check::prepare(stamp, 0, {}, cap), Code::InvalidInput);
    denied(Check::prepare(stamp, 1, {}, cap), Code::InvalidInput);
    denied(op->bound(stamp, {}, cap), Code::InvalidInput);
    a[0] = {1, -1};
    denied(Check::prepare(stamp, 1, a, cap), Code::InvalidInput);
    denied(op->bound(stamp, a, cap), Code::InvalidInput);
    a[0] = {1, 1};
    denied(Check::prepare(stamp, 1, a, cap), Code::PrecisionUnresolved);
    a[0] = {0, 0};
    denied(Check::prepare(stamp, 1, a, cap), Code::RankUnresolved);
    a[0] = {Z(1) << 1100, 0};
    denied(Check::prepare(stamp, 1, a, cap), Code::PrecisionUnresolved);
    a[0] = {Z(1) << 500, 0};
    denied(op->bound(stamp, a, cap), Code::PrecisionUnresolved);
    a[0] = {-3, 0};
    REQUIRE(op->bound(stamp, a, cap));
}
TEST_CASE("Outward column ingestion matches full preparation without retaining a borrowed column",
          "[N4-07][N4-08]") {
    const Q bit(1, Z(1) << 211);
    const std::array<Entry, 4> a{{{-Q(1, 3), bit}, {2, 0}, {Q(4, 7), Q(1, 100)}, {-5 - bit, 0}}};
    const std::array<Entry, 2> c{{{1, bit}, {-bit, 0}}};
    const auto plan = comparison_plan(2);
    REQUIRE(plan);
    REQUIRE(plan->column_bytes == plan->retained_bytes);
    REQUIRE(plan->preparation_bytes == 2 * plan->column_bytes);
    REQUIRE(plan->bound_bytes > plan->retained_bytes);
    REQUIRE(plan->preparation_actions == 44);
    REQUIRE(plan->bound_actions == 26);
    const auto whole = Check::prepare(stamp, 2, a, cap);
    REQUIRE(whole);
    auto build = ComparisonColumns::start(
        stamp, 2, {2, plan->preparation_bytes, plan->preparation_actions, 214});
    REQUIRE(build);
    std::array<Entry, 2> col{{a[0], a[2]}};
    REQUIRE(build->append(0, col));
    col = {a[1], a[3]};
    REQUIRE(build->append(1, col));
    col = {};
    auto op = std::move(*build).finish();
    REQUIRE(op);
    REQUIRE(op->contraction() == whole->contraction());
    REQUIRE(op->preparation_bytes() == plan->preparation_bytes);
    REQUIRE(op->preparation_actions() == plan->preparation_actions);
    const auto expected = whole->bound(stamp, c, cap);
    const auto got = op->bound(stamp, c, {2, plan->bound_bytes, plan->bound_actions, 212});
    REQUIRE(expected);
    REQUIRE(got);
    REQUIRE(got->absolute == expected->absolute);
    REQUIRE(got->bytes == plan->bound_bytes);
    REQUIRE(got->actions == plan->bound_actions);
    denied(std::move(*build).finish(), Code::InvalidInput);
    denied(build->append(0, col), Code::InvalidInput);
}
TEST_CASE("Only complete ordered assemblies can publish a verified comparison", "[N4-07][N4-08]") {
    denied(comparison_plan(0), Code::InvalidInput);
    denied(comparison_plan(std::numeric_limits<std::size_t>::max()), Code::ResourceExceeded);
    denied(comparison_plan(std::size_t(1) << 28), Code::ResourceExceeded);
    const auto plan = comparison_plan(2);
    REQUIRE(plan);
    denied(ComparisonColumns::start(stamp, 2, {2, plan->preparation_bytes - 1, 44, 8}),
           Code::ResourceExceeded);
    denied(ComparisonColumns::start(stamp, 2, {2, plan->preparation_bytes, 35, 8}),
           Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    denied(ComparisonColumns::start(stamp, 2, cap, stop.get_token()), Code::Cancelled);
    const std::array<Entry, 2> a{{{1, 0}, {2, 0}}}, b{{{2, 0}, {1, 0}}};
    auto start = [&] { return ComparisonColumns::start(stamp, 2, cap); };
    auto columns = start();
    REQUIRE(columns);
    denied(columns->append(1, b), Code::InvalidInput);
    columns = start();
    REQUIRE(columns->append(0, a));
    denied(columns->append(0, a), Code::InvalidInput);
    columns = start();
    denied(columns->append(0, {}), Code::InvalidInput);
    columns = start();
    REQUIRE(columns->append(0, a));
    denied(std::move(*columns).finish(), Code::InvalidInput);
    columns = start();
    denied(columns->append(0, a, stop.get_token()), Code::Cancelled);
    columns = start();
    auto bad = a;
    bad[1].radius = -1;
    denied(columns->append(0, bad), Code::InvalidInput);
    denied(columns->append(0, a), Code::InvalidInput);
    columns = start();
    REQUIRE(columns->append(0, a));
    REQUIRE(columns->append(1, b));
    auto moved = std::move(*columns);
    denied(std::move(*columns).finish(), Code::InvalidInput);
    denied(std::move(moved).finish(stop.get_token()), Code::Cancelled);
    columns = ComparisonColumns::start(stamp, 2, {2, plan->preparation_bytes, 43, 8});
    REQUIRE(columns);
    REQUIRE(columns->append(0, a));
    REQUIRE(columns->append(1, b));
    denied(std::move(*columns).finish(), Code::ResourceExceeded);
}
TEST_CASE("Stream raw rational columns with mapped widths from a physical replay",
          "[.column-replay][J1-D05][N4-07]") {
    using Clock = std::chrono::steady_clock;
    std::size_t n{};
    REQUIRE(bool(std::cin >> n));
    REQUIRE((n == 229 || n == 236));
    auto read = []() {
        std::string token;
        if (!(std::cin >> token))
            throw std::runtime_error("truncated column");
        return Q(token);
    };
    const Z unit = Z(1) << 192, square = unit * unit;
    const Q expected = read() / square;
    const auto plan = comparison_plan(n);
    REQUIRE(plan);
    const ComparisonLimits limits{n, plan->preparation_bytes, plan->preparation_actions, 32768};
    auto builder = ComparisonColumns::start(stamp, n, limits);
    REQUIRE(builder);
    Clock::duration elapsed{};
    {
        std::vector<Entry> column(n);
        for (std::size_t j = 0; j < n; ++j) {
            CAPTURE(j);
            for (auto& entry : column)
                entry = {read(), read()};
            const auto start = Clock::now();
            const auto ok = builder->append(j, column);
            elapsed += Clock::now() - start;
            REQUIRE(ok);
        }
    }
    const auto start = Clock::now();
    const auto op = std::move(*builder).finish();
    const auto end = Clock::now();
    REQUIRE(op);
    REQUIRE(op->contraction() == expected);
    REQUIRE(op->preparation_bytes() == plan->preparation_bytes);
    REQUIRE(op->preparation_actions() <= plan->preparation_actions);
    std::cout << "column " << n << " " << plan->column_bytes << " " << op->preparation_bytes()
              << " " << op->preparation_actions() << " " << plan->preparation_actions << " "
              << std::chrono::duration<double>(elapsed).count() << " "
              << std::chrono::duration<double>(end - start).count() << " s\n";
    std::vector<Entry> residual(n);
    std::vector<Q> v(n);
    for (std::size_t i = 0; i < n; ++i) {
        residual[i] = {read() / unit, read() / unit};
        v[i] = read() / square;
    }
    std::string extra;
    REQUIRE_FALSE(std::cin >> extra);
    const auto out = op->bound(stamp, residual, {n, plan->bound_bytes, plan->bound_actions, 32768});
    REQUIRE(out);
    REQUIRE(out->bytes == plan->bound_bytes);
    REQUIRE(out->actions == plan->bound_actions);
    for (std::size_t i = 0; i < n; ++i)
        REQUIRE(out->absolute.at(i) == v[i]);
}
TEST_CASE("Replay every physical comparison row against independent integer arithmetic",
          "[.comparison-replay][N4-07][J1-D05]") {
    using Clock = std::chrono::steady_clock;
    const Z unit = Z(1) << 192, square = unit * unit;
    std::size_t n{};
    REQUIRE(bool(std::cin >> n));
    REQUIRE((n == 229 || n == 236));
    auto read = [](const Z& scale) {
        std::string token;
        if (!(std::cin >> token))
            throw std::runtime_error("truncated replay");
        return Q(Z(token), scale);
    };
    const Q ratio = read(square);
    std::vector<Entry> a(n * n), c(n);
    std::vector<Q> expected(n);
    for (auto& e : a)
        e = {read(unit), read(unit)};
    for (std::size_t i = 0; i < n; ++i) {
        c[i] = {read(unit), read(unit)};
        expected[i] = read(square);
    }
    std::string extra;
    REQUIRE_FALSE(std::cin >> extra);
    const auto start = Clock::now();
    const auto op = Check::prepare(stamp, n, a, cap);
    const auto built = Clock::now();
    REQUIRE(op);
    REQUIRE(op->contraction() == ratio);
    std::cout << "prepare " << n << " " << op->preparation_bytes() << " "
              << op->preparation_actions() << " "
              << std::chrono::duration<double>(built - start).count() << " s\n";
    for (int pass = 0; pass < 2; ++pass) {
        const auto began = Clock::now();
        const auto result = op->bound(stamp, c, cap);
        const auto end = Clock::now();
        REQUIRE(result);
        REQUIRE(result->absolute.size() == n);
        for (std::size_t i = 0; i < n; ++i) {
            REQUIRE(result->absolute[i] == expected[i]);
            c[i].center = -c[i].center;
        }
        std::cout << "bound " << result->bytes << " " << result->actions << " "
                  << std::chrono::duration<double>(end - began).count() << " s\n";
    }
}
} // namespace
