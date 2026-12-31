#include "numeric/subspace_angle.hpp"

#include <catch2/catch_test_macros.hpp>

namespace {
using namespace uvlas::numeric;
using Q = boost::multiprecision::cpp_rational;
using Row = MassField::Triple;
struct Mode {
    Row r, i, mr, mi;
    // Independent non-diagonal metric; after projection off e0,
    // e1-(1/2)e0 and e2 are orthogonal and have squared norm 3/2.
    static Row mass(const Row& v) {
        return {2 * v[0] + v[1], v[0] + 2 * v[1], 3 * v[2] / 2};
    }
    Mode(Row real, Row imag = {}) : r(real), i(imag), mr(mass(r)), mi(mass(i)) {}
    MassField field() const& {
        return {{&r, 1}, {&i, 1}, {&mr, 1}, {&mi, 1}};
    }
};
constexpr SubspaceLimits cap{{10, 100000}, 4096, 1ULL << 27};
constexpr auto degrees = AngularUnit::Degrees, radians = AngularUnit::Radians;
using A = AngleDecision;
TEST_CASE("Largest mass angle ignores complex recombination within a cluster",
          "[J1-D07][J1-D08][SH-D03]") {
    const Mode e0({1, 0, 0}), e1({0, 1, 0}), e2({0, 0, 1});
    const Mode mixed({1, 1, 0}, {0, 1, 0}), phase({}, {3, 0, 0});
    const Mode tilted({0, 1, 0}, {0, 0, 1});
    const std::array left{e0.field(), e1.field()}, same{mixed.field(), phase.field()},
        right{e0.field(), tilted.field()}, orthogonal{e0.field(), e2.field()};
    auto test = [&](const auto& basis, const Q& threshold, AngularUnit unit, A expected) {
        auto forward = subspace_angle(left, basis, {threshold, unit}, cap);
        auto reverse = subspace_angle(basis, left, {threshold, unit}, cap);
        REQUIRE(forward);
        REQUIRE(reverse);
        REQUIRE(*forward == expected);
        REQUIRE(*reverse == expected);
    };
    test(same, 0, degrees, A::Within);
    test(orthogonal, 89, degrees, A::Exceeds);
    test(orthogonal, 90, degrees, A::Within);
    test(orthogonal, 2, radians, A::Within);
    test(right, 0, radians, A::Exceeds);
    test(right, 30, degrees, A::Exceeds);
    test(right, 45, degrees, A::Within);
    test(right, 60, degrees, A::Within);
    test(right, 45 - Q(0x1p-110), degrees, A::Exceeds);
    test(right, 45 + Q(0x1p-110), degrees, A::Within);
    test(right, Q(78, 100), radians, A::Exceeds);
    test(right, Q(79, 100), radians, A::Within);
    // A decimal truncation of pi/4 lies inside the angular enclosure.
    using Z = boost::multiprecision::cpp_int;
    const Q near(Z("7853981633974483096156608458198757210492923498437764552437361480769541"),
                 boost::multiprecision::pow(Z(10), 70));
    test(right, near, radians, A::Unresolved);
    const std::array rank_one{phase.field(), e0.field()};
    test(rank_one, 90, degrees, A::RankDeficient);
}
TEST_CASE("Subspace tests reject incomplete clusters and exhausted arithmetic", "[J1-D07][N4-08]") {
    const Mode e({0, 1, 0});
    const std::array group{e.field()};
    const AngleLimit angle{1, radians};
    auto invalid = subspace_angle(group, group, {-1, degrees}, cap);
    REQUIRE_FALSE(invalid);
    REQUIRE(invalid.error().code == Code::InvalidInput);
    auto missing = subspace_angle(group, {}, angle, cap);
    REQUIRE_FALSE(missing);
    REQUIRE(missing.error().code == Code::EigenCoverageUnresolved);
    for (auto field : {0, 1, 2, 3}) {
        auto limited = cap;
        if (field == 0)
            limited.bits = 1;
        if (field == 1)
            limited.matrix_bytes = 1;
        if (field == 2)
            limited.search.roots = 0;
        if (field == 3)
            limited.search.actions = 1;
        const auto denied = subspace_angle(group, group, angle, limited);
        REQUIRE_FALSE(denied);
        REQUIRE(denied.error().code == Code::ResourceExceeded);
    }
    std::stop_source stop;
    stop.request_stop();
    auto cancelled = subspace_angle(group, group, angle, cap, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
}
TEST_CASE("Wide Gram entries preserve both sides of a known principal angle", "[J1-D07][N4-08]") {
    using Z = boost::multiprecision::cpp_int;
    // For identity mass these vectors have squared cosine
    // 1 / ((1+s^2)(1+t^2)). Both s and t are just above one.
    const Q u(1, Z(1) << 1700);
    const Row x{1, 1 + u, 0}, y{1, 0, 1 + 3 * u}, zero{};
    const auto field = [&](const Row& row) {
        return MassField{{&row, 1}, {&zero, 1}, {&row, 1}, {&zero, 1}};
    };
    const std::array left{field(x)}, right{field(y)};
    auto tight = cap;
    tight.matrix_bytes = 24 * (sizeof(Q) + 4096);
    const auto exhausted = subspace_angle(left, right, {45, degrees}, tight);
    REQUIRE_FALSE(exhausted);
    REQUIRE(exhausted.error().code == Code::ResourceExceeded);
    auto reference = cap;
    reference.bits = 16384;
    for (auto angle : {45, 60, 75}) {
        const auto exact = subspace_angle(left, right, {angle, degrees}, reference);
        REQUIRE(exact);
        REQUIRE(*exact == (angle == 75 ? A::Within : A::Exceeds));
        for (bool reverse : {false, true}) {
            const auto result = subspace_angle(reverse ? right : left, reverse ? left : right,
                                               {angle, degrees}, cap);
            // At 60 degrees the separation is below the dyadic enclosure.
            // Neither a small rounding error nor the budget proves a pass.
            if (angle == 60) {
                REQUIRE_FALSE(result);
                REQUIRE(result.error().code == Code::ResourceExceeded);
            } else {
                REQUIRE(result);
                REQUIRE(*result == *exact);
            }
        }
    }
    const auto same = subspace_angle(left, left, {0, degrees}, cap);
    REQUIRE(same);
    REQUIRE(*same == A::Within);
}
TEST_CASE("Optional Gram enclosure cannot reject an exact orthogonal decision", "[J1-D07][N4-08]") {
    using Z = boost::multiprecision::cpp_int;
    const Row x{1, Q(1, Z(1) << 1700), 0}, y{0, 0, 1}, zero{};
    const std::array left{MassField{{&x, 1}, {&zero, 1}, {&x, 1}, {&zero, 1}}};
    const std::array right{MassField{{&y, 1}, {&zero, 1}, {&y, 1}, {&zero, 1}}};
    for (auto k : {1600, 1750, 1800, 1820}) {
        const AngleLimit angle{Q(1, Z(1) << k), radians};
        for (auto entries : {24U, 56U}) {
            CAPTURE(k, entries);
            auto budget = cap;
            budget.matrix_bytes = entries * (sizeof(Q) + 4096);
            const auto answer = subspace_angle(left, right, angle, budget);
            REQUIRE(answer);
            REQUIRE(*answer == A::Exceeds);
        }
    }
}
} // namespace
