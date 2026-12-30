#include "numeric/branch_rank.hpp"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <limits>

namespace {
using namespace uvlas::numeric;
using Q = boost::multiprecision::cpp_rational;
using Z = boost::multiprecision::cpp_int;
using E = ComparisonEntry;
using Matrix = std::array<E, 4>;
using Speed = std::array<E, 2>;
constexpr EigenStamp id{1, 2, 3, 4, 5, 6, 7, 8};
constexpr ComparisonLimits cap{16, 1 << 20, 100000, 4096};
template <class T>
void reject(const Result<T>& r, Code code) {
    REQUIRE_FALSE(r);
    REQUIRE(r.error().code == code);
}
// All 2x2 minors of [F_z F_U], independent of pivot order.
std::array<std::size_t, 2> ranks(const std::array<Q, 6>& v) {
    const auto& [a, b, c, d, u, w] = v;
    if (a * d != b * c)
        return {2, 2};
    const auto state = (a != 0 || b != 0 || c != 0 || d != 0) ? 1U : 0U;
    if (a * w != c * u || b * w != d * u)
        return {state, 2};
    return {state, (u != 0 || w != 0) ? 1U : state};
}
TEST_CASE("Exact ranks classify all ternary two-equation continuation systems", "[J1-D08][N4-07]") {
    for (unsigned code = 0; code < 729; ++code) {
        CAPTURE(code);
        std::array<Q, 6> a{};
        auto value = code;
        for (auto& x : a) {
            x = static_cast<int>(value % 3) - 1;
            value /= 3;
        }
        const auto [z, b] = ranks(a);
        const auto result = branch_rank(id, Matrix{{{a[0], 0}, {a[1], 0}, {a[2], 0}, {a[3], 0}}},
                                        Speed{{{a[4], 0}, {a[5], 0}}}, cap);
        REQUIRE(result);
        REQUIRE(result->state.lower == z);
        REQUIRE(result->state.upper == z);
        REQUIRE(result->augmented.lower == b);
        REQUIRE(result->augmented.upper == b);
        const auto kind = z == 2   ? BranchKind::Regular
                          : b == 2 ? BranchKind::FoldCandidate
                                   : BranchKind::MultipleDirections;
        REQUIRE(result->kind == kind);
    }
}
TEST_CASE("Interval pivots distinguish an actual nullspace from a possible turning point",
          "[J1-D08][N4-07]") {
    const Q tiny(1, Z(1) << 240);
    Matrix state{{{2, Q(1, 100)}, {0, 0}, {-1, Q(1, 8)}, {0, 0}}};
    Speed speed{{{0, tiny}, {1, tiny}}};
    auto result = branch_rank(id, state, speed, cap);
    REQUIRE(result);
    REQUIRE(result->kind == BranchKind::FoldCandidate);
    state[3].radius = tiny;
    result = branch_rank(id, state, speed, cap);
    REQUIRE(result);
    REQUIRE(result->kind == BranchKind::Unresolved);
    REQUIRE(result->augmented.lower == 2);
    REQUIRE(result->state.lower == 1);
    REQUIRE(result->state.upper == 2);
    for (unsigned mask = 0; mask < 64; ++mask) {
        std::array<Q, 6> v;
        for (unsigned i = 0; i < 6; ++i) {
            const auto& e = i < 4 ? state[i] : speed[i - 4];
            v[i] = e.center + (((mask >> i) & 1U) ? 1 : -1) * e.radius;
        }
        const auto [z, b] = ranks(v);
        REQUIRE(z >= result->state.lower);
        REQUIRE(z <= result->state.upper);
        REQUIRE(b >= result->augmented.lower);
        REQUIRE(b <= result->augmented.upper);
    }
    state[3] = {tiny, 0};
    result = branch_rank(id, state, speed, cap);
    REQUIRE(result);
    REQUIRE(result->kind == BranchKind::Regular);
    REQUIRE_FALSE(result->contraction);
    state[3] = {1, tiny};
    result = branch_rank(id, state, speed, cap);
    REQUIRE(result);
    REQUIRE(result->kind == BranchKind::Regular);
    REQUIRE(result->contraction);
    REQUIRE(*result->contraction < 1);
    state[3] = {};
    speed[1] = {0, tiny};
    result = branch_rank(id, state, speed, cap);
    REQUIRE(result);
    REQUIRE(result->kind == BranchKind::Unresolved);
    speed = {};
    result = branch_rank(id, state, speed, cap);
    REQUIRE(result);
    REQUIRE(result->kind == BranchKind::MultipleDirections);
}
TEST_CASE("Branch classification rejects omissions and respects resource failures",
          "[J1-D08][N4-08]") {
    Matrix state{};
    Speed speed{};
    reject(branch_rank(id, {}, speed, cap), Code::InvalidInput);
    reject(branch_rank(id, state, {}, cap), Code::InvalidInput);
    state[0].radius = -1;
    reject(branch_rank(id, state, speed, cap), Code::InvalidInput);
    state[0].radius = 0;
    speed[0].radius = -1;
    reject(branch_rank(id, state, speed, cap), Code::InvalidInput);
    speed = {};
    for (auto field : {&ComparisonLimits::actions, &ComparisonLimits::bytes,
                       &ComparisonLimits::input_bits, &ComparisonLimits::order}) {
        auto sparse = cap;
        sparse.*field = 0;
        reject(branch_rank(id, state, speed, sparse), Code::ResourceExceeded);
    }
    auto limited = cap;
    limited.bytes = 4096;
    reject(branch_rank(id, state, speed, limited), Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    reject(branch_rank(id, state, speed, cap, stop.get_token()), Code::Cancelled);
}
} // namespace
