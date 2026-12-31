#include "io/flutter_conjugates.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <limits>

namespace {
using namespace uvlas::io;
namespace num = uvlas::numeric;
using num::Code;
using Roots = std::vector<CheckedMode>;
constexpr uvlas::structure::PgTraceLimits limits{10, 100, 10000000, 100000, 8192};

CheckedMode mode(double imag) {
    CheckedMode m{};
    auto& p = m.pair;
    p.side = num::PairSide::Right;
    p.multiplier = 1;
    p.eigenvalue = {{-1., 0x1p-61}, {0., imag}};
    p.vector.resize(3);
    p.diagonal = {1., 2., 3.};
    // Positive vector [0, 1+i, 2-i]. The other is 2i times its
    // conjugate, [0, 2+2i, -2+4i]. No normalized phase is assumed.
    p.vector[1] =
        imag > 0 ? num::Multiplier{{1., 0.}, {1., 0.}} : num::Multiplier{{2., 0.}, {2., 0.}};
    p.vector[2] =
        imag > 0 ? num::Multiplier{{2., 0.}, {-1., 0.}} : num::Multiplier{{-2., 0.}, {4., 0.}};
    return m;
}
auto inspect(const Roots& roots, uvlas::structure::PgTraceLimits cap = limits,
             const std::stop_token& stop = {}) {
    uvlas::structure::trace_detail::Work work{cap, stop};
    return inspect_conjugates(roots, work);
}
TEST_CASE("Exact conjugate directions allow a free complex phase", "[J1-D07][N4-08]") {
    Roots roots{mode(-0x1p-80), mode(0), mode(0x1p-80)};
    for (unsigned pass = 0; pass < 2; ++pass) {
        const auto r = inspect(roots);
        REQUIRE(r);
        REQUIRE(r->real == std::vector<std::size_t>{1});
        REQUIRE(r->nonreal.size() == 1);
        const auto& f = r->nonreal.front();
        REQUIRE(f.balanced());
        REQUIRE(f.positive == std::vector<std::size_t>{pass ? 0U : 2U});
        REQUIRE(f.negative == std::vector<std::size_t>{pass ? 2U : 0U});
        REQUIRE(f.direction == DirectionEvidence::ExactConjugate);
        std::ranges::reverse(roots);
    }
    for (std::size_t i = 0; i < 3; ++i) {
        auto altered = roots;
        altered.front().pair.vector[i].imag.lo = 0x1p-99;
        const auto r = inspect(altered);
        REQUIRE(r);
        REQUIRE(r->nonreal.front().direction == DirectionEvidence::Unresolved);
    }
    roots.front().pair.eigenvalue.real.lo = 0;
    const auto split = inspect(roots);
    REQUIRE(split);
    REQUIRE(split->nonreal.size() == 2);
    for (const auto& f : split->nonreal) {
        REQUIRE_FALSE(f.balanced());
        REQUIRE(f.direction == DirectionEvidence::Unresolved);
    }
}
TEST_CASE("Conjugate values retain multiplicities without pairing repeated indices",
          "[J1-D07][N4-08]") {
    Roots roots{mode(1), mode(-1), mode(-1), mode(1), mode(0), mode(2)};
    const auto r = inspect(roots);
    REQUIRE(r);
    REQUIRE(r->real == std::vector<std::size_t>{4});
    REQUIRE(r->nonreal.size() == 2);
    const auto& multi = r->nonreal.front();
    REQUIRE(multi.balanced());
    REQUIRE(multi.positive == std::vector<std::size_t>{0, 3});
    REQUIRE(multi.negative == std::vector<std::size_t>{1, 2});
    REQUIRE(multi.direction == DirectionEvidence::Unresolved);
    REQUIRE_FALSE(r->nonreal.back().balanced());
    roots.pop_back();
    roots.pop_back();
    roots.pop_back();
    const auto missing = inspect(roots);
    REQUIRE(missing);
    REQUIRE_FALSE(missing->nonreal.front().balanced());
    REQUIRE(missing->nonreal.front().direction == DirectionEvidence::Unresolved);
}
TEST_CASE("Conjugacy cannot mix frames or exceed work limits", "[J1-D07][N4-08]") {
    const Roots roots{mode(1), mode(-1)};
    auto reject = [](const auto& r, Code code) {
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == code);
    };
    reject(inspect({}), Code::InvalidInput);
    auto changed = roots;
    ++changed[1].pair.stamp.generation;
    reject(inspect(changed), Code::StaleGeneration);
    changed = roots;
    changed[1].pair.diagonal[1] = 1;
    reject(inspect(changed), Code::StaleGeneration);
    changed = roots;
    changed[0].pair.vector.back().real.lo = std::numeric_limits<double>::infinity();
    reject(inspect(changed), Code::Nonfinite);
    reject(inspect({changed.front()}), Code::Nonfinite);
    changed = roots;
    changed[0].pair.multiplier = std::numeric_limits<double>::infinity();
    reject(inspect(changed), Code::Nonfinite);
    auto small = limits;
    small.bytes = 1;
    reject(inspect(roots, small), Code::ResourceExceeded);
    small = limits;
    small.integer_bits = 32;
    reject(inspect(roots, small), Code::ResourceExceeded);
    small = limits;
    small.actions = 1;
    reject(inspect(roots, small), Code::ResourceExceeded);
    small = limits;
    small.nonzeros = 5;
    reject(inspect(roots, small), Code::ResourceExceeded);
    std::stop_source cancelled;
    cancelled.request_stop();
    reject(inspect(roots, limits, cancelled.get_token()), Code::Cancelled);
}
} // namespace
