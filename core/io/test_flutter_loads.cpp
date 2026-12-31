#include "io/flutter_loads.hpp"

#include <catch2/catch_test_macros.hpp>

#include <limits>

namespace {
using namespace uvlas::io;
namespace num = uvlas::numeric;
using num::Code;
constexpr uvlas::structure::PgTraceLimits cap{100, 100, 1ULL << 24, 100000, 4096};
struct Point {
    CheckedMode root{};
    using Field = std::array<num::MassField::Triple, 1>;
    Field real{}, imag{}, mass_real{}, mass_imag{};
    Point() {
        root.pair.stamp = {2, 3, 4, 5, 6, 7, 8, 9};
        root.pair.side = num::PairSide::Right;
        root.pair.eigenvalue.real.hi = 1;
        real[0][0] = 1;
        mass_real[0][0] = 2;
        for (auto* l : {&root.endpoint_loads.real, &root.endpoint_loads.imag}) {
            l->key = {2, 4, 1, 5, 3};
            l->origin[2] = {3, 0x1p-60};
        }
    }
    num::MassField field() const& {
        return {real, imag, mass_real, mass_imag};
    }
};
auto compare(const Point& a, const Point& b, uvlas::structure::PgTraceLimits limits = cap,
             const std::stop_token& stop = {}) {
    return flutter_detail::compare_endpoint_loads(a.root, a.field(), b.root, b.field(), limits,
                                                  stop);
}
void exact(const LoadInterval& interval, const Rational& value) {
    REQUIRE(interval.lower == value);
    REQUIRE(interval.upper == value);
}
TEST_CASE("Complex loads use the endpoint displacement and separate force from moment",
          "[J1-D05][J1-D07][N4-07]") {
    Point a, b;
    auto& x = a.root.endpoint_loads;
    auto& y = b.root.endpoint_loads;
    // Real parent displacements along the same unit vector. The second
    // multiplier i gives an endpoint cross product D = 2i.
    b.root.pair.eigenvalue = {{}, {1, 0}};
    // x=(1,i,0), y=(0,1,0) -> x* y=-i. Moments are (1,0,0),(1,0,0).
    x.real.local[0].center.hi = 1;
    x.imag.local[1].center.hi = 1;
    y.real.local[1].center.hi = 1;
    x.real.local[3].center.hi = y.real.local[3].center.hi = 1;
    auto check = [&]() {
        const auto result = compare(a, b);
        REQUIRE(result);
        REQUIRE(result->force.mac);
        REQUIRE(result->moment.mac);
        REQUIRE(result->force.transfer);
        REQUIRE(result->moment.transfer);
        exact(*result->force.mac, Rational(1, 2));
        exact(*result->moment.mac, 1);
        exact(result->force.transfer->real, Rational(-1, 2));
        exact(result->force.transfer->imag, 0);
        exact(result->moment.transfer->real, 0);
        exact(result->moment.transfer->imag, Rational(-1, 2));
    };
    check();
    // Rotate and rescale only the second mode by 3i.
    b.real = {};
    b.mass_real = {};
    b.imag[0][0] = 3;
    b.mass_imag[0][0] = 6;
    y.real.local = {};
    y.imag.local[1].center.hi = y.imag.local[3].center.hi = 3;
    check();
    b.root.pair.eigenvalue = {};
    const auto zero = compare(a, b);
    REQUIRE(zero);
    REQUIRE(zero->force.mac);
    REQUIRE_FALSE(zero->force.transfer);
    REQUIRE_FALSE(zero->moment.transfer);
}
TEST_CASE("Load comparisons propagate packed and SI radii and unresolved overlap",
          "[J1-D05][J1-D07][N4-07]") {
    Point a, b;
    auto& x = a.root.endpoint_loads.real;
    auto& y = b.root.endpoint_loads.real;
    x.local[0].center.hi = 1;
    y.local[0] = {{1, 0x1p-80}, 0.125, 2};
    y.mapping[0] = 0.25;
    y.solve[0] = 0.125;
    const auto result = compare(a, b);
    REQUIRE(result);
    REQUIRE(result->force.mac);
    REQUIRE(result->force.transfer);
    const auto& interval = result->force.transfer->real;
    const Rational center = Rational(2) + Rational(0x1p-79);
    REQUIRE(interval.lower == center - Rational(7, 16));
    REQUIRE(interval.upper == center + Rational(7, 16));
    REQUIRE(result->force.mac->lower > 0);
    REQUIRE(result->force.mac->upper == 1);
    REQUIRE_FALSE(result->moment.mac);
    REQUIRE_FALSE(result->moment.transfer);
    y.local[0] = {};
    y.local[1].center.hi = 2;
    y.mapping[0] = y.solve[0] = 0;
    const auto perpendicular = compare(a, b);
    REQUIRE(perpendicular);
    REQUIRE(perpendicular->force.mac);
    exact(*perpendicular->force.mac, 0);
    REQUIRE_FALSE(perpendicular->force.transfer);
    y.solve[1] = 2;
    const auto uncertain = compare(a, b);
    REQUIRE(uncertain);
    REQUIRE_FALSE(uncertain->force.mac);
    REQUIRE_FALSE(uncertain->force.transfer);
}
TEST_CASE("Load comparison rejects incompatible endpoint data and bounded work",
          "[J1-D05][J1-D07][N4-07]") {
    Point a, b;
    auto& y = b.root.endpoint_loads;
    y.imag.origin[2].lo = 0;
    REQUIRE_FALSE(compare(a, b));
    y.real.origin[2].lo = 0;
    REQUIRE_FALSE(compare(a, b));
    y = a.root.endpoint_loads;
    ++y.real.key.trial;
    REQUIRE_FALSE(compare(a, b));
    ++y.imag.key.trial;
    REQUIRE_FALSE(compare(a, b));
    y = a.root.endpoint_loads;
    y.real.mapping[4] = -0x1p-90;
    REQUIRE_FALSE(compare(a, b));
    y.real.mapping[4] = 0;
    y.imag.solve[5] = std::numeric_limits<double>::infinity();
    REQUIRE_FALSE(compare(a, b));
    y.imag.solve[5] = 0;
    y.imag.local[0].exponent = std::numeric_limits<int>::min();
    REQUIRE_FALSE(compare(a, b));
    y = a.root.endpoint_loads;
    b.mass_real[0][0] = 1;
    REQUIRE_FALSE(compare(a, b));
    b.mass_real[0][0] = 2;
    auto limits = cap;
    limits.actions = 2;
    const auto limited = compare(a, b, limits);
    REQUIRE_FALSE(limited);
    REQUIRE(limited.error().code == Code::ResourceExceeded);
    limits = cap;
    limits.bytes = 1;
    REQUIRE_FALSE(compare(a, b, limits));
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = compare(a, b, cap, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
}
} // namespace
