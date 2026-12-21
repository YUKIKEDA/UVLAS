#include "numeric/precision.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace {
using namespace uvlas::numeric;
using Exact = boost::multiprecision::cpp_bin_float_100;
using C = std::complex<double>;
using Real = PrecisionBuffer<double>;
using ComplexBuffer = PrecisionBuffer<C>;
using Projection = QualifiedProjection<double>;
static_assert(!std::is_copy_constructible_v<Real>);
static_assert(!std::is_constructible_v<Projection, Real, ConsumerId>);
static_assert(!std::is_convertible_v<Projection, double>);

constexpr double tiny = std::numeric_limits<double>::denorm_min();
constexpr double largest = std::numeric_limits<double>::max();
constexpr double nan_value = std::numeric_limits<double>::quiet_NaN();

Real scalar(double value) {
    return Real::make({1, 1, 1}, {1}, std::array{value}).value();
}
Verification verified(const Real&, const Real&, ConsumerId) {
    return Verification::Verified;
}

Code failure_code(const auto& result) {
    REQUIRE_FALSE(result.has_value());
    return result.error().code;
}

TEST_CASE("EFT identities, representable subnormals and unsupported environments", "[N4-06]") {
    for (const double a : {1., -.25, 0x1.0000000000001p+0, -0x1.fffffffffffffp+8})
        for (const double b : {0x1p-60, 0x1.0000000000001p+0, -3.}) {
            const auto s = two_sum(a, b), p = two_product(a, b);
            REQUIRE(s.has_value());
            REQUIRE(p.has_value());
            CHECK(Exact(s->hi) + s->lo == Exact(a) + b);
            CHECK(Exact(p->hi) + p->lo == Exact(a) * b);
        }
    CHECK(two_product(2 * tiny, .5).value().hi == tiny);
    CHECK(failure_code(two_product(tiny, .5)) == Code::PrecisionUnresolved);
    CHECK(std::signbit(two_product(-0., 3.).value().hi));
    CHECK(failure_code(two_product(largest, 2.)) == Code::Nonfinite);
    CHECK(failure_code(two_sum(largest, largest)) == Code::Nonfinite);
    CHECK(failure_code(two_sum(nan_value, 1.)) == Code::Nonfinite);
    const int mode = std::fegetround();
    REQUIRE(mode == FE_TONEAREST);
    REQUIRE(std::fesetround(FE_UPWARD) == 0);
    const auto unsupported = two_sum(1., 1.);
    const auto restored = std::fesetround(mode);
    REQUIRE(restored == 0);
    CHECK(failure_code(unsupported) == Code::PrecisionUnsupported);
}

TEST_CASE("Finite sums near binary64 max retain the signed low word", "[N4-06]") {
    for (const double sign : {1., -1.}) {
        for (const bool reverse : {false, true}) {
            const double large = sign * largest, small = -sign * 0x1.8p971;
            const double a = reverse ? large : small, b = reverse ? small : large;
            const double high = sign * 0x1.ffffffffffffep1023, low = -sign * 0x1p970;
            const auto pair = two_sum(a, b);
            REQUIRE(pair.has_value());
            CHECK(pair->hi == high);
            CHECK(pair->lo == low);
            CHECK(Exact(pair->hi) + pair->lo == Exact(a) + b);
            const auto parent = scalar(a);
            const auto corrected = parent.add_correction(std::array{b}, {2}).value();
            CHECK(corrected.high()[0] == high);
            CHECK(corrected.low()[0] == low);
            const auto original = original_residual(scalar(-1), scalar(b), parent).value().front();
            CHECK(original.value == high);
            CHECK(original.upper == largest);
            CHECK(parent.high()[0] == a);
        }
    }
}

TEST_CASE("Roundoff stagnation in 3x=1 requires the retained correction", "[N4-03][N4-05][N4-06]") {
    const auto a = scalar(3), b = scalar(1), x = scalar(1. / 3.);
    const auto first = original_residual(a, x, b).value().front();
    CHECK(first.value == 0x1p-54);
    CHECK(first.upper == 0x1p-54);
    const double delta = first.value / 3;
    CHECK(x.high()[0] + delta == x.high()[0]);
    const auto retained = x.add_correction(std::array{delta}, {2}).value();
    REQUIRE(retained.retained());
    CHECK(retained.low()[0] == delta);
    const auto residual = original_residual(a, retained, b).value().front();
    const Exact exact = 1 - 3 * (Exact(retained.high()[0]) + retained.low()[0]);
    CHECK(Exact(residual.value) == exact);
    CHECK(residual.upper < 1e-31);
    CHECK(Exact(residual.upper) >= abs(exact));
    int calls = 0;
    const Verifier<double> inspect = [&](const Real& source, const Real& candidate,
                                         ConsumerId consumer) {
        ++calls;
        return source.low()[0] == delta && candidate.high()[0] == 1. / 3. &&
                       !candidate.retained() && source.generation().value == 2 &&
                       candidate.generation().value == 3 && consumer.value == 11
                   ? Verification::Verified
                   : Verification::Unevaluated;
    };
    const auto failed =
        Projection::project_binary64(a, retained, b, {3}, std::array{1.}, 1e-30, {11}, inspect);
    REQUIRE_FALSE(failed);
    CHECK(failure_code(failed) == Code::PrecisionUnresolved);
    CHECK(failed.error().component == 0);
    CHECK(calls == 0);
    CHECK(retained.generation().value == 2);
    CHECK(retained.high()[0] == 1. / 3.);
    CHECK(retained.low()[0] == delta);
    const auto accepted =
        Projection::project_binary64(a, retained, b, {3}, std::array{1.}, 0x1p-54, {11}, inspect);
    REQUIRE(accepted.has_value());
    CHECK(calls == 1);
    CHECK(accepted->candidate().high()[0] == 1. / 3.);
    CHECK(accepted->consumer().value == 11);
    for (const int k : {-900, 900}) {
        const std::array scale{std::ldexp(1., k)};
        const double threshold = std::ldexp(first.value, -k);
        CHECK(Projection::project_binary64(a, retained, b, {3}, scale, threshold, {11}, verified)
                  .has_value());
        CHECK_FALSE(Projection::project_binary64(a, retained, b, {3}, scale,
                                                 std::nextafter(threshold, 0.), {11}, verified));
    }
}

TEST_CASE("Rounded zero cannot qualify when compensation itself loses a term", "[N4-06]") {
    const auto a = Real::make({1, 4, 1}, {1}, std::array{1., 1., 1., 1.}).value();
    const auto x = Real::make({4, 1, 4}, {1}, std::array{-1e-16, -1e-300, 1., 1e-16}).value();
    const auto b = scalar(1.);
    const auto residual = original_residual(a, x, b).value().front();
    CHECK(residual.value == 0.);
    CHECK(residual.upper >= 1e-300);
    CHECK_FALSE(Projection::project_binary64(a, x, b, {2}, std::array{0x1p900}, 0., {4}, verified));
}

TEST_CASE("Complex residual consumes both planes and all signed products", "[N4-06]") {
    constexpr double h = 0x1p-60;
    // Column-major 2x2, nonzero padding in every column.
    const std::array hi{C{1, 2}, C{2, -1}, C{9, 10}, C{3, -1}, C{-4, -2}, C{8, -10}};
    const std::array lo{C{h, -h}, C{2 * h, h}, C{1, 1}, C{-h, 2 * h}, C{3 * h, -h}, C{1, 2}};
    const auto a = ComplexBuffer::make({2, 2, 3}, {1}, hi, lo).value();
    auto x = ComplexBuffer::make({2, 2, 3}, {2}, hi, lo).value();
    const auto b = ComplexBuffer::make({2, 2, 3}, {1}, lo, hi).value();
    const auto one = x.add_correction(lo, {3}).value();
    const auto two = one.add_correction(lo, {4}).value();
    CHECK(two.low()[0] == 3. * lo[0]);
    CHECK(two.high()[2] == hi[2]);
    CHECK(two.low()[2] == lo[2]);
    const auto result = original_residual(a, two, b).value();
    REQUIRE(result.size() == 4);
    for (std::size_t j = 0; j < 2; ++j)
        for (std::size_t i = 0; i < 2; ++i) {
            const auto r = i + j * 3;
            Exact re = Exact(hi[r].real()) + lo[r].real();
            Exact im = Exact(hi[r].imag()) + lo[r].imag();
            for (std::size_t k = 0; k < 2; ++k) {
                const auto l = i + k * 3, m = k + j * 3;
                const Exact ar = Exact(hi[l].real()) + lo[l].real(),
                            ai = Exact(hi[l].imag()) + lo[l].imag();
                const Exact xr = Exact(hi[m].real()) + 3 * lo[m].real(),
                            xi = Exact(hi[m].imag()) + 3 * lo[m].imag();
                re -= ar * xr - ai * xi;
                im -= ar * xi + ai * xr;
            }
            const auto& observed = result[i + j * 2];
            CHECK(observed.value == C(static_cast<double>(re), static_cast<double>(im)));
            CHECK(Exact(observed.upper) >= abs(re) + abs(im));
        }
    // Cancel the entire high part; a high-only implementation cannot see the remainder.
    const auto z =
        ComplexBuffer::make({1, 1, 1}, {1}, std::array{C{1, 1}}, std::array{C{h, h}}).value();
    const auto rhs =
        ComplexBuffer::make({1, 1, 1}, {1}, std::array{C{0, 2}}, std::array{C{0, 4 * h}}).value();
    // The last low product can be lost when accumulated onto a larger
    // correction. Its magnitude must still be in the outward error bound.
    const auto rounded = original_residual(z, z, rhs).value().front();
    CHECK(rounded.value == C{});
    CHECK(rounded.upper == 2 * h * h);
    // Reverse one low plane, so the linear terms cancel before the h^2 term.
    const auto conjugate_low =
        ComplexBuffer::make({1, 1, 1}, {1}, std::array{C{1, 1}}, std::array{C{-h, -h}}).value();
    const auto base = ComplexBuffer::make({1, 1, 1}, {1}, std::array{C{0, 2}}).value();
    CHECK(original_residual(z, conjugate_low, base).value().front().value == C(0, 2 * h * h));
    CHECK(x.low()[0] == lo[0]);
}

TEST_CASE("Projection uses the actual complex candidate and rejects lost low words", "[N4-06]") {
    constexpr double h = 0x1p-60;
    const auto a = ComplexBuffer::make({1, 1, 1}, {1}, std::array{C{1, 0}}).value();
    const auto x =
        ComplexBuffer::make({1, 1, 1}, {2}, std::array{C{1, -1}}, std::array{C{h, -h}}).value();
    const auto r = original_residual(a, x, x).value();
    REQUIRE(r.front().upper == 0.);
    unsigned calls = 0;
    const Verifier<C> inspect = [&](const ComplexBuffer& src, const ComplexBuffer& dst,
                                    ConsumerId) {
        ++calls;
        return src.low()[0] == C{h, -h} && dst.high()[0] == C{1, -1} && dst.low().empty()
                   ? Verification::Verified
                   : Verification::Unevaluated;
    };
    const auto attempt = [&](double tolerance) {
        return QualifiedProjection<C>::project_binary64(a, x, x, {3}, std::array{1.}, tolerance,
                                                        {7}, inspect);
    };
    CHECK(failure_code(attempt(std::nextafter(2 * h, 0.))) == Code::PrecisionUnresolved);
    CHECK(calls == 0);
    CHECK(attempt(2 * h).has_value());
    CHECK(calls == 1);
    const auto overflow =
        Real::make({1, 1, 1}, {2}, std::array{largest}, std::array{largest}).value();
    CHECK(failure_code(Projection::project_binary64(scalar(1), overflow, scalar(0), {3},
                                                    std::array{1.}, 1., {1}, verified)) ==
          Code::Nonfinite);
    CHECK(overflow.low()[0] == largest);
}

TEST_CASE("Consumer failure leaves the original and prior certificate intact",
          "[N4-03][N4-06][N4-08]") {
    const auto a = scalar(1), b = scalar(1);
    std::array data{1., 3.};
    const auto x = Real::make({1, 1, 2}, {2}, data, std::array{0., 5.}).value();
    data.fill(0.);
    const auto project = [&](const Verifier<double>& verify) {
        return Projection::project_binary64(a, x, b, {3}, std::array{1.}, 0., {1}, verify);
    };
    const auto previous = project(verified);
    REQUIRE(previous.has_value());
    CHECK(previous->candidate().high()[1] == 3.);
    CHECK(failure_code(project({})) == Code::PrecisionUnresolved);
    CHECK(failure_code(project([](const Real&, const Real&, ConsumerId) {
              return Verification::Unsupported;
          })) == Code::PrecisionUnsupported);
    CHECK(failure_code(project([](const Real&, const Real&, ConsumerId) -> Verification {
              throw std::runtime_error("observation");
          })) == Code::PrecisionUnresolved);
    CHECK(failure_code(project([](const Real&, const Real&, ConsumerId) -> Verification {
              throw std::bad_alloc();
          })) == Code::ResourceExceeded);
    CHECK_FALSE(x.add_correction(data, {2}));
    CHECK(x.high()[0] == 1.);
    CHECK(x.low()[1] == 5.);
    CHECK(previous->candidate().high()[0] == 1.);
}

TEST_CASE("Malformed dimensions, padding, empty systems and extreme products", "[N4-02][N4-06]") {
    CHECK_FALSE(Real::make({1, 1, 0}, {1}, {}));
    CHECK_FALSE(Real::make({1, 1, 2}, {1}, std::array{1., nan_value}));
    CHECK_FALSE(Real::make({1, 1, 1}, {1}, std::array{1.}, std::array{1., 2.}));
    CHECK_FALSE(ComplexBuffer::make({1, 1, 1}, {1}, std::array{C{}}, std::array{C{0, nan_value}}));
    CHECK_FALSE(Real::make({1, 2, std::numeric_limits<Index>::max()}, {1}, {}));
    const auto empty = Real::make({0, 0, 0}, {1}, {}).value();
    const auto zero = Real::make({0, 2, 0}, {1}, {}).value();
    CHECK(original_residual(empty, zero, zero).value().empty());
    CHECK_FALSE(original_residual(empty, scalar(1), zero));
    CHECK(failure_code(original_residual(scalar(tiny), scalar(.5), scalar(0))) ==
          Code::PrecisionUnresolved);
    CHECK(failure_code(original_residual(scalar(largest), scalar(2), scalar(0))) ==
          Code::Nonfinite);
    CHECK_FALSE(scalar(largest).add_correction(std::array{largest}, {2}));
}
} // namespace
