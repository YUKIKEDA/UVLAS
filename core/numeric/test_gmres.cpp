#include "numeric/gmres.hpp"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cmath>
#include <limits>
namespace {
using namespace uvlas::numeric;
using V = KrylovVector;
using Input = std::span<const double>;
struct Coupled final : KrylovOperator {
    enum class Mode { Full, Zero, Singular, Nonfinite, FalseEstimate, WrongOrder };
    Mode mode = Mode::Full;
    Result<V> apply(Input x, const std::stop_token&) const override {
        if (mode == Mode::Singular)
            return V{0, 0};
        if (mode == Mode::Nonfinite)
            return V{0, std::numeric_limits<double>::infinity()};
        if (mode == Mode::WrongOrder)
            return V{0};
        // Eliminate circulation from the third equation.
        const double gamma = -(x[0] + 2 * x[1]) / 2;
        return V{5 * x[0] + x[1] + 2 * gamma, x[0] + 4 * x[1] - gamma};
    }
    Result<V> precondition(Input r, const std::stop_token&) const override {
        return V{(4 * r[0] - r[1]) / 19, (5 * r[1] - r[0]) / 19};
    }
    Result<V> residual(Input x, Input low, const std::stop_token&) const override {
        if (mode == Mode::Zero)
            return V{0, 0};
        if (mode == Mode::FalseEstimate)
            return V{2, 11.5};
        return V{2 - 4 * x[0] + x[1] - 4 * low[0] + low[1],
                 11.5 - 1.5 * x[0] - 5 * x[1] - 1.5 * low[0] - 5 * low[1]};
    }
};
constexpr std::array scale{2., 11.5};
TEST_CASE(
    "Fixed right-preconditioned GMRES recovers a nonsymmetric wing block before and after restart",
    "[N4-04][N4-05][J1-D02]") {
    const Coupled op;
    for (auto restart : {1U, 64U}) {
        auto r = gmres(op, scale, 1e-12, {8192, restart});
        REQUIRE(r);
        REQUIRE(r->maximum_scaled <= 1e-12);
        if (restart == 1)
            REQUIRE(r->cycles > 1);
        else {
            REQUIRE(r->cycles == 1);
            REQUIRE(r->actions == 4);
        }
        double x = r->value[0], y = r->value[1], g = (3 - x - 2 * y) / 2;
        REQUIRE(std::abs(x - 1) < 1e-10);
        REQUIRE(std::abs(y - 2) < 1e-10);
        REQUIRE(std::abs(g + 1) < 1e-10);
        REQUIRE(std::abs(5 * x + y + 2 * g - 5) < 2e-12);
        REQUIRE(std::abs(x + 4 * y - g - 10) < 1.2e-11);
        REQUIRE(std::abs(x + 2 * y + 2 * g - 3) < 1e-13);
    }
}
TEST_CASE("A Krylov estimate never replaces the original physical residual", "[N4-04][N4-08]") {
    Coupled op;
    auto code = [](const auto& r) {
        REQUIRE_FALSE(r);
        return r.error().code;
    };
    op.mode = Coupled::Mode::Zero;
    auto zero = gmres(op, scale, 1e-12, {8192, 64, 1});
    REQUIRE(zero);
    REQUIRE(zero->value == V{0, 0});
    REQUIRE(zero->actions == 1);
    op.mode = Coupled::Mode::FalseEstimate;
    REQUIRE(code(gmres(op, scale, 1e-12, {8192, 64, 4})) == Code::ResourceExceeded);
    op.mode = Coupled::Mode::Singular;
    REQUIRE(code(gmres(op, scale, 1e-12, {8192})) == Code::LinearUnconverged);
    op.mode = Coupled::Mode::Nonfinite;
    REQUIRE(code(gmres(op, scale, 1e-12, {8192})) == Code::Nonfinite);
    op.mode = Coupled::Mode::WrongOrder;
    REQUIRE(code(gmres(op, scale, 1e-12, {8192})) == Code::InvalidInput);
    op.mode = Coupled::Mode::Full;
    REQUIRE(code(gmres(op, scale, 1e-12, {1})) == Code::ResourceExceeded);
    REQUIRE(code(gmres(op, scale, 1e-12, {8192, 64, 3})) == Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    REQUIRE(code(gmres(op, scale, 1e-12, {8192}, stop.get_token())) == Code::Cancelled);
    REQUIRE(code(gmres(op, std::array{0., 1.}, 1e-12, {8192})) == Code::InvalidInput);
    REQUIRE(gmres(op, scale, 1e-12, {8192, 64, 4}));
}
TEST_CASE("A physical residual can require a retained correction below one ulp", "[N4-05]") {
    struct Third final : KrylovOperator {
        Result<V> apply(Input x, const std::stop_token&) const override {
            return V{3 * x[0]};
        }
        Result<V> precondition(Input r, const std::stop_token&) const override {
            return V{r[0]};
        }
        Result<V> residual(Input x, Input low, const std::stop_token&) const override {
            return V{std::fma(-3., x[0], 1.) - 3 * low[0]};
        }
    };
    auto result = gmres(Third{}, std::array{1.}, 1e-30, {8192, 1, 5});
    REQUIRE(result);
    REQUIRE(result->low.size() == 1);
    REQUIRE(result->value[0] == 1. / 3.);
    const double lost = std::ldexp(1., -54);
    REQUIRE(std::fma(-3., result->value[0], 1.) == lost);
    REQUIRE(std::abs(result->low[0] - lost / 3.) < 1e-31);
    REQUIRE(result->maximum_scaled <= 1e-30);
    REQUIRE(result->cycles == 2);
}
} // namespace
