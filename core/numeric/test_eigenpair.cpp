#include "numeric/eigenpair.hpp"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <utility>

namespace {
using namespace uvlas::numeric;
constexpr EigenStamp stamp{1, 2, 3, 4, 5, 6, 7, 8};
constexpr PairLimits limits{2, 4096, 8192};
constexpr PairAccuracy exact{{0, 1, 2}, {0, 3, 4}, {}};
constexpr EigenTolerance required{1e-12, 5, 6};
constexpr PairAccuracy standard{{1e-12, 1, 2}, {1e-12, 3, 4}, {}};
using Column = std::array<Multiplier, 2>;
using Scale = std::array<double, 2>;
Multiplier value(double a, double b = 0) {
    return {{a, 0}, {b, 0}};
}
struct Matrix final : PhysicalAction {
    enum class Fault { None, Stale, Missing, Rejected, Overflow, BadWidth, NoLow };
    Fault fault{};
    mutable EigenStamp key{::stamp};
    mutable unsigned calls{};
    double radius{};
    enum class Form { Rotation, Diagonal, Uniform, Zero };
    Form form = Form::Rotation;
    EigenStamp stamp() const noexcept override {
        return key;
    }
    std::size_t order() const noexcept override {
        return 2;
    }
    bool supports_two_word(PairSide) const noexcept override {
        return fault != Fault::NoLow;
    }
    Result<void> apply(PairSide side, std::span<const WordPair> x, std::span<BoundedWord> y,
                       const std::stop_token&) const noexcept override {
        ++calls;
        auto put = [&](std::size_t row, std::size_t col, double factor) {
            // Powers of two and small integers acting on these test
            // inputs are exact, except that the left test supplies a bound.
            if (fault == Fault::Missing && row == 0)
                return;
            y[row] = {{factor * x[col].hi, factor * x[col].lo}, radius};
        };
        if (form == Form::Rotation) {
            put(0, 1, side == PairSide::Right ? -4 : 9);
            put(1, 0, side == PairSide::Right ? 9 : -4);
        } else if (form == Form::Uniform) {
            put(0, 1, -2);
            put(1, 0, 2);
        } else {
            put(0, 0, form == Form::Diagonal ? 5 : 0);
            put(1, 1, form == Form::Diagonal ? 1 : 0);
        }
        switch (fault) {
        case Fault::None:
            break;
        case Fault::Stale:
            ++key.generation;
            break;
        case Fault::Missing:
            break;
        case Fault::Rejected:
            if (calls == 2)
                return std::unexpected(Failure(Code::LinearUnconverged, "matrix.action"));
            break;
        case Fault::Overflow:
            y[1].value.hi = std::numeric_limits<double>::infinity();
            break;
        case Fault::BadWidth:
            y[1].error = -1;
            break;
        case Fault::NoLow:
            return std::unexpected(Failure(Code::PrecisionUnsupported, "matrix.low"));
        }
        return {};
    }
};
struct Sample {
    Matrix op;
    Column vector{value(4), value(0, -6)};
    Scale scale{5, 10};
    Multiplier lambda = value(0, 6);
    PairSide side = PairSide::Right;
    double multiplier = 2;
    PairAccuracy accuracy = exact;
    PhysicalPair input() const {
        return {stamp, side, lambda, vector, scale, multiplier};
    }
    Result<PairCheck> run() const {
        ActionQuota quota{2, 0};
        return check_eigenpair(op, input(), accuracy, limits, quota);
    }
    PairCheck accept() const {
        auto r = run();
        REQUIRE(r);
        return std::move(*r);
    }
    void reject(Code expected) const {
        const auto r = run();
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == expected);
    }
};
TEST_CASE("Physical complex pairs use both real actions and actual returned scales",
          "[eigen][EIG-02][EIG-03][EIG-04][N4-07]") {
    // A = [[0,-4],[9,0]], A^2=-36I.  D^-1 phi=(4/5,-3i/5).
    Sample s;
    s.accuracy.backward = EigenTolerance{0, 5, 6};
    const auto right = s.run();
    REQUIRE(right);
    REQUIRE(right->actions == 2);
    REQUIRE(s.op.calls == 2);
    REQUIRE(right->pivot == 0);
    REQUIRE(right->normalization_upper == 0);
    REQUIRE(right->residual_upper == 0);
    REQUIRE(right->backward_upper == 0);
    REQUIRE(right->requested.backward->scope == 6);
    s.lambda.imag.hi = -6;
    s.reject(Code::PrecisionUnresolved);
    s.vector[1].imag.hi = 6;
    REQUIRE(s.run());
    s.vector[0].real.hi = 8;
    s.vector[1].imag.hi = 12;
    s.reject(Code::PrecisionUnresolved);
    REQUIRE(right->vector[1].imag.hi == -6);
    s.scale = {10, 20};
    REQUIRE(s.run());
    REQUIRE(right->diagonal.front() == 5);
    // A^T (0.12i,0.08)^T = -6i (0.12i,0.08)^T, to input rounding.
    s.side = PairSide::Left;
    s.op.radius = 1e-16;
    s.scale = {5, 10};
    s.lambda.imag.hi = 6;
    s.vector = {value(0, .12), value(.08)};
    s.accuracy = standard;
    const auto left = s.run();
    REQUIRE(left);
    REQUIRE(left->pivot == 1);
    REQUIRE(left->residual_upper > 0);
    s.lambda.imag.hi = -6;
    s.reject(Code::PrecisionUnresolved);
}
TEST_CASE("Physical residual diagnostics isolate action width from an incorrect multiplier",
          "[eigen][EIG-03][N4-07][N4-08]") {
    Sample s;
    s.accuracy = standard;
    std::optional<ResidualCheck> report;
    auto cap = limits;
    cap.residual = &report;
    ActionQuota quota{8, 0};
    auto run = [&] { return check_eigenpair(s.op, s.input(), s.accuracy, cap, quota); };
    REQUIRE(run());
    REQUIRE(report);
    REQUIRE(report->envelope == 0);
    s.lambda.imag.hi = 7;
    const auto wrong = run();
    REQUIRE_FALSE(wrong);
    REQUIRE(wrong.error().component == 0);
    REQUIRE(wrong.error().id);
    REQUIRE(wrong.error().id->value == 1);
    REQUIRE(report);
    REQUIRE(report->row == 0);
    REQUIRE(report->center == 0.5);
    REQUIRE(report->radius == 0);
    REQUIRE(report->envelope == 0.5);
    s.lambda.imag.hi = 6;
    s.op.radius = 1.;
    REQUIRE_FALSE(run());
    REQUIRE(report);
    REQUIRE(report->center == 0);
    REQUIRE(report->radius == report->envelope);
    REQUIRE(report->radius > report->budget);
    ++s.op.key.generation;
    REQUIRE_FALSE(run());
    REQUIRE_FALSE(report);
}
TEST_CASE("A small physical tail cannot satisfy a requested component backward error",
          "[eigen][EIG-03][N4-07]") {
    Sample s;
    s.op.form = Matrix::Form::Diagonal;
    s.scale = {1, 1};
    s.lambda = value(5);
    s.vector = {value(1), value(0)};
    s.vector[1].real.lo = 0x1p-80;
    s.accuracy = standard;
    s.multiplier = 1;
    const auto norm = s.run();
    REQUIRE(norm);
    REQUIRE(norm->residual_upper == 0x1p-78);
    REQUIRE(norm->normalization_upper == 0x1p-161);
    REQUIRE_FALSE(norm->backward_upper);
    s.multiplier = 4;
    REQUIRE(s.accept().residual_upper == 0x1p-80);
    s.accuracy.backward = required;
    s.reject(Code::PrecisionUnresolved);
    REQUIRE(s.vector[1].real.lo == 0x1p-80);
    REQUIRE(s.op.key == stamp);
    s.accuracy.backward->budget = 1;
    const auto beta = s.run();
    REQUIRE(beta);
    // The least binary64 upper bound on 4/(1+5).
    REQUIRE(beta->backward_upper == std::nextafter(2. / 3., 1.));
    s.vector[1].real.lo = 0;
    s.accuracy.backward = EigenTolerance{0, 5, 6};
    REQUIRE(s.accept().backward_upper == 0);
    s.lambda.real.lo = 0x1p-80;
    s.accuracy = exact;
    s.reject(Code::PrecisionUnresolved);
    s.accuracy = standard;
    REQUIRE(s.accept().residual_upper == 0x1p-82);
}
TEST_CASE("Canonical phase uses the first scaled maximum and rejects an unproved vector",
          "[eigen][EIG-04]") {
    Sample s;
    s.op.form = Matrix::Form::Uniform;
    s.scale = {1, 1};
    const double a = std::sqrt(.5);
    s.vector = {value(a), value(0, -a)};
    s.lambda = value(0, 2);
    s.accuracy = standard;
    REQUIRE(s.accept().pivot == 0);
    s.vector = {value(0, a), value(a)};
    s.reject(Code::PrecisionUnresolved);
    s.vector = {value(-a), value(0, a)};
    s.reject(Code::PrecisionUnresolved);
    s.vector = {value(0), value(0)};
    s.reject(Code::PrecisionUnresolved);
    s.op.form = Matrix::Form::Zero;
    s.lambda = value(0);
    s.vector = {value(1), value(0)};
    s.accuracy = exact;
    s.accuracy.backward = required;
    REQUIRE(s.accept().backward_upper == 0);
    s.op.radius = 0x1p-80;
    s.accuracy = standard;
    const auto uncertain = s.run();
    REQUIRE(uncertain);
    REQUIRE(uncertain->residual_upper >= 0x1p-81 * std::sqrt(2.));
    s.accuracy.backward = required;
    s.reject(Code::PrecisionUnresolved);
    s.accuracy = exact;
    s.reject(Code::PrecisionUnresolved);
}
TEST_CASE("Physical action checks admission identity and every written word",
          "[eigen][EIG-07][EIG-11][EIG-12]") {
    Sample s;
    ActionQuota quota{3, 2};
    auto run = [&](PairLimits l = limits, std::stop_token stop = {}) {
        return check_eigenpair(s.op, s.input(), s.accuracy, l, quota, stop);
    };
    auto reject = [&](const Result<PairCheck>& r, Code code) {
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == code);
    };
    reject(run(), Code::ResourceExceeded);
    quota.allowed = 4;
    reject(run({2, 0, 8192}), Code::ResourceExceeded);
    reject(run({2, 4096, 1}), Code::ResourceExceeded);
    std::stop_source cancel;
    cancel.request_stop();
    reject(run(limits, cancel.get_token()), Code::Cancelled);
    s.scale[1] = 0;
    s.reject(Code::InvalidInput);
    s.scale[1] = 10;
    s.vector[0].real.lo = std::numeric_limits<double>::infinity();
    s.reject(Code::Nonfinite);
    s.vector[0].real.lo = 0;
    s.accuracy.residual.budget = 1e-8;
    s.reject(Code::InvalidInput);
    s.accuracy = exact;
    REQUIRE(s.op.calls == 0);
    s.op.fault = Matrix::Fault::Rejected;
    const auto failed = run();
    REQUIRE_FALSE(failed);
    REQUIRE(failed.error().code == Code::LinearUnconverged);
    REQUIRE(quota.used == 4);
    reject(run(), Code::ResourceExceeded);
    REQUIRE(s.op.calls == 2);
    s.op.fault = Matrix::Fault::Stale;
    s.reject(Code::StaleGeneration);
    REQUIRE(s.op.calls == 3);
    s.op.key = stamp;
    s.op.fault = Matrix::Fault::Overflow;
    s.reject(Code::Nonfinite);
    s.op.fault = Matrix::Fault::Missing;
    s.reject(Code::Nonfinite);
    s.op.fault = Matrix::Fault::BadWidth;
    s.reject(Code::InvalidInput);
    const auto before = s.op.calls;
    s.op.fault = Matrix::Fault::NoLow;
    s.reject(Code::PrecisionUnsupported);
    REQUIRE(s.op.calls == before);
}
TEST_CASE("Eigenpair bounds round outward below one binary64 subnormal", "[eigen][EIG-03][N4-06]") {
    Sample s;
    s.op.form = Matrix::Form::Diagonal;
    s.scale = {1, 1};
    s.vector = {value(1), value(0)};
    s.lambda = value(5);
    const double tiny = std::numeric_limits<double>::denorm_min();
    s.lambda.real.lo = tiny;
    s.multiplier = 4;
    s.reject(Code::PrecisionUnresolved);
    s.accuracy.residual.budget = tiny;
    REQUIRE(s.accept().residual_upper == tiny);
    // A distinct issue: EFT cannot enclose a physical product of
    // half the smallest subnormal, even before nondimensionalization.
    s.vector[0].real.hi = .5;
    s.scale[0] = .5;
    s.reject(Code::PrecisionUnresolved);
}
} // namespace
