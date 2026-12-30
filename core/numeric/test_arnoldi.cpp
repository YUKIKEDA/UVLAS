#include "numeric/arnoldi.hpp"
#include "numeric/multiplier_rates.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

namespace {
using namespace uvlas::numeric;
constexpr EigenStamp key{1, 2, 3, 4, 5, 6, 7, 8};
constexpr std::array<double, 8> seed{1, 2, 3, 4, 5, 6, 7, 8};
constexpr ArnoldiRequest request{key, 2, 8, 100, 1e-13, seed};
constexpr ArnoldiLimits caps{8, 7, 8, 100, 32768, 1ULL << 20};
constexpr std::array<double, 8> identity{1, 1, 1, 1, 1, 1, 1, 1};
using Complex = std::complex<double>;
struct Rotation final : ScaledAction {
    enum class Fault { None, Fail, Stale, Missing, Null };
    mutable EigenStamp generation = key;
    mutable unsigned calls{};
    mutable std::array<double, 8> first{};
    Fault fault{};
    EigenStamp stamp() const noexcept override {
        return generation;
    }
    std::size_t order() const noexcept override {
        return seed.size();
    }
    Result<void> apply(std::span<const double> x, std::span<double> y,
                       const std::stop_token&) const noexcept override {
        ++calls;
        if (calls == 1)
            std::ranges::copy(x, first.begin());
        if (fault == Fault::Null) {
            std::ranges::fill(y, 0.);
            return {};
        }
        if (calls == 4) {
            if (fault == Fault::Fail) {
                Failure error(Code::NonlinearUnconverged, "fixture.fourth");
                error.accepted = AcceptedId{101};
                return std::unexpected(error);
            }
            if (fault == Fault::Stale)
                ++generation.trial;
            if (fault == Fault::Missing)
                return {};
        }
        y[0] = -5 * x[1];
        y[1] = 5 * x[0];
        for (std::size_t j = 2; j < 8; ++j)
            y[j] = x[j] * (static_cast<double>(j) / 10.);
        return {};
    }
};
// A separate literal physical action for rechecking returned candidates.
// Every row is a single product. Its EFT tail is part of the returned image.
struct Original final : PhysicalAction {
    mutable unsigned calls{};
    double first = -5, second = 5, factor = 1;
    EigenStamp stamp() const noexcept override {
        return key;
    }
    std::size_t order() const noexcept override {
        return 8;
    }
    bool supports_two_word(PairSide side) const noexcept override {
        return side == PairSide::Right;
    }
    Result<void> apply(PairSide, std::span<const WordPair> x, std::span<BoundedWord> y,
                       const std::stop_token&) const noexcept override {
        ++calls;
        const std::array<double, 8> column{first,       second,      .2 * factor, .3 * factor,
                                           .4 * factor, .5 * factor, .6 * factor, .7 * factor};
        for (std::size_t i = 0; i < 8; ++i) {
            const auto v = x[i < 2 ? 1 - i : i];
            const auto a = two_product(v.hi, column[i]);
            const auto b = two_product(v.lo, column[i]);
            if (!a)
                return std::unexpected(a.error());
            if (!b)
                return std::unexpected(b.error());
            const auto sum = two_sum(a->lo, b->hi);
            if (!sum)
                return std::unexpected(sum.error());
            const double bound = std::abs(sum->lo) + std::abs(b->lo);
            y[i] = {{a->hi, sum->hi},
                    bound == 0 ? 0
                               : std::nextafter(bound, std::numeric_limits<double>::infinity())};
        }
        return {};
    }
};
constexpr PairAccuracy accuracy{{1e-12, 1, 2}, {1e-12, 3, 4}, {}};
constexpr PairLimits pair_limits{8, 16384, 8192};
TEST_CASE("Largest magnitude candidates respect the real conjugate boundary and original action",
          "[eigen][EIG-08][EIG-13][N4-07]") {
    // det(tI-A)=(t^2+25) product_{j=2}^7(t-j/10).
    constexpr std::array<unsigned char, 32> expected{
        0xe5, 0x21, 0xe2, 0x1c, 0xbe, 0x4b, 0xcd, 0x45, 0x65, 0x35, 0x1f,
        0x5d, 0x35, 0x57, 0x32, 0xf7, 0x2f, 0x7d, 0x33, 0x5e, 0xe4, 0xb2,
        0x21, 0x90, 0xfe, 0x65, 0xde, 0x4a, 0x2d, 0x4d, 0x79, 0x1d};
    for (std::size_t nev : {1U, 2U}) {
        CAPTURE(nev);
        Rotation op;
        auto r = request;
        r.nev = nev;
        ActionQuota quota{100, 0};
        const auto a = largest_magnitude(op, r, caps, quota);
        REQUIRE(a);
        REQUIRE(a->diagnostics.requested == nev);
        REQUIRE(a->diagnostics.subspace == 8);
        REQUIRE(a->effective_nev == nev);
        REQUIRE(a->effective_ncv == 8);
        REQUIRE(a->diagnostics.converged == nev);
        REQUIRE(a->diagnostics.backend_iterations == 1);
        REQUIRE(a->diagnostics.backend_actions == 9);
        REQUIRE(a->diagnostics.actions == op.calls);
        REQUIRE(quota.used == 9);
        REQUIRE(op.first == seed);
        REQUIRE(std::ranges::equal(a->initial, seed));
        REQUIRE(a->initial_sha256 == expected);
        REQUIRE(std::abs(a->initial_norm - std::sqrt(204.)) < 1e-13);
        REQUIRE(a->candidates.size() == 2);
        const auto& low = a->candidates.front();
        const auto& high = a->candidates.back();
        REQUIRE(std::abs(low.value - Complex(0, -5)) < 1e-12);
        REQUIRE(std::abs(high.value - Complex(0, 5)) < 1e-12);
        REQUIRE(low.value == std::conj(high.value));
        REQUIRE((low.added_conjugate != high.added_conjugate) == (nev == 1));
        Original physical;
        for (std::size_t i = 0; i < a->candidates.size(); ++i) {
            const auto checked =
                check_right_ritz(physical, *a, i, identity, 1, accuracy, pair_limits, quota);
            REQUIRE(checked);
            REQUIRE(checked->residual_upper <= 1e-12);
        }
        REQUIRE(physical.calls == 4);
        REQUIRE(quota.used == 13);
        physical.first = -4;
        const auto changed =
            check_right_ritz(physical, *a, 1, identity, 1, accuracy, pair_limits, quota);
        REQUIRE_FALSE(changed);
        REQUIRE(changed.error().code == Code::PrecisionUnresolved);
        REQUIRE(quota.used == 15);
    }
}
TEST_CASE("Right Ritz restoration retains both words and charges physical rechecks",
          "[eigen][EIG-03][EIG-04][N4-07]") {
    Rotation scaled;
    ActionQuota quota{13, 0};
    auto batch = largest_magnitude(scaled, request, caps, quota);
    REQUIRE(batch);
    Original physical;
    // A = 4 D B D^-1. Every tail diagonal is also scaled by four.
    physical.first = -10;
    physical.second = 40;
    physical.factor = 4;
    std::array<double, 8> d{1.1, 2.2, 1, 1, 1, 1, 1, 1};
    auto run = [&](std::size_t i, PairLimits limits = pair_limits, std::stop_token stop = {}) {
        return check_right_ritz(physical, *batch, i, d, 4, accuracy, limits, quota, stop);
    };
    const auto reject = [](const Result<PairCheck>& result, Code code) {
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
    };
    reject(run(2), Code::InvalidInput);
    ++batch->stamp.scales;
    reject(run(0), Code::StaleGeneration);
    --batch->stamp.scales;
    std::stop_source cancelled;
    cancelled.request_stop();
    reject(run(0, pair_limits, cancelled.get_token()), Code::Cancelled);
    reject(run(0, {8, 8 * sizeof(Multiplier) - 1, 8192}), Code::ResourceExceeded);
    reject(run(0, {8,
                   8 * (sizeof(Multiplier) + sizeof(double) + sizeof(WordPair) +
                        2 * sizeof(BoundedWord)),
                   8192}),
           Code::ResourceExceeded);
    d[7] = 0;
    reject(run(0), Code::InvalidInput);
    d[7] = 1;
    REQUIRE(physical.calls == 0);
    for (std::size_t i = 0; i < 2; ++i) {
        auto result = run(i);
        REQUIRE(result);
        REQUIRE(std::abs(std::abs(result->eigenvalue.imag.hi) - 20) < 1e-12);
        REQUIRE(result->residual_upper <= 1e-12);
        const auto& w = result->vector[result->pivot].real;
        REQUIRE(w.lo != 0);
        REQUIRE(w.lo == std::fma(d[result->pivot],
                                 batch->candidates[i].vector[result->pivot].real(), -w.hi));
        const auto z = std::complex<double>(result->eigenvalue.real.hi, result->eigenvalue.imag.hi);
        const auto rated = with_rates(std::move(result), boost::multiprecision::cpp_rational(1, 4));
        REQUIRE(rated);
        REQUIRE(rated->rates.principal);
        const auto& principal = *rated->rates.principal;
        REQUIRE(std::abs(principal.growth.lower.convert_to<double>() - 4 * std::log(std::abs(z))) <
                1e-13);
        REQUIRE(std::abs(principal.angular_frequency.upper.convert_to<double>() - 4 * std::arg(z)) <
                1e-13);
        REQUIRE(rated->pair.residual_upper <= 1e-12);
    }
    REQUIRE(quota.used == 13);
    auto limited = run(0);
    reject(limited, Code::ResourceExceeded);
    const auto operation = limited.error().operation;
    const auto denied = with_rates(std::move(limited), 1);
    REQUIRE_FALSE(denied);
    REQUIRE(denied.error().code == Code::ResourceExceeded);
    REQUIRE(denied.error().operation == operation);
    REQUIRE(physical.calls == 4);
}
TEST_CASE("Arnoldi rejects clipped dimensions and missing initial or extra capacity before use",
          "[eigen][EIG-08][EIG-11]") {
    Rotation op;
    ActionQuota quota{200, 0};
    auto reject = [&](ArnoldiRequest r, ArnoldiLimits limits, Code code) {
        auto a = largest_magnitude(op, r, limits, quota);
        REQUIRE_FALSE(a);
        REQUIRE(a.error().cause.code == code);
        REQUIRE_FALSE(a.error().diagnostics.backend_iterations);
        REQUIRE(a.error().diagnostics.attempts == 0);
    };
    for (auto [nev, ncv] : std::array<std::pair<std::size_t, std::size_t>, 5>{
             {{24, 64}, {0, 8}, {7, 8}, {2, 3}, {2, 9}}}) {
        auto r = request;
        r.nev = nev;
        r.ncv = ncv;
        reject(r, caps, Code::InvalidInput);
    }
    auto r = request;
    std::array<double, 8> empty{};
    r.initial = empty;
    reject(r, caps, Code::InvalidInput);
    empty[3] = std::numeric_limits<double>::quiet_NaN();
    reject(r, caps, Code::Nonfinite);
    r.initial = r.initial.first(7);
    reject(r, caps, Code::InvalidInput);
    auto l = caps;
    l.candidates = 2;
    reject(request, l, Code::ResourceExceeded);
    l = caps;
    l.bytes = 0;
    reject(request, l, Code::ResourceExceeded);
    l = caps;
    // Each allocation fits on its own. The combined peak is one byte too large.
    Rotation sample;
    ActionQuota available{100, 0};
    auto result = largest_magnitude(sample, request, caps, available);
    REQUIRE(result);
    l.combined_bytes = result->diagnostics.bytes + result->diagnostics.backend_estimate_bytes;
    REQUIRE(largest_magnitude(sample, request, l, available));
    --l.combined_bytes;
    reject(request, l, Code::ResourceExceeded);
    l = caps;
    l.backend_estimate_bytes = 0;
    reject(request, l, Code::ResourceExceeded);
    REQUIRE(op.calls == 0);
    REQUIRE(quota.used == 0);
}
TEST_CASE("Arnoldi preserves the first failed real action and cumulative quota",
          "[eigen][EIG-07][EIG-08][EIG-11][EIG-12]") {
    for (const auto fault : {Rotation::Fault::Fail, Rotation::Fault::Stale,
                             Rotation::Fault::Missing, Rotation::Fault::Null}) {
        Rotation op;
        op.fault = fault;
        ActionQuota quota{100, 3};
        const auto result = largest_magnitude(op, request, caps, quota);
        REQUIRE_FALSE(result);
        const auto& error = result.error();
        REQUIRE(error.diagnostics.actions == op.calls);
        REQUIRE(quota.used == 3 + op.calls);
        REQUIRE_FALSE(error.diagnostics.converged);
        REQUIRE(op.calls == (fault == Rotation::Fault::Null ? 1 : 4));
        if (fault == Rotation::Fault::Fail) {
            REQUIRE(error.cause.code == Code::NonlinearUnconverged);
            REQUIRE(error.cause.accepted);
            REQUIRE(error.cause.accepted->value == 101);
        } else if (fault == Rotation::Fault::Stale)
            REQUIRE(error.cause.code == Code::StaleGeneration);
        else if (fault == Rotation::Fault::Missing)
            REQUIRE(error.cause.code == Code::Nonfinite);
        else
            REQUIRE(error.cause.code == Code::EigenCoverageUnresolved);
    }
    Rotation op;
    ActionQuota quota{11, 3};
    const auto short_one = largest_magnitude(op, request, caps, quota);
    REQUIRE_FALSE(short_one);
    REQUIRE(short_one.error().cause.code == Code::ResourceExceeded);
    REQUIRE(quota.used == 11);
    REQUIRE(op.calls == 8);
    quota.allowed += 9;
    const auto retry = largest_magnitude(op, request, caps, quota);
    REQUIRE(retry);
    REQUIRE(quota.used == 20);
    std::stop_source stop;
    stop.request_stop();
    const auto cancelled = largest_magnitude(op, request, caps, quota, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().cause.code == Code::Cancelled);
    REQUIRE(op.calls == 17);
}
TEST_CASE("Largest magnitude keeps the legal upper request and reports an incomplete run",
          "[eigen][EIG-08][EIG-12]") {
    auto r = request;
    r.nev = 6;
    auto initial = seed;
    r.initial = initial;
    Rotation op;
    ActionQuota quota{100, 0};
    const auto full = largest_magnitude(op, r, caps, quota);
    REQUIRE(full);
    REQUIRE(full->candidates.size() == 6);
    REQUIRE(full->effective_nev == 6);
    REQUIRE(full->diagnostics.backend_actions == op.calls);
    initial.fill(0);
    REQUIRE(std::ranges::equal(seed, full->initial));
    // The real roots with smallest magnitudes, 0.2 and 0.3, are excluded.
    const std::array<Complex, 6> known{Complex(0, -5), Complex(0, 5), .4, .5, .6, .7};
    for (std::size_t i = 0; i < known.size(); ++i) {
        REQUIRE(std::abs(full->candidates[i].value - known[i]) < 1e-12);
        REQUIRE_FALSE(full->candidates[i].added_conjugate);
    }
    r = request;
    r.ncv = 4;
    r.iterations = 1;
    const auto partial = largest_magnitude(op, r, caps, quota);
    REQUIRE_FALSE(partial);
    REQUIRE(partial.error().cause.code == Code::EigenCoverageUnresolved);
    const auto& d = partial.error().diagnostics;
    REQUIRE(d.converged.has_value());
    REQUIRE(*d.converged < r.nev);
    REQUIRE(d.backend_actions == d.actions);
    REQUIRE(op.calls == quota.used);
}
} // namespace
