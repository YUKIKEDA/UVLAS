#pragma once
#include "io/case_speeds.hpp"
#include "io/speed_detail.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>

namespace uvlas::io::speed_test {
using numeric::Code;
struct SpeedProbe final : HistoryVisitor {
    struct Sample {
        Rational speed;
        uvlas::structure::PgTriple wind;
        std::uint64_t generation, iterations;
        double circulation, response;
    };
    std::vector<Sample> samples;
    uvlas::numeric::Result<void> visit(const Rational& speed,
                                       const uvlas::structure::PgTriple& wind, CaseHistory& op,
                                       const std::stop_token& stop) noexcept override try {
        using uvlas::numeric::Failure;
        if (op.order() != 908)
            return std::unexpected(Failure(Code::InvalidInput, "test.order"));
        std::vector<uvlas::numeric::WordPair> direction(op.order());
        direction[868 + 3 * 6 + 3].hi = 0x1p-9;
        const Rational width(1, boost::multiprecision::cpp_int(1) << 80);
        auto action = op.apply(direction, width, stop);
        if (!action)
            return std::unexpected(action.error());
        const auto execution = op.execution(stop);
        if (!execution)
            return std::unexpected(execution.error());
        const auto& parent = *action->step.next.owner;
        if (!parent.wake()->transport_converged() || parent.wake()->rows().size() != 6 ||
            parent.current().time != Rational(1, 2))
            return std::unexpected(Failure(Code::InvalidInput, "test.window"));
        samples.push_back({speed, wind, parent.grid().key.generation, execution->spent.iterations,
                           parent.wake()->circulation().front().gamma.hi, action->values[868].hi});
        return {};
    } catch (...) {
        return std::unexpected(uvlas::numeric::Failure(Code::ResourceExceeded, "test.sample"));
    }
};
struct RejectPoint final : HistoryVisitor {
    unsigned calls{};
    numeric::Result<void> visit(const Rational&, const structure::PgTriple&, CaseHistory&,
                                const std::stop_token&) noexcept override {
        ++calls;
        return std::unexpected(numeric::Failure(Code::EigenCoverageUnresolved, "test.reject"));
    }
};

inline void verify_axis(std::string_view source, std::string side, const StaticInputLimits& input) {
    // The base flow (0,-8,0) is exact. Only the new speed can fail the y policy.
    auto pos = side.find("/flow/uniform/value/1");
    REQUIRE(pos != std::string::npos);
    for (unsigned i = 0; i < 2; ++i) {
        pos = side.find("1e-24", pos);
        REQUIRE(pos != std::string::npos);
        side.replace(pos, 5, "0");
    }
    auto prepare = [&](const Rational& speed) {
        return speed_detail::prepare(std::as_bytes(std::span{source}),
                                     std::as_bytes(std::span{side}), input,
                                     {speed, numeric::ExecutionBudget::Clock::now(), 0}, {});
    };
    const auto admitted = prepare(Rational(5, 2));
    REQUIRE(admitted);
    const auto& fields = admitted->equilibrium().plate().input().data();
    REQUIRE(fields.wind[1] == Rational(-5, 2));
    REQUIRE(fields.reference_speed == 8);
    const auto rejected = prepare(Rational(1, 3));
    REQUIRE_FALSE(rejected);
    REQUIRE(rejected.error().code == Code::PrecisionUnresolved);
    REQUIRE(rejected.error().component == 1);
}

inline void verify(std::string_view source, std::string_view side, const StaticInputLimits& input,
                   StaticRunLimits cfg, const coupled::j1::TransientControls& controls) {
    uvlas::coupled::transfer::Key first{3, 4, 1, 5, 6};
    SpeedProbe probe;
    auto run = [&](std::array<Rational, 2> speeds, unsigned n = 2,
                   const std::stop_token& stop = {}) {
        return run_case_speeds(std::as_bytes(std::span{source}), std::as_bytes(std::span{side}),
                               input, {speeds, n}, first, cfg, controls, probe, stop);
    };
    SECTION("invalid grids never start a partial sweep") {
        for (const auto& pair : std::array<std::array<Rational, 2>, 3>{{{8, 6}, {8, 8}, {-1, 1}}}) {
            const auto failed = run(pair);
            REQUIRE_FALSE(failed);
            REQUIRE(failed.error().code == Code::InvalidInput);
        }
        const auto zero = run({0, 8});
        REQUIRE_FALSE(zero);
        REQUIRE(zero.error().code == Code::Unsupported);
        REQUIRE(std::string_view(zero.error().operation.data()) == "speed.zero_free_wake_seed");
        std::stop_source cancel;
        cancel.request_stop();
        const auto stopped = run({6, 8}, 2, cancel.get_token());
        REQUIRE_FALSE(stopped);
        REQUIRE(stopped.error().code == Code::Cancelled);
        const auto small = run({6, 8}, 1);
        REQUIRE_FALSE(small);
        REQUIRE(small.error().code == Code::ResourceExceeded);
        first.generation = std::numeric_limits<std::uint64_t>::max();
        const auto exhausted = run({6, 8});
        REQUIRE_FALSE(exhausted);
        REQUIRE(exhausted.error().code == Code::ResourceExceeded);
        REQUIRE(probe.samples.empty());
    }
    SECTION("velocity and time admission are enforced before the visitor") {
        cfg.host_nanoseconds = 0;
        const auto expired = run({6, 8});
        REQUIRE_FALSE(expired);
        REQUIRE(expired.error().code == Code::ResourceExceeded);
        REQUIRE(probe.samples.empty());
        cfg.host_nanoseconds.reset();
        const auto tiny = run({Rational(1, boost::multiprecision::cpp_int(1) << 600), 8});
        REQUIRE_FALSE(tiny);
        REQUIRE(tiny.error().code == Code::ResourceExceeded);
        REQUIRE(probe.samples.empty());
    }
    SECTION("per-point preparation subtracts previous iterations and retains reference speed") {
        const Rational speed = 6;
        const auto start = numeric::ExecutionBudget::Clock::now();
        auto prepare = [&](std::uint64_t previous) {
            return speed_detail::prepare(std::as_bytes(std::span{source}),
                                         std::as_bytes(std::span{side}), input,
                                         {speed, start, previous}, {});
        };
        const auto exhausted = prepare(1001);
        REQUIRE_FALSE(exhausted);
        REQUIRE(exhausted.error().code == Code::ResourceExceeded);
        const auto point = prepare(999);
        REQUIRE(point);
        REQUIRE(bool(point->equilibrium().validated_at() == start));
        REQUIRE(point->equilibrium().numerics().execution.iterations == 1);
        const auto& data = point->equilibrium().plate().input().data();
        REQUIRE(data.speed == 6);
        REQUIRE(data.reference_speed == 8);
        REQUIRE(data.wind == data.transport);
    }
    SECTION("a new equilibrium and free material window for every exact SI key") {
        const auto total = run({6, 8});
        if (!total)
            FAIL(total.error().operation.data() << " code " << static_cast<int>(total.error().code)
                                                << " visited " << probe.samples.size());
        REQUIRE(probe.samples.size() == 2);
        const auto& a = probe.samples[0];
        const auto& b = probe.samples[1];
        REQUIRE(a.speed == 6);
        REQUIRE(b.speed == 8);
        REQUIRE(a.generation == 4);
        REQUIRE(b.generation == 5);
        REQUIRE(a.iterations > 0);
        REQUIRE(b.iterations > 0);
        REQUIRE(total->spent.iterations == a.iterations + b.iterations);
        REQUIRE(total->limit.iterations == 1000);
        for (const auto& sample : probe.samples) {
            CAPTURE(sample.speed, sample.circulation, sample.response, sample.iterations);
            const auto& w = sample.wind;
            REQUIRE(w[0] == 0);
            REQUIRE(w[1] < 0);
            REQUIRE(w[2] > 0);
            const Rational squared = w[1] * w[1] + w[2] * w[2];
            const Rational tol(1, boost::multiprecision::cpp_int(1) << 85);
            REQUIRE(abs(squared - sample.speed * sample.speed) < tol);
            REQUIRE(abs(w[1] * 1396192514982681LL + w[2] * 79987815612511300LL) <
                    tol * 80000000000000000LL);
            REQUIRE(std::abs(sample.circulation) > 1e-4);
            REQUIRE(sample.response < 0);
        }
        REQUIRE(std::abs(b.circulation) > std::abs(a.circulation));
        REQUIRE(std::abs(b.response - a.response) > 1e-12);
    }
}

} // namespace uvlas::io::speed_test
