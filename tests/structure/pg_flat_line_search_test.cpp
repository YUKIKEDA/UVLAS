#include "pg_flat_line_search.hpp"

#include <catch2/catch_test_macros.hpp>

namespace {
using namespace uvlas;
using namespace uvlas::structure;
using namespace uvlas::structure::detail;

struct Fixture {
    static constexpr std::uint64_t bytes = 64ULL << 20U;
    core::ResourcePlan plan{bytes};
    PgReferenceLimits limits{{256, 256, 256, 8, 8, 8192, 32768, ExactEstimateAdmission{bytes},
                              ExactTimingMode::Disabled},
                             10000,
                             1000,
                             {}};

    ExactRational exact(std::string_view numerator, std::string_view denominator = "1") {
        auto result =
            ExactRational::from_integer_pair(numerator, denominator, limits.algebra, plan);
        REQUIRE(result);
        return std::move(result).value();
    }

    PgMaterialEnclosure point(std::string_view numerator, std::string_view denominator = "1") {
        return {exact(numerator, denominator), exact(numerator, denominator)};
    }

    auto potential() {
        // One metre cubed, E=1 Pa, ν=0, λ(α)=1+α, constant reference force 1 N.
        // Π = (λ²−1)²/8 − (λ−1). Its exact derivative at α=0 is −1 J.
        return std::array{point("0"), point("-1"), point("1", "2"), point("1", "2"),
                          point("1", "8")};
    }
};

template <class T>
void check_failure(const core::Result<T>& result, core::FailureCode code) {
    CHECK_FALSE(result);
    if (!result) {
        CHECK(result.error().code == code);
        CHECK(result.error().operation == core::Operation::AdvanceTrial);
    }
}

TEST_CASE("Flat Newton line search uses the same exact StVK quartic at each dyadic fraction",
          "[R-05][N4-05][negative]") {
    Fixture setup;
    auto result = PgFlatLineSearch::prepare(setup.potential(), setup.point("-1"),
                                            setup.exact("1", "4"), 10, setup.limits, setup.plan);
    REQUIRE(result);
    auto search = std::move(result).value();

    core::ResourcePlan no_space{0};
    check_failure(search.next(setup.limits, no_space), core::FailureCode::ResourceExceeded);

    const auto full = search.next(setup.limits, setup.plan);
    REQUIRE(full);
    CHECK(full.value().step == setup.exact("1"));
    CHECK(full.value().potential.lower == setup.exact("1", "8"));
    CHECK(full.value().potential.upper == full.value().potential.lower);
    CHECK_FALSE(full.value().sufficient_decrease);

    const auto half = search.next(setup.limits, setup.plan);
    REQUIRE(half);
    CHECK(half.value().step == setup.exact("1", "2"));
    CHECK(half.value().potential.lower == setup.exact("-39", "128"));
    CHECK(half.value().potential.upper == half.value().potential.lower);
    CHECK(half.value().sufficient_decrease);

    // If the caller rejects the half step's orientation, it can try the next fraction.
    const auto quarter = search.next(setup.limits, setup.plan);
    REQUIRE(quarter);
    CHECK(quarter.value().step == setup.exact("1", "4"));
    CHECK(quarter.value().potential.upper == setup.exact("-431", "2048"));
    CHECK(quarter.value().sufficient_decrease);
    check_failure(search.next(setup.limits, setup.plan), core::FailureCode::NonlinearUnconverged);
    // NOLINTNEXTLINE(bugprone-use-after-move): moving clears the retained minimum step.
    check_failure(result.value().next(setup.limits, setup.plan),
                  core::FailureCode::StaleGeneration);
}

TEST_CASE("Flat Armijo checks upper trial and lower parent and slope bounds",
          "[R-05][N4-05][negative]") {
    Fixture setup;
    auto coefficients = setup.potential();
    const PgMaterialEnclosure uncertain_descent{setup.exact("-1"), setup.exact("0")};
    check_failure(PgFlatLineSearch::prepare(coefficients, uncertain_descent, setup.exact("1"), 2,
                                            setup.limits, setup.plan),
                  core::FailureCode::PrecisionUnresolved);
    check_failure(PgFlatLineSearch::prepare(coefficients, setup.point("-2"), setup.exact("1"), 2,
                                            setup.limits, setup.plan),
                  core::FailureCode::PrecisionUnresolved);

    auto parent_wide = setup.potential();
    parent_wide[0].lower = setup.exact("-2", "5");
    auto parent = PgFlatLineSearch::prepare(parent_wide, setup.point("-1"), setup.exact("1", "4"),
                                            2, setup.limits, setup.plan);
    REQUIRE(parent);
    REQUIRE(parent.value().next(setup.limits, setup.plan));
    const auto half_parent = parent.value().next(setup.limits, setup.plan);
    REQUIRE(half_parent);
    CHECK(half_parent.value().potential.upper == setup.exact("-39", "128"));
    CHECK_FALSE(half_parent.value().sufficient_decrease);
    check_failure(parent.value().next(setup.limits, setup.plan),
                  core::FailureCode::NonlinearUnconverged);

    const PgMaterialEnclosure wide_dual{setup.exact("-10000"), setup.exact("-1")};
    auto slope = PgFlatLineSearch::prepare(coefficients, wide_dual, setup.exact("1", "4"), 2,
                                           setup.limits, setup.plan);
    REQUIRE(slope);
    REQUIRE(slope.value().next(setup.limits, setup.plan));
    const auto half_slope = slope.value().next(setup.limits, setup.plan);
    REQUIRE(half_slope);
    CHECK_FALSE(half_slope.value().sufficient_decrease);

    coefficients[4].upper = setup.exact("8");
    auto trial = PgFlatLineSearch::prepare(coefficients, setup.point("-1"), setup.exact("1", "4"),
                                           3, setup.limits, setup.plan);
    REQUIRE(trial);
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source stop;
    REQUIRE(stop.request_stop());
    auto cancelled = setup.limits;
    cancelled.cancellation = stop.get_token();
    check_failure(trial.value().next(cancelled, setup.plan), core::FailureCode::Cancelled);
    const auto first = trial.value().next(setup.limits, setup.plan);
    REQUIRE(first);
    CHECK(first.value().step == setup.exact("1"));
    const auto half_trial = trial.value().next(setup.limits, setup.plan);
    REQUIRE(half_trial);
    CHECK(half_trial.value().potential.lower == setup.exact("-39", "128"));
    CHECK(half_trial.value().potential.upper == setup.exact("3", "16"));
    CHECK_FALSE(half_trial.value().sufficient_decrease);
}
} // namespace
