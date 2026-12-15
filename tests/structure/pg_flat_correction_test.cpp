#include "../numerics/sparse_test_support.hpp"
#include "pg_flat_correction.hpp"

namespace {
namespace pg = uvlas::structure;
using pg::detail::PgFlatNewtonCorrection;
using pg::detail::solve_pg_flat_correction;
using namespace sparse_test;

constexpr std::uint64_t bytes = 64ULL << 20U;
const pg::PgReferenceLimits arithmetic{{256, 256, 256, 8, 8, 8192, 32768,
                                        pg::ExactEstimateAdmission{bytes},
                                        pg::ExactTimingMode::Disabled},
                                       10000,
                                       1000,
                                       {}};

pg::ExactRational exact(std::string_view numerator, std::string_view denominator,
                        core::ResourcePlan& plan) {
    return take(
        pg::ExactRational::from_integer_pair(numerator, denominator, arithmetic.algebra, plan));
}

void check_failure(const core::Result<PgFlatNewtonCorrection>& result, core::FailureCode code) {
    CHECK_FALSE(result);
    if (!result) {
        CHECK(result.error().code == code);
        CHECK(result.error().operation == core::Operation::AdvanceTrial);
    }
}

TEST_CASE("A sparse flat correction is rechecked in the entire physical tangent enclosure",
          "[R-05][N4-05][negative]") {
    Fixture fixture{2};
    const std::array<Triplet, 2> diagonal{{{0, 0, 1}, {1, 1, 1}}};
    auto center = fixture.matrix(2, diagonal);
    const SparseOperator original{center, context()};
    const std::array radii{3.0 / 32, 3.0 / 32};
    const std::array input{1.0, 1.0};
    auto rhs_buffer = fixture.rhs(2, 1, input);
    const Rhs<double> rhs{rhs_buffer, context(), core::RhsGeneration{91}};
    const std::array<pg::PgMaterialEnclosure, 2> exact_rhs{{
        {exact("1", "1", fixture.plan), exact("1", "1", fixture.plan)},
        {exact("1", "1", fixture.plan), exact("1", "1", fixture.plan)},
    }};
    bool uncertain_tangent = true;
    auto correct = [&](const SparseOperator& op, std::span<const double> radius, Norm norm,
                       double backward_tolerance, double absolute_tolerance = 1.0 / 8) {
        auto policy = accuracy(norm);
        policy.absolute_tolerance = absolute_tolerance;
        policy.componentwise_backward_tolerance = backward_tolerance;
        const auto scales = fixture.scales();
        return solve_pg_flat_correction({op, radius, rhs, exact_rhs, scales}, fixture.precision(),
                                        policy, limits(), arithmetic, fixture.plan,
                                        &uncertain_tangent);
    };

    // The untouched center gives x=(1,1). The physical rows each have
    // absolute residual bound 3/32, so scaled norm∞=3/4, norm2²=9/8.
    const auto infinity = take(correct(original, radii, Norm::Infinity, 1));
    CHECK_FALSE(uncertain_tangent);
    CHECK(infinity.tangent_radius_norm_upper >= 3.0 / 32);
    CHECK(values(infinity.solution)[0] == 1.0);
    CHECK(values(infinity.solution)[1] == 1.0);
    check_failure(correct(original, radii, Norm::L2, 1), core::FailureCode::PrecisionUnresolved);
    CHECK_FALSE(uncertain_tangent);
    fixture.residual[1] = 2;
    REQUIRE(correct(original, radii, Norm::L2, 1));
    // The backward-error allowance 1/32 times (1 + 29/32) is below 3/32.
    check_failure(correct(original, radii, Norm::Infinity, 1.0 / 32),
                  core::FailureCode::PrecisionUnresolved);
    CHECK(uncertain_tangent);
    // Loose residual/backward budgets cannot establish positive definiteness.
    const std::array wide{2.0, 2.0};
    check_failure(correct(original, wide, Norm::Infinity, 10, 10),
                  core::FailureCode::PrecisionUnresolved);
    CHECK_FALSE(uncertain_tangent);
    auto foreign = context();
    foreign.trial = core::TrialId{12};
    check_failure(correct(SparseOperator{center, foreign}, radii, Norm::Infinity, 1),
                  core::FailureCode::StaleGeneration);
}

TEST_CASE("Flat correction accumulates signed off-diagonal terms before bounding each row",
          "[R-05][N4-05][negative]") {
    Fixture fixture{2};
    const std::array<Triplet, 4> entries{{{0, 0, 2}, {1, 0, -1}, {0, 1, -1}, {1, 1, 2}}};
    const auto matrix = fixture.matrix(2, entries);
    const SparseOperator original{matrix, context()};
    const std::array radii{0.125, 0.0625, 0.0625, 0.125};
    const auto input = fixture.rhs(2, 1, std::array{3.0, -3.0});
    const Rhs<double> rhs{input, context(), core::RhsGeneration{91}};
    const std::array<pg::PgMaterialEnclosure, 2> bounds{{
        {exact("3", "1", fixture.plan), exact("3", "1", fixture.plan)},
        {exact("-3", "1", fixture.plan), exact("-3", "1", fixture.plan)},
    }};
    const auto scales = fixture.scales();
    const auto solve = [&](double tolerance) {
        auto policy = accuracy(Norm::Infinity);
        policy.absolute_tolerance = 0.25;
        policy.componentwise_backward_tolerance = tolerance;
        return solve_pg_flat_correction({original, radii, rhs, bounds, scales}, fixture.precision(),
                                        policy, limits(), arithmetic, fixture.plan);
    };
    // x=(1,-1). Each row has residual radius 3/16 and denominator
    // floor 3 + (2 - 1/8) + (1 - 1/16) = 93/16. Its ratio is 1/31.
    REQUIRE(solve(1.0 / 30));
    check_failure(solve(1.0 / 32), core::FailureCode::PrecisionUnresolved);
}

TEST_CASE(
    "Flat correction qualification treats both retained words and exact RHS bounds as physical",
    "[R-05][N4-05][negative]") {
    Fixture fixture{1};
    const std::array<Triplet, 1> diagonal{{{0, 0, 1}}};
    auto center = fixture.matrix(1, diagonal);
    const SparseOperator original{center, context()};
    auto high = take(DenseReal::copy({1, 1, 1}, std::array{1.0}, fixture.plan, operation));
    auto low = take(DenseReal::copy({1, 1, 1}, std::array{0x1p-54}, fixture.plan, operation));
    auto buffer = take(PrecisionBuffer<double>::two_word(std::move(high), std::move(low),
                                                         core::NumericalGeneration{90}));
    const Rhs<double> rhs{buffer, context(), core::RhsGeneration{91}};
    auto policy = accuracy();
    policy.absolute_tolerance = 0;
    policy.relative_tolerance = 0;
    policy.componentwise_backward_tolerance = 0;
    const std::array<pg::PgMaterialEnclosure, 1> rhs_exact{{
        {exact("18014398509481985", "18014398509481984", fixture.plan),
         exact("18014398509481985", "18014398509481984", fixture.plan)},
    }};
    auto correct = [&](const std::array<double, 1>& radii, core::ResourcePlan& plan) {
        const auto scales = fixture.scales();
        return solve_pg_flat_correction({original, radii, rhs, rhs_exact, scales},
                                        fixture.precision(), policy, limits(), arithmetic, plan);
    };
    const auto result = take(correct({0.0}, fixture.plan));
    CHECK(result.solution.values().precision() == core::Precision::TwoWord);
    // A positive radius that would disappear in binary64 addition to 1 is still effective.
    check_failure(correct({0x1p-100}, fixture.plan), core::FailureCode::PrecisionUnresolved);
    core::ResourcePlan empty{0};
    check_failure(correct({0.0}, empty), core::FailureCode::ResourceExceeded);
}
} // namespace
