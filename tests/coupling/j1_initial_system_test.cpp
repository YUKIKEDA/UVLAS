#include "aero/local_geometry_bounds_private.hpp"
#include "aero/p1_interval_private.hpp"
#include "aero/p1_shared_kernel.hpp"
#include "coupling/j1_initial_system.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>

namespace {
namespace a = uvlas::aero::detail;
namespace p = a::p1;
namespace c = uvlas::coupling::detail;
namespace core = uvlas::core;
namespace num = uvlas::numerics;
namespace linear = num::linear;

class AlgebraicOnly final : public linear::ConsumerEvaluator<double> {
public:
    [[nodiscard]] num::SupportedPrecision supported_precision() const noexcept override {
        return num::SupportedPrecision::Binary64AndTwoWord;
    }
    [[nodiscard]] core::Result<core::ErrorCertificate>
    assess(const num::PrecisionBuffer<double>&, const num::PrecisionBuffer<double>&,
           const linear::Context&, const linear::ConsumerCheck& check,
           core::CertificateContext context) const override {
        return core::ErrorCertificate::unevaluated(context, check.budget);
    }
};

const linear::Context context{{{},
                               core::ModelGeneration{1},
                               core::GeometryGeneration{2},
                               core::ChartGeneration{3},
                               core::SparsityGeneration{4},
                               core::NumericalGeneration{5},
                               core::ScaleGeneration{6},
                               core::PrecisionGeneration{7},
                               core::Precision::Binary64,
                               core::WakePolicyGeneration{8},
                               core::TimeIntervalGeneration{9},
                               core::BackendGeneration{10}},
                              core::TrialId{11},
                              core::ScopeId{12},
                              core::ScopeId{13},
                              0.};
const linear::Limits limits{4, 1, 0, 5, linear::EstimateAdmission{1U << 20U}};
constexpr linear::Accuracy algebraic{
    linear::Norm::Infinity, 1e-26, 0., 1e-24, core::ObservationId{20}, core::ObservationId{21}};
constexpr c::J1InitialAccuracy exact_budget{0., 0., 1e-25, 0.};
const AlgebraicOnly algebraic_consumer;
const linear::Precision<double> precision{
    linear::RetainedPrecision{core::NumericalGeneration{31}}, {}, algebraic_consumer};
constexpr auto ram = 256U * 1024U;

a::ScaledEnclosure held(double value) {
    a::LocalRootScratch workspace;
    return a::enclose_p1_value(a::decode_p1_word(value), core::Precision::TwoWord, workspace);
}

double held_center(const a::ScaledEnclosure& value) {
    const auto center = value.center();
    if (const auto* single = std::get_if<a::SingleWord>(&center))
        return std::scalbn(single->value, value.exponent());
    const auto& pair = std::get<a::DoubleWord>(center);
    return std::scalbn(pair.high + pair.low, value.exponent());
}

template <std::size_t N>
void check_answer(const c::J1InitialSolution& answer, const std::array<double, N>& expected,
                  std::size_t original_rows = N) {
    REQUIRE(answer.original_residual.size() == original_rows);
    const auto& actual = answer.solved.values().storage();
    for (std::size_t i = 0; i < expected.size(); ++i) {
        CAPTURE(i);
        const auto center = std::visit(
            [i](const auto& words) {
                if constexpr (requires { words.lo; })
                    return words.hi.values()[i] + words.lo.values()[i];
                else
                    return words.values.values()[i];
            },
            actual);
        CHECK(center == Catch::Approx(expected[i]).margin(1e-14));
    }
    for (const auto& residual : answer.original_residual.values()) {
        if (!residual)
            FAIL("Every initial block row needs an original residual enclosure");
        const double bound = std::abs(held_center(*residual)) +
                             std::scalbn(residual->radius(), residual->exponent());
        CHECK(bound < 1e-24);
    }
}

auto rejected(const core::Result<c::J1InitialSolution>& answer, core::FailureCode code) {
    REQUIRE_FALSE(answer);
    if (!answer)
        CHECK(answer.error().code == code);
}
} // namespace

TEST_CASE("J1 initial acceleration, circulation rate and reaction share the original block",
          "[J1-D03][N4-05][N4-06][verification][negative]") {
    const std::array mass{held(4), held(1), held(1), held(3)};
    const std::array force_action{held(2), held(-1)};
    const std::array constraint{held(1), held(-2)};
    const std::array velocity{held(-3), held(2)};
    const std::array gamma{held(5)};
    const std::array force{held(5), held(-6)};
    const std::array known{held(-7)};
    const std::array acceleration_rhs{held(4)};
    const c::J1InitialRows source{{2, 1, 1}, mass,  force_action, constraint,      velocity,
                                  gamma,     force, known,        acceleration_rhs};
    constexpr std::array unknown_scales{2., 2., 4., 8.}, residual_scales{8., 8., 16., 4.};
    constexpr linear::UnitDimensions acceleration{1, 0, -2, 0, 0, 0, 0}, rate{2, 0, -2, 0, 0, 0, 0},
        reaction{1, 1, -2, 0, 0, 0, 0};
    constexpr std::array unknown_units{acceleration, acceleration, rate, reaction};
    constexpr std::array residual_units{reaction, reaction, acceleration, acceleration};
    const linear::Scales scales{unknown_scales, residual_scales, unknown_units, residual_units,
                                context};
    const auto run = [&](const c::J1InitialRows& rows, const c::J1InitialAccuracy& accuracy,
                         std::uint64_t steps, const std::stop_token& stop = {}) {
        core::ResourcePlan plan{ram};
        return c::solve_j1_initial_system(rows, scales, precision, algebraic, limits, accuracy,
                                          core::RhsGeneration{32}, steps, plan, stop);
    };
    const auto answer = run(source, exact_budget, 10'000);
    REQUIRE(answer);
    constexpr std::array expected{2., -1., 3., 4.};
    check_answer(*answer, expected);
    CHECK(answer->layout.constraint == 1);
    CHECK(answer->solved.certificate().context() == context);

    const auto completed = answer->interval_steps;
    CHECK(run(source, exact_budget, completed));
    rejected(run(source, exact_budget, completed - 1), core::FailureCode::ResourceExceeded);
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source stop;
    REQUIRE(stop.request_stop());
    rejected(run(source, exact_budget, 10'000, stop.get_token()), core::FailureCode::Cancelled);
    auto wrong_shape = source;
    wrong_shape.velocity_derivative = std::span{velocity}.first(1);
    rejected(run(wrong_shape, exact_budget, 10'000), core::FailureCode::InvalidInput);

    auto uncertain = source;
    a::LocalRootScratch workspace;
    const auto radius = a::decode_p1_word(0x1p-22);
    p::Work work{0, 20, {}};
    const auto center = p::integer(2);
    auto uncertain_force = force_action;
    uncertain_force[0] = a::enclose_p1_value(
        {p::subtract(center, radius, work).lower, p::add(center, radius, work).upper},
        core::Precision::TwoWord, workspace);
    uncertain.noncirculatory_load = uncertain_force;
    rejected(run(uncertain, exact_budget, 10'000), core::FailureCode::PrecisionUnresolved);
    auto admitted_projection = exact_budget;
    admitted_projection.matrix_projection = 1e-5;
    // The projected numerical solution can pass its algebraic solve while the
    // original structural-force interval exceeds the independent budget.
    rejected(run(uncertain, admitted_projection, 10'000), core::FailureCode::PrecisionUnresolved);
    check_answer(*answer, expected);
}

TEST_CASE("J1 unrestrained block keeps circulation and acceleration low words",
          "[J1-D03][N4-06][verification]") {
    const std::array mass{held(3)}, zero{held(0)}, gamma{held(7)}, force{held(1)}, known{held(-5)};
    const c::J1InitialRows source{{1, 1, 0}, mass, zero, {}, zero, gamma, force, known, {}};
    constexpr std::array scales_value{1., 1.};
    constexpr std::array unknown_units{linear::UnitDimensions{1, 0, -2, 0, 0, 0, 0},
                                       linear::UnitDimensions{2, 0, -2, 0, 0, 0, 0}};
    constexpr std::array residual_units{linear::UnitDimensions{1, 1, -2, 0, 0, 0, 0},
                                        linear::UnitDimensions{1, 0, -2, 0, 0, 0, 0}};
    const linear::Scales scales{scales_value, scales_value, unknown_units, residual_units, context};
    core::ResourcePlan plan{ram};
    const auto answer =
        c::solve_j1_initial_system(source, scales, precision, algebraic, limits, exact_budget,
                                   core::RhsGeneration{33}, 1'000, plan);
    REQUIRE(answer);
    check_answer(*answer, std::array{1. / 3., 5. / 7.});
    const auto* words = std::get_if<num::TwoWord<double>>(&answer->solved.values().storage());
    REQUIRE(words != nullptr);
    CHECK(words->lo.values()[0] != 0.);
    CHECK(words->lo.values()[1] != 0.);
}

TEST_CASE("J1 replays dependent acceleration rows and restores original multiplier order",
          "[J1-D03][N4-06][verification][negative]") {
    const std::array mass{held(4), held(1), held(1), held(3)};
    const std::array load{held(2), held(-1)}, velocity{held(-3), held(2)}, force{held(5), held(-6)};
    const std::array gamma{held(5)}, known{held(-7)};
    const std::array<std::optional<a::ScaledEnclosure>, 6> constraint{held(1), held(-2), held(-2),
                                                                      held(4), held(0),  held(0)};
    const std::array rhs{held(4), held(-8), held(0)};
    constexpr std::array<std::size_t, 1> pivot{1};
    const c::J1InitialRows rows{{2, 1, 3}, mass,  load,  constraint, velocity,
                                gamma,     force, known, rhs,        std::span{pivot}};
    constexpr std::array unknown{2., 2., 4., 16., 8., 1.};
    constexpr std::array residual{8., 8., 16., 2., 4., 1.};
    constexpr linear::UnitDimensions acceleration{1, 0, -2, 0, 0, 0, 0}, rate{2, 0, -2, 0, 0, 0, 0},
        reaction{1, 1, -2, 0, 0, 0, 0};
    constexpr std::array unknown_units{acceleration, acceleration, rate,
                                       reaction,     reaction,     reaction};
    constexpr std::array residual_units{reaction,     reaction,     acceleration,
                                        acceleration, acceleration, acceleration};
    const linear::Scales scales{unknown, residual, unknown_units, residual_units, context};
    auto larger = limits;
    larger.maximum_order = 5;
    const auto solve = [&](const c::J1InitialRows& input) {
        core::ResourcePlan plan{ram};
        return c::solve_j1_initial_system(input, scales, precision, algebraic, larger, exact_budget,
                                          core::RhsGeneration{33}, 10'000, plan);
    };
    const auto answer = solve(rows);
    REQUIRE(answer);
    check_answer(*answer, std::array{2., -1., 3., -2.}, 6);
    REQUIRE(answer->original_multipliers.size() == 3);
    const auto multipliers = answer->original_multipliers.values();
    CHECK(multipliers[0] == std::array{0., 0.});
    CHECK(multipliers[1][0] + multipliers[1][1] == Catch::Approx(-2.));
    CHECK(multipliers[2] == std::array{0., 0.});

    auto changed = rows;
    const std::array contradictory{held(5), held(-8), held(0)};
    changed.acceleration_rhs = contradictory;
    rejected(solve(changed), core::FailureCode::LinearUnconverged);
    const std::array contradictory_zero{held(4), held(-8), held(1)};
    changed.acceleration_rhs = contradictory_zero;
    rejected(solve(changed), core::FailureCode::LinearUnconverged);
    changed = rows;
    auto incomplete = constraint;
    incomplete[0].reset();
    changed.constraint = incomplete;
    rejected(solve(changed), core::FailureCode::InvalidInput);
    constexpr std::array<std::size_t, 2> duplicate{1, 1};
    changed = rows;
    changed.independent_constraints = std::span{duplicate};
    rejected(solve(changed), core::FailureCode::InvalidInput);

    // Two omitted rows each use 75% of their original tolerance. Their
    // contribution is acceptable in infinity norm but exceeds the L2 budget.
    auto norm_rows = rows;
    const std::array subunit{held(5.5), held(-8), held(.75)};
    norm_rows.acceleration_rhs = subunit;
    auto row_budget = exact_budget;
    row_budget.original_absolute = 1.;
    auto check_norm = [&](linear::Norm norm) {
        core::ResourcePlan plan{ram};
        auto requested = algebraic;
        requested.norm = norm;
        return c::solve_j1_initial_system(norm_rows, scales, precision, requested, larger,
                                          row_budget, core::RhsGeneration{33}, 10'000, plan);
    };
    CHECK(check_norm(linear::Norm::Infinity));
    rejected(check_norm(linear::Norm::L2), core::FailureCode::LinearUnconverged);
}

TEST_CASE("J1 expands original PG triples without exchanging Cartesian axes",
          "[J1-D03][N4-06][verification][negative]") {
    const std::array mass{held(4), held(0), held(0), held(0), held(3),
                          held(0), held(0), held(0), held(2)};
    const std::array load{held(2), held(-1), held(.5)};
    const std::array velocity{held(-3), held(2), held(1)};
    const std::array force{held(13), held(-1), held(5)};
    const std::array gamma{held(5)}, known{held(15)};
    const std::array rhs{held(2), held(-1), held(3), held(4), held(-2),
                         held(6), held(0),  held(0), held(0)};
    constexpr std::array<std::size_t, 4> offsets{0, 1, 2, 2};
    constexpr std::array<std::size_t, 2> columns{0, 0};
    constexpr std::array<std::size_t, 3> pivots{3, 4, 5};
    const std::array coefficients{held(1), held(2)};
    const c::J1CartesianConstraints constraint{offsets, columns, coefficients};
    const c::J1InitialRows rows{{3, 1, 9}, mass,  load,  {},  velocity,
                                gamma,     force, known, rhs, std::span{pivots},
                                constraint};
    std::array<double, 13> scales_value{};
    scales_value.fill(1.);
    constexpr linear::UnitDimensions acceleration{1, 0, -2, 0, 0, 0, 0}, rate{2, 0, -2, 0, 0, 0, 0},
        reaction{1, 1, -2, 0, 0, 0};
    std::array<linear::UnitDimensions, 13> unknown_units{}, residual_units{};
    unknown_units.fill(reaction);
    residual_units.fill(acceleration);
    std::fill_n(unknown_units.begin(), 3, acceleration);
    std::fill_n(residual_units.begin(), 3, reaction);
    unknown_units[3] = rate;
    const linear::Scales scales{scales_value, scales_value, unknown_units, residual_units, context};
    auto larger = limits;
    larger.maximum_order = 7;
    const auto solve = [&](const c::J1InitialRows& input) {
        core::ResourcePlan plan{ram};
        return c::solve_j1_initial_system(input, scales, precision, algebraic, larger, exact_budget,
                                          core::RhsGeneration{34}, 20'000, plan);
    };
    const auto answer = solve(rows);
    REQUIRE(answer);
    check_answer(*answer, std::array{2., -1., 3., -2., .5, 2., -1.}, 13);
    REQUIRE(answer->original_multipliers.size() == 9);
    for (const auto i : {0U, 1U, 2U, 6U, 7U, 8U})
        CHECK(answer->original_multipliers.values()[i] == std::array{0., 0.});

    auto damaged = rows;
    auto wrong_rhs = rhs;
    wrong_rhs[1] = held(-2);
    damaged.acceleration_rhs = wrong_rhs;
    rejected(solve(damaged), core::FailureCode::LinearUnconverged);
    damaged = rows;
    constexpr std::array<std::size_t, 4> unordered{0, 2, 1, 2};
    damaged.cartesian_constraints = c::J1CartesianConstraints{unordered, columns, coefficients};
    rejected(solve(damaged), core::FailureCode::InvalidInput);
}

TEST_CASE("J1 solves and replays coupled acceleration with the original scalar PG mass",
          "[J1-D03][SH-D03][N4-06][verification][negative]") {
    const std::array mass{held(4), held(1), held(3)};
    const std::array load{held(2), held(-1), held(0), held(1), held(0), held(-1)};
    const std::array velocity{held(-3), held(2), held(1), held(-1), held(4), held(0)};
    const std::array force{held(8), held(-4), held(13), held(12), held(-7), held(8)};
    const std::array gamma{held(5)}, known{held(7)};
    const c::J1InitialRows rows{{6, 1, 0}, {},    load, {}, velocity, gamma,
                                force,     known, {},   {}, {},       c::J1CartesianMass{mass}};
    constexpr linear::UnitDimensions acceleration{1, 0, -2, 0, 0, 0, 0},
        circulation_rate{2, 0, -2, 0, 0, 0, 0}, force_units{1, 1, -2, 0, 0, 0, 0};
    constexpr std::array unknown{acceleration, acceleration, acceleration,    acceleration,
                                 acceleration, acceleration, circulation_rate};
    constexpr std::array residual{force_units, force_units, force_units, force_units,
                                  force_units, force_units, acceleration};
    constexpr std::array scales_value{1., 1., 1., 1., 1., 1., 1.};
    const linear::Scales scales{scales_value, scales_value, unknown, residual, context};
    auto solver_limits = limits;
    solver_limits.maximum_order = 7;
    const auto solve = [&](const c::J1InitialRows& input) {
        core::ResourcePlan plan{ram};
        return c::solve_j1_initial_system(input, scales, precision, algebraic, solver_limits,
                                          exact_budget, core::RhsGeneration{35}, 20'000, plan);
    };
    const auto answer = solve(rows);
    REQUIRE(answer);
    check_answer(*answer, std::array{2., -1., 3., 4., -2., 1., 2.});

    auto damaged = rows;
    damaged.cartesian_mass = c::J1CartesianMass{std::span{mass}.first(2)};
    rejected(solve(damaged), core::FailureCode::InvalidInput);
    damaged = rows;
    damaged.mass = mass;
    rejected(solve(damaged), core::FailureCode::InvalidInput);
}
