#pragma once
#include "coupled/free_age.hpp"
#include "numeric/execution.hpp"
#include "numeric/gmres.hpp"
#include "structure/pg_plate_integration.hpp"

namespace uvlas::coupled::j1 {
struct NewtonCriteria {
    structure::PgTriple force, position;
    structure::Rational absolute, relative, correction, nonpenetration;
};
struct NewtonLimits {
    TangentLimits tangent;
    numeric::KrylovBudget krylov;
    structure::PgTraceLimits assembly;
    structure::shell::PlateRuleSpec primary, independent;
    structure::PgTraceLimits certification;
    double force_scale, length_scale, force_relative, correction_relative, observation_relative;
    unsigned iterations = 30, line_trials = 12;
    structure::Rational minimum_step{0};
    std::optional<NewtonCriteria> criteria{};
};
struct Step {
    double force, change, observation, fraction;
    unsigned actions;
};
struct State : Balance {
    transfer::Key key;
    structure::PgValues position;
    structure::PgValues applied; // signed aerodynamic RHS after chart transpose
    aero::detail::WingSolution wing;
    aero::detail::P1Usage induction;
    transfer::Widths conversion;
};
struct EquilibriumState {
    State solution;
    structure::PgValues free;
    std::vector<Step> history;
    structure::PgTraceId chart;
    structure::shell::Isotropic material;
    Conditions conditions;
    structure::Rational nonpenetration_scale;
};
struct Equilibrium : EquilibriumState {};
// Fixed-speed branch from the specified seed. No continuation across a
// singular point; failures, including line-search failure, own no solution.
[[nodiscard]] numeric::Result<Equilibrium>
solve(const structure::shell::PlateTrial&, structure::PgChartInput, const Conditions&,
      const NewtonLimits&, const std::stop_token& stop = {},
      numeric::ExecutionBudget* execution = nullptr) noexcept;
struct FreeEquilibrium {
    EquilibriumState branch;
    std::vector<AgePoint> wake;
    AgeBalance transport;
};
// SI velocity scales, absolute residual limits and independent position
// scales, fixed before iteration. A zero limit requires a certified zero.
struct TransportCriteria {
    structure::PgTriple scale, tolerance, wake_position;
};
[[nodiscard]] numeric::Result<FreeEquilibrium>
solve_free(const structure::shell::PlateTrial&, structure::PgChartInput, const Conditions&,
           std::span<const AgePoint>, const TransportCriteria&, const NewtonLimits&,
           const std::stop_token& stop = {},
           numeric::ExecutionBudget* execution = nullptr) noexcept;
// Predictor for a positive speed increment on the same fixed-direction,
// unforced free-wake branch. The returned state is only a Newton seed.
// The correction stores (delta U) dz/dU in chart then age-major order.
struct FreePrediction {
    structure::PgValues free;
    std::vector<AgePoint> wake;
    numeric::Correction increment;
};
[[nodiscard]] numeric::Result<FreePrediction>
predict_free(const structure::shell::PlateTrial&, const FreeEquilibrium&, const Conditions& target,
             const structure::Rational& relative_increment, const TransportCriteria&,
             const NewtonLimits&, const std::stop_token& stop = {},
             numeric::ExecutionBudget* execution = nullptr) noexcept;
namespace detail {
numeric::Result<State> projected_trial(const structure::shell::PlateTrial&, structure::PgChartInput,
                                       const structure::shell::PlateStiffness&,
                                       structure::PgTraceId, const Conditions&, const NewtonLimits&,
                                       const std::stop_token&,
                                       std::optional<std::span<const AgePoint>>,
                                       bool retain_applied = false) noexcept;
[[nodiscard]] numeric::Result<Balance>
aerodynamic_action(const structure::shell::PlateTrial&, const structure::PgValues&,
                   structure::PgChartInput, const Conditions&, const TangentLimits&,
                   const std::stop_token&, std::optional<std::span<const AgePoint>>,
                   std::span<const AgePoint>, AgeBalance*,
                   const aero::Position& delta_wind = {}) noexcept;
} // namespace detail
} // namespace uvlas::coupled::j1
