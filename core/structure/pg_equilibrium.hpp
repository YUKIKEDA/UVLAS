#pragma once
#include "numeric/execution.hpp"
#include "numeric/owned_array.hpp"
#include "structure/pg_plate_integration.hpp"
#include "structure/pg_static_llt.hpp"

#include <functional>

namespace uvlas::structure::shell {
struct PlateNewton {
    Rational force_scale, length_scale;                                 // N, m
    Rational force_tolerance, correction_tolerance, reaction_tolerance; // relative
    Rational minimum_step;
    unsigned iterations, line_trials;
    PgTraceLimits work; // accumulated outer vector work, per-action limits are separate
};
struct TensionRun {
    const PlateIntegration& integration;
    PlateLinear linear;
    numeric::ExecutionBudget& budget;
    std::function<numeric::Result<bool>(const PlateAction&, const PlateAction&)> observations;
};
struct PlateStep {
    Rational stretch, tip, support_force, potential;
    Rational force_error, correction, reaction_change; // absolute maxima in N, m, N
    Rational step, slope; // accepted fraction and directional derivative at parent
    unsigned trials;
};
struct PlateEquilibrium {
    PlateAction action;
    numeric::Array<PlateStep> accepted; // reference trial first
};
struct PlateFailure {
    numeric::Failure cause;
    std::optional<PlateEquilibrium> last_trial;
};
// Uniform tensile branch, nu=0, one fixed full-thickness support at s=0.
// The tangent correction is accepted only after testing every free equation.
// This continuous-moment solve does not certify a pair of finite rules.
[[nodiscard]] std::expected<PlateEquilibrium, PlateFailure>
solve_plate_tension(const PlateTrial&, const EndTraction&, const PlateNewton&, PlateLimits,
                    const std::stop_token& stop = {}, const TensionRun* run = nullptr) noexcept;
} // namespace uvlas::structure::shell
