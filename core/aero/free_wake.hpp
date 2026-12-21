#pragma once
#include "aero/unsteady.hpp"
#include "numeric/gmres.hpp"

namespace uvlas::aero::detail {
struct FreeWakeLimits {
    // The optional P1 budget covers the whole call. Krylov storage and
    // action limits apply to each fixed Newton linearization.
    UnsteadyLimits endpoint;
    numeric::KrylovBudget krylov;
    double length_scale, residual_relative, correction_relative, backward_relative;
    unsigned iterations = 30, line_trials = 12;
};
struct FluidStep {
    double residual, correction, fraction, linear_residual, backward_error;
    unsigned callbacks, products, cycles;
};
struct FluidSolution {
    UnsteadySolution endpoint;
    std::vector<FluidStep> history; // includes the initial residual
    P1Usage usage;
};
// The bound frame, kinematics and all past states stay fixed. The
// positions are trial seeds, identified by Material, in any order.
// A converged aerodynamic block does not commit the mechanical step.
[[nodiscard]] numeric::Result<FluidSolution>
solve_free_wake(const UnsteadyInput&, const FreeWakeLimits&, std::stop_token = {}) noexcept;
} // namespace uvlas::aero::detail
