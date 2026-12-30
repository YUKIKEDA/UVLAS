#pragma once
#include "coupled/static_newton.hpp"
#include "coupled/transient_j1.hpp"

namespace uvlas::coupled::j1 {
// J1-D04. Construct a stationary, closed-window stencil. The two time
// labels index equal-age states, not a restartable physical trajectory.
// apply_fixed_age_linearization verifies the actual step and fixed point.
[[nodiscard]] numeric::Result<TransientParent::Owner>
steady_free_parent(const TransientModel&, const FreeEquilibrium&, const NewtonLimits&,
                   const TransientLimits&, const std::stop_token& stop = {},
                   numeric::ExecutionBudget* execution = nullptr) noexcept;
} // namespace uvlas::coupled::j1
