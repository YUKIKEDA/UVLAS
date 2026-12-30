#pragma once
#include "coupled/arc_newton.hpp"
#include "io/branch_plane.hpp"

namespace uvlas::io {
// Allowed speed domain and bound on the normalized arclength residual.
struct BranchCorrection {
    Rational lower, upper, tolerance;
    ExactLimits each;
};
[[nodiscard]] numeric::Result<coupled::j1::ArcResult>
correct_branch(const BranchPlane&, coupled::transfer::Key, const BranchCorrection&,
               const coupled::j1::NewtonLimits&, const std::stop_token& = {},
               numeric::ExecutionBudget* = nullptr) noexcept;
} // namespace uvlas::io
