#pragma once
#include "io/branch_metric.hpp"

namespace uvlas::io {
// The tangent and predictor remain fixed throughout each Newton step.
// The caller checks orientation against the previous tangent.
struct BranchPlane {
    BranchPoint prediction;
    BranchDirection tangent;
};
struct BranchAction {
    coupled::j1::FreeAction physical;
    coupled::j1::AgeBalance transport;
    // Last residual and Jacobian row divided by sqrt(norm_squared).
    // Store numerators and common normalizer exactly, never round the
    // two evaluations independently to decide the side of the plane.
    Rational residual_numerator, action_numerator, norm_squared;
    Rational wind_conversion;
};
[[nodiscard]] numeric::Result<BranchAction> linearize_branch(const BranchPlane&, const BranchPoint&,
                                                             coupled::transfer::Key,
                                                             const BranchDirection&, ExactLimits,
                                                             const coupled::j1::TangentLimits&,
                                                             const std::stop_token& = {}) noexcept;
} // namespace uvlas::io
