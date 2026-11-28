#pragma once

#include <uvlas/numerics/backend_memory.hpp>
#include <uvlas/numerics/precision.hpp>

namespace uvlas::numerics::eigen::detail {

// Candidate only. A successful backend call does not qualify the original
// mass, the residual, the returned words, or the physical mode coverage.
struct TwoWordGeneralizedCandidate {
    PrecisionBuffer<double> eigenvalues;
    PrecisionBuffer<double> basis;
    linear::BackendAdmission admission;
};

// Inputs are the two independent planes of the scaled, symmetric K/M. The
// returned words have physical units and are ordered by ascending eigenvalue.
[[nodiscard]] core::Result<TwoWordGeneralizedCandidate> generalized_two_word_candidate(
    const PrecisionBuffer<double>& stiffness, const PrecisionBuffer<double>& mass,
    std::span<const double> component_scales, double eigenvalue_scale,
    core::NumericalGeneration generation, linear::BackendMemoryLimit memory,
    core::ResourcePlan& plan) noexcept;

} // namespace uvlas::numerics::eigen::detail
