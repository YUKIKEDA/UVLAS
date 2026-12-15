#pragma once

#include <cstdint>
#include <stop_token>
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

// Only the backend changes coordinate order. The phase convention, component
// scales and returned basis always refer to the original order.
enum class CandidateOrder : std::uint8_t { Forward, Reverse };

// Inputs are the two independent planes of the scaled, symmetric K/M. The
// returned words have physical units and are ordered by ascending eigenvalue.
[[nodiscard]] core::Result<TwoWordGeneralizedCandidate> generalized_two_word_candidate(
    const PrecisionBuffer<double>& stiffness, const PrecisionBuffer<double>& mass,
    std::span<const double> component_scales, double eigenvalue_scale,
    core::NumericalGeneration generation, linear::BackendMemoryLimit memory,
    core::ResourcePlan& plan, CandidateOrder coordinates = CandidateOrder::Forward) noexcept;

struct TwoWordMatrixEnclosure {
    const PrecisionBuffer<double>& center;
    // Upper bound on sum_j |A(i,j) - center(i,j)| in physical units.
    std::span<const double> absolute_error_row_sums;
};

// Prove positive definiteness of the physical original mass, including its
// coefficient uncertainty. The shift is only used in the proof.
[[nodiscard]] core::Result<double> qualify_two_word_original_mass(TwoWordMatrixEnclosure mass,
                                                                  linear::BackendMemoryLimit memory,
                                                                  core::ResourcePlan&) noexcept;

struct TwoWordGeneralizedBounds {
    double residual;
    double normalization;
    double orthogonality;
};

// Evaluate the actual returned words in physical coordinates. The caller
// supplies symmetric original K/M enclosures and independently qualifies M.
[[nodiscard]] core::Result<TwoWordGeneralizedBounds>
bound_two_word_generalized(TwoWordMatrixEnclosure stiffness, TwoWordMatrixEnclosure mass,
                           const TwoWordGeneralizedCandidate&,
                           std::span<const double> component_scales, double eigenvalue_scale,
                           double mass_scale, std::stop_token cancellation,
                           core::ResourcePlan&) noexcept;

} // namespace uvlas::numerics::eigen::detail
