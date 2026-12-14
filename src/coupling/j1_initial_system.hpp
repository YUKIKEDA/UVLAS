#pragma once

#include "aero/local_geometry_packet.hpp"

#include <array>
#include <concepts>
#include <optional>
#include <ranges>
#include <uvlas/numerics/linear_solve.hpp>

namespace uvlas::coupling::detail {

struct J1InitialLayout {
    std::size_t acceleration, circulation, constraint;
};

/// A synchronous view of either contiguous values or resource-planned slots.
class J1Enclosures {
public:
    using Value = aero::detail::ScaledEnclosure;

    J1Enclosures() = default;

    template <std::ranges::contiguous_range Range>
        requires std::ranges::borrowed_range<Range> &&
                 (std::same_as<std::ranges::range_value_t<Range>, Value> ||
                  std::same_as<std::ranges::range_value_t<Range>, std::optional<Value>>)
    J1Enclosures(Range&& range) noexcept {
        if constexpr (std::same_as<std::ranges::range_value_t<Range>, Value>)
            values_ = std::span<const Value>{range};
        else
            slots_ = std::span<const std::optional<Value>>{range};
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return values_.empty() ? slots_.size() : values_.size();
    }
    [[nodiscard]] const Value* value(std::size_t index) const noexcept {
        if (!values_.empty())
            return index < values_.size() ? &values_[index] : nullptr;
        if (index >= slots_.size())
            return nullptr;
        const auto& slot = slots_[index];
        return slot ? &*slot : nullptr;
    }

private:
    std::span<const Value> values_;
    std::span<const std::optional<Value>> slots_;
};

/// CSR over original PG triples. Each value acts on the same axis of a
/// coordinate triple; cross-axis entries are exactly zero.
struct J1CartesianConstraints {
    std::span<const std::size_t> offsets, columns;
    J1Enclosures coefficients;
};

/// Consistent scalar PG mass in lower-triangular row order. Each entry acts
/// on equal Cartesian axes, with exact zero coupling between different axes.
struct J1CartesianMass {
    J1Enclosures lower;
};

/// Original SI coefficient enclosures, row-major within each separate block.
/// The caller supplies AD and d for its qualified initialization policy.
struct J1InitialRows {
    J1InitialLayout layout{};
    J1Enclosures mass;                   ///< M, a × a.
    J1Enclosures noncirculatory_load;    ///< H, a × gamma.
    J1Enclosures constraint;             ///< G, c × a.
    J1Enclosures velocity_derivative;    ///< B, gamma × a.
    J1Enclosures circulation_derivative; ///< AD, gamma × gamma.
    J1Enclosures force, known_derivative, acceleration_rhs;
    /// When provided, the certified independent original rows in multiplier order.
    /// Both the input scales and the original-residual output keep all rows.
    std::optional<std::span<const std::size_t>> independent_constraints = std::nullopt;
    std::optional<J1CartesianConstraints> cartesian_constraints = std::nullopt;
    /// Supply this or the dense original mass block.
    std::optional<J1CartesianMass> cartesian_mass = std::nullopt;
};

struct J1InitialAccuracy {
    double matrix_projection; ///< Multiplier of residual scale divided by unknown scale.
    double rhs_projection;    ///< Multiplier of the physical residual scale.
    double original_absolute, original_relative;
};

struct J1InitialSolution {
    J1InitialLayout layout{};
    numerics::linear::Solution<double> solved; ///< a0, Gamma-dot0, selected multipliers.
    core::PlannedBuffer<std::array<double, 2>>
        original_multipliers; ///< High and low words in original row order.
    core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>> original_residual;
    std::uint64_t interval_steps{}; ///< Assembly and replay work, separate from dense solve limits.
    double normalized_original_upper{};
};

/// Solve the adopted initial block simultaneously, then qualify the retained
/// solution against the original coefficient and RHS enclosures.
[[nodiscard]] core::Result<J1InitialSolution>
solve_j1_initial_system(const J1InitialRows&, const numerics::linear::Scales&,
                        const numerics::linear::Precision<double>&,
                        const numerics::linear::Accuracy&, const numerics::linear::Limits&,
                        const J1InitialAccuracy&, core::RhsGeneration,
                        std::uint64_t maximum_interval_steps, core::ResourcePlan&,
                        const std::stop_token& = {}) noexcept;

/// Select the original RHS word count independently from the Binary64 matrix backend.
[[nodiscard]] core::Result<J1InitialSolution>
solve_j1_initial_system(const J1InitialRows&, const numerics::linear::Scales&,
                        const numerics::linear::Precision<double>&,
                        const numerics::linear::Accuracy&, const numerics::linear::Limits&,
                        const J1InitialAccuracy&, core::RhsGeneration,
                        std::uint64_t maximum_interval_steps, core::ResourcePlan&,
                        const std::stop_token&, core::Precision rhs_precision) noexcept;

struct J1EndpointBalanceSolution {
    numerics::linear::Solution<double> acceleration_and_multipliers;
    core::PlannedBuffer<std::array<double, 2>> original_multipliers;
    core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>> original_residual;
    std::uint64_t interval_steps{};
};

struct J1EndpointRefinement {
    core::RhsGeneration rhs;
    core::NumericalGeneration retained_solution;
};

/// Recover the physical endpoint acceleration from M, G, the retained endpoint
/// force, and the acceleration constraint RHS. The circulation extent must be zero.
/// If the original residual fails, an explicit distinct RHS generation allows
/// one correction against the original coefficients using the same factors.
[[nodiscard]] core::Result<J1EndpointBalanceSolution> solve_j1_endpoint_balance(
    const J1InitialRows&, const numerics::linear::Scales&,
    const numerics::linear::Precision<double>&, const numerics::linear::Accuracy&,
    const numerics::linear::Limits&, const J1InitialAccuracy&, core::RhsGeneration,
    std::uint64_t maximum_interval_steps, core::ResourcePlan&, const std::stop_token& = {},
    std::optional<J1EndpointRefinement> refinement = {}) noexcept;

struct J1ProjectionRelative {
    double matrix, rhs;
};

/// Add the Case's explicit relative projection allocation to the absolute
/// coefficient and RHS budgets. Original-system solution accuracy is unchanged.
[[nodiscard]] core::Result<J1EndpointBalanceSolution> solve_j1_endpoint_balance(
    const J1InitialRows&, const numerics::linear::Scales&,
    const numerics::linear::Precision<double>&, const numerics::linear::Accuracy&,
    const numerics::linear::Limits&, const J1InitialAccuracy&, core::RhsGeneration,
    std::uint64_t maximum_interval_steps, core::ResourcePlan&, const std::stop_token&,
    std::optional<J1EndpointRefinement>, J1ProjectionRelative) noexcept;

} // namespace uvlas::coupling::detail
