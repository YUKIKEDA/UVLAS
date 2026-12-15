#pragma once

#include "case_pg_chart.hpp"

namespace uvlas::coupling::detail {

struct CasePgFlatShellScales {
    core::Index position_declaration = -1, force_declaration = -1; ///< Indices in Numerics.scales.
    std::array<structure::ExactRational, 3> position, force; ///< World xyz, in metres and newtons.
};

struct CasePgFlatConstraintScales {
    std::array<structure::ExactRational, 3> position, reaction_force, reaction_moment;
    structure::ExactRational multiplier_work;
};

struct CasePgFlatNewtonLimits {
    std::uint64_t maximum_iterations, maximum_line_searches;
    structure::ExactRational absolute, relative, correction, minimum_step;
    structure::ExactRational force_balance_cap, constraint_position_cap;
};

/// Owns FD-10 declarations, physical slot order and policies for one exact fixed chart.
class CasePgFlatNewtonPolicy {
public:
    CasePgFlatNewtonPolicy(CasePgFlatNewtonPolicy&&) noexcept = default;
    CasePgFlatNewtonPolicy& operator=(CasePgFlatNewtonPolicy&&) noexcept = default;

    [[nodiscard]] io::SchemaIdentity source() const noexcept {
        return source_;
    }
    [[nodiscard]] structure::PgSparseChartIdentity chart_identity() const noexcept {
        return chart_;
    }
    [[nodiscard]] std::span<const core::Index> free_columns() const& noexcept {
        return columns_.values();
    }
    [[nodiscard]] std::span<const core::Index> free_columns() const&& = delete;
    [[nodiscard]] std::span<const structure::PgConstraintPatchLayout>
    original_layout() const& noexcept {
        return layout_.values();
    }
    [[nodiscard]] std::span<const structure::PgConstraintPatchLayout>
    original_layout() const&& = delete;
    [[nodiscard]] std::span<const CasePgFlatShellScales> shell_scales() const& noexcept {
        return shells_.values();
    }
    [[nodiscard]] std::span<const CasePgFlatShellScales> shell_scales() const&& = delete;
    [[nodiscard]] const std::optional<CasePgFlatConstraintScales>&
    constraint_scales() const& noexcept {
        return constraints_;
    }
    [[nodiscard]] const std::optional<CasePgFlatConstraintScales>&
    constraint_scales() const&& = delete;
    [[nodiscard]] const CasePgFlatNewtonLimits& newton() const& noexcept {
        return newton_;
    }
    [[nodiscard]] const CasePgFlatNewtonLimits& newton() const&& = delete;

    /// The trial owner supplies its operator context and its exact chart identity at each solve.
    [[nodiscard]] core::Result<numerics::linear::Scales>
    scales(structure::PgSparseChartIdentity, const numerics::linear::Context&) const& noexcept;
    [[nodiscard]] core::Result<numerics::linear::Scales>
    scales(structure::PgSparseChartIdentity, const numerics::linear::Context&) const&& = delete;
    [[nodiscard]] numerics::linear::Accuracy
    linear_accuracy(core::ObservationId residual, core::ObservationId backward) const noexcept;
    [[nodiscard]] numerics::linear::Limits linear_limits() const noexcept {
        return linear_limits_;
    }

private:
    friend class CaseFlatCheckpointGroups;
    friend core::Result<CasePgFlatNewtonPolicy>
    prepare_case_pg_flat_newton_policy(const io::SiCase&, const CasePgChart&,
                                       const structure::PgReferenceLimits&,
                                       core::ResourcePlan&) noexcept;

    CasePgFlatNewtonPolicy(io::SchemaIdentity source, structure::PgSparseChartIdentity chart,
                           CasePgFlatNewtonLimits newton, numerics::linear::Accuracy accuracy,
                           numerics::linear::Limits limits) noexcept
        : source_(source),
          chart_(chart),
          newton_(std::move(newton)),
          accuracy_(accuracy),
          linear_limits_(limits) {}

    io::SchemaIdentity source_;
    structure::PgSparseChartIdentity chart_;
    CasePgFlatNewtonLimits newton_;
    numerics::linear::Accuracy accuracy_;
    numerics::linear::Limits linear_limits_;
    core::PlannedBuffer<core::Index> columns_;
    core::PlannedBuffer<structure::PgConstraintPatchLayout> layout_;
    core::PlannedBuffer<CasePgFlatShellScales> shells_;
    std::optional<CasePgFlatConstraintScales> constraints_;
    core::PlannedBuffer<double> unknown_, residual_;
    core::PlannedBuffer<numerics::linear::UnitDimensions> unknown_units_, residual_units_;
};

/// Resolve static uniform shell scales through the Case-owned original chart.
[[nodiscard]] core::Result<CasePgFlatNewtonPolicy>
prepare_case_pg_flat_newton_policy(const io::SiCase&, const CasePgChart&,
                                   const structure::PgReferenceLimits&,
                                   core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
