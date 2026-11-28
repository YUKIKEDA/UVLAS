#pragma once

#include "case_pg_flat_elastic.hpp"
#include "structure/pg_flat_sparse_tangent.hpp"

#include <optional>

namespace uvlas::coupling::detail {

struct CasePgFlatTrialPatch {
    CaseStaticPgPointPatch bound;
    const CasePgFlatElastic& elasticity;
    const CasePgLateralTractionForce& force;
};

struct CasePgFlatTrialLimits {
    structure::PgReferenceLimits arithmetic; ///< Shared placement, orientation and action budget.
    structure::PgReferenceLimits constraint_call;
    std::uint64_t maximum_volumes;
    std::uint64_t maximum_subdivisions;
};

struct CasePgFlatDirectionalPotential {
    std::array<structure::PgMaterialEnclosure, 5> coefficients; ///< Ascending order in alpha.
    structure::PgReferenceCallInfo work;
};

/// Own the gradients and original residual of one admissible fixed-chart trial.
/// The chart's patches and prepared material/rule owners remain borrowed and
/// immutable for the life of this object. The dead load is consumed at preparation.
class CasePgFlatTrial final : public structure::detail::PgFlatOriginalTangent {
public:
    CasePgFlatTrial(CasePgFlatTrial&&) noexcept = default;
    CasePgFlatTrial& operator=(CasePgFlatTrial&&) noexcept = default;

    [[nodiscard]] static core::Result<CasePgFlatTrial>
    prepare(const CasePgChart&, std::span<const CasePgFlatTrialPatch>,
            structure::PgSparseChartInput placement_metres, const CasePgFlatTrialLimits&,
            core::Workspace&, core::ResourcePlan&) noexcept;

    [[nodiscard]] structure::detail::PgFlatOriginalResidual residual() const& noexcept {
        return {chart_, residual_.values()};
    }
    [[nodiscard]] structure::detail::PgFlatOriginalResidual residual() const&& = delete;

    [[nodiscard]] const structure::PgMaterialEnclosure& potential() const& noexcept {
        return potential_;
    }
    [[nodiscard]] const structure::PgMaterialEnclosure& potential() const&& = delete;

    [[nodiscard]] structure::PgReferenceCallInfo work() const noexcept {
        return work_;
    }

    /// Total potential along original coordinates q + alpha * direction.
    /// The linear coefficient preserves the full original residual interval.
    [[nodiscard]] core::Result<CasePgFlatDirectionalPotential>
    directional_potential(structure::PgSparseChartInput direction,
                          const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

    /// Assemble one original upper triangle for every native scalar column.
    /// The result can be reused by the chart reducer without reintegrating elasticity.
    [[nodiscard]] core::Result<structure::detail::PgFlatSparseTangent>
    assemble_native_tangent(std::uint64_t maximum_entries, const structure::PgReferenceLimits&,
                            core::ResourcePlan&) const noexcept;

    /// Evaluate the actual original structural tangent on one
    /// full-chart coefficient direction. A dead load contributes no tangent.
    [[nodiscard]] core::Result<core::PlannedBuffer<structure::PgCartesianExactPosition>>
    apply(structure::PgSparseChartInput original_direction, const structure::PgReferenceLimits&,
          core::ResourcePlan&) const noexcept override;

private:
    using Gradient = structure::detail::PgFlatVolumeGradient;
    struct Patch {
        std::optional<CaseStaticPgPointPatch> bound;
        const CasePgFlatElastic* elasticity{};
        structure::PgConstraintPatchLayout layout;
        core::PlannedBuffer<std::optional<Gradient>> volumes;
    };

    CasePgFlatTrial(structure::PgSparseChartIdentity chart, core::PlannedBuffer<Patch>&& patches,
                    core::PlannedBuffer<structure::PgShellCartesianEnclosure>&& residual,
                    structure::PgMaterialEnclosure&& potential, std::uint64_t retained_rationals,
                    structure::PgReferenceCallInfo accounting) noexcept
        : chart_(chart),
          patches_(std::move(patches)),
          residual_(std::move(residual)),
          potential_(std::move(potential)),
          retained_rationals_(retained_rationals),
          work_(accounting) {}

    structure::PgSparseChartIdentity chart_;
    core::PlannedBuffer<Patch> patches_;
    core::PlannedBuffer<structure::PgShellCartesianEnclosure> residual_;
    structure::PgMaterialEnclosure potential_;
    std::uint64_t retained_rationals_;
    structure::PgReferenceCallInfo work_;
};

} // namespace uvlas::coupling::detail
