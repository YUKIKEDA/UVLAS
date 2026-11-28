#pragma once

#include "case_pg_chart.hpp"

#include <uvlas/structure/pg_rigid_support_rows.hpp>
#include <uvlas/structure/pg_shell_material.hpp>

namespace uvlas::coupling::detail {

struct CasePgFlatWrench {
    structure::PgShellCartesianEnclosure force_newtons;
    structure::PgShellCartesianEnclosure moment_newton_metres;
    structure::PgReferenceCallInfo work;
};

/// Observes the support's action on the structure in world axes. Preparation
/// proves that this support's rigid virtual work is attributable to its own rows.
class CasePgFlatReaction {
public:
    CasePgFlatReaction(CasePgFlatReaction&&) noexcept = default;
    CasePgFlatReaction& operator=(CasePgFlatReaction&&) noexcept = default;

    /// Exact origin in world SI coordinates. Uses the fixed chart of this Case.
    [[nodiscard]] static core::Result<CasePgFlatReaction>
    prepare(const CasePgChart&, structure::PgConstraintId support,
            const structure::PgCartesianExactPosition& world_origin_metres,
            const structure::PgRigidSupportLimits&, core::Workspace&, core::ResourcePlan&) noexcept;

    /// Enclose support force and moment for the exact accepted placement and
    /// original R0=f_e-f_L in global coefficient-triple order. Checks the
    /// accepted support positions and matches the exact midpoint to chart transpose.
    [[nodiscard]] core::Result<CasePgFlatWrench>
    recover(const CasePgChart&, structure::PgSparseChartInput accepted,
            std::span<const structure::PgShellCartesianEnclosure> original_residual,
            const structure::PgReferenceLimits&, core::Workspace&,
            core::ResourcePlan&) const noexcept;

private:
    using Position = structure::PgCartesianExactPosition;
    struct Generator {
        structure::ExactRational translation;
        Position lever;
    };
    CasePgFlatReaction(structure::PgSparseChartIdentity chart, std::size_t first,
                       core::PlannedBuffer<Generator>&& support,
                       core::PlannedBuffer<Position>&& translation,
                       core::PlannedBuffer<Position>&& lever) noexcept
        : chart_(chart),
          first_(first),
          support_(std::move(support)),
          translation_(std::move(translation)),
          lever_(std::move(lever)) {}

    structure::PgSparseChartIdentity chart_;
    std::size_t first_;
    // Store Cb and C(q−origin*b) over the support's original rows.
    core::PlannedBuffer<Generator> support_;
    // The same two generators lifted with exact zero free coordinates.
    core::PlannedBuffer<Position> translation_, lever_;
};

} // namespace uvlas::coupling::detail
