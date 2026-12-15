#pragma once

#include "case_material_surface_model.hpp"
#include "case_pg_flat_momentum.hpp"

namespace uvlas::coupling::detail {

struct PgFlatAeroLimits {
    structure::PgReferenceLimits assembly;
    structure::PgReferenceLimits projection_call;
    structure::PgVolumePositionLimits transfer_call;
    std::uint64_t maximum_contributions{};
};

struct PgFlatAeroBalance {
    structure::PgSparseChartIdentity chart;
    DiscreteLoadSource loads;
    core::PlannedBuffer<structure::PgShellCartesianEnclosure> residual, direction;
    std::size_t structural_count{}, external_count{};
};

/// Combine the unreduced residuals in the original coefficient space.
/// One fixed shell can share its canonical points with prescribed or fixed faces.
/// The caller supplies the common endpoint and variation for the two evaluations.
[[nodiscard]] core::Result<PgFlatAeroBalance>
assemble_pg_flat_aero_balance(const PgFlatMomentum&, const CaseStaticPgPointPatch&,
                              const CaseMaterialSurfaceModel&, const DiscreteKnownLoads&,
                              const structure::PgPreparedReferenceProjection&,
                              const PgFlatAeroLimits&, core::ResourcePlan&) noexcept;

struct PgFlatMomentumDual {
    structure::PgSparseChartIdentity chart;
    DiscreteLoadSource loads;
    core::PlannedBuffer<structure::PgShellCartesianEnclosure> residual, direction;
};

/// Apply the fixed chart transpose to both complete interval fields. The
/// unreduced balance stays with the caller for reactions and physical checks.
/// One chart action per free coefficient suffices for the common XYZ map.
[[nodiscard]] core::Result<PgFlatMomentumDual> reduce_pg_flat_aero_balance(
    const CasePgChart&, const PgFlatAeroBalance&, const structure::PgReferenceLimits& assembly,
    const structure::PgReferenceLimits& chart_call, core::Workspace&, core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
