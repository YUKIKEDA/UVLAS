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

} // namespace uvlas::coupling::detail
