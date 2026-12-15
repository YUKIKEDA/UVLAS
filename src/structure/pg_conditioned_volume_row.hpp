#pragma once

#include <uvlas/structure/pg_conditioning.hpp>

namespace uvlas::structure::detail {

/// Reference shape values without gradients, for mass and point observations.
struct PgConditionedVolumeRow {
    PgReferenceValue reference;
    core::PlannedBuffer<PgReferenceScalar> values;
    PgReferenceCallInfo work;

    [[nodiscard]] static core::Result<PgConditionedVolumeRow>
    evaluate(const PgConditioningCertificate&, const PgReferencePoint&, const PgReferenceLimits&,
             core::ResourcePlan&) noexcept;
};

} // namespace uvlas::structure::detail
