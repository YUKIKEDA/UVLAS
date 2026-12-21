#pragma once
#include "structure/pg_material.hpp"
#include "structure/pg_quadrature.hpp"
#include "structure/pg_transform.hpp"

namespace uvlas::structure::shell {
struct LaminateLimits {
    PgReferenceLimits reference;
    std::uint64_t sample_bytes; // one transformed sample, as in pg_samples
    Limits material;            // retained action plus point scratch, total material visits
};
// Evaluate a fixed volume rule, preserving its order and layer sides in stress.
// The transform and Cartesian state must belong to this reference. Neither
// continuity of det F between points nor quadrature accuracy is inferred.
[[nodiscard]] numeric::Result<Action> integrate_laminate(const PgTransform&, const PgFrame&,
                                                         const PgPartition&, const PgQuadrature&,
                                                         std::span<const Layer>, State,
                                                         LaminateLimits,
                                                         const std::stop_token& = {}) noexcept;
} // namespace uvlas::structure::shell
