#pragma once

#include <uvlas/structure/pg_shell_material.hpp>

namespace uvlas::structure::detail {

/// Polynomial coefficients of the world Cartesian F components, in row-major order.
/// Coordinates are the owning triangle's canonical u,v and the layer fraction depth.
struct PgFlatGradientTerm {
    unsigned u{}, v{}, depth{};
    std::array<ExactRational, 9> tensor;
};

struct PgFlatVolumeGradient {
    PgPreparedPatchIdentity patch;
    core::Index volume, triangle;
    core::LayerId layer;
    /// Dense in (depth, u+v, u) order within the fixed polynomial bounds.
    core::PlannedBuffer<PgFlatGradientTerm> terms;
    PgReferenceCallInfo work;
};

/// Own the exact displacement coefficients in the selected, unconditioned flat basis.
/// Reference shape scales are already incorporated into each cell's (u,v,ζ) polynomial.
/// All later volume queries use the same trial and retained coefficients.
class PgFlatPlacement {
public:
    PgFlatPlacement(PgFlatPlacement&&) noexcept = default;
    PgFlatPlacement& operator=(PgFlatPlacement&&) noexcept = default;

    [[nodiscard]] static core::Result<PgFlatPlacement> prepare(const PgPreparedPatch&,
                                                               const PgShellPatchState&,
                                                               const PgReferenceLimits&,
                                                               core::ResourcePlan&) noexcept;

    [[nodiscard]] core::Result<PgFlatVolumeGradient> gradient(const PgPreparedPatch&,
                                                              core::Index volume,
                                                              const PgReferenceLimits&,
                                                              core::ResourcePlan&) const noexcept;

private:
    using Cartesian = PgCartesianExactPosition;
    PgFlatPlacement(PgPreparedPatchIdentity patch, core::Index cell_axis,
                    std::array<Cartesian, 3>&& inverse,
                    core::PlannedBuffer<Cartesian>&& cells) noexcept
        : patch_(patch),
          cell_axis_(cell_axis),
          inverse_(std::move(inverse)),
          cells_(std::move(cells)) {}

    PgPreparedPatchIdentity patch_;
    core::Index cell_axis_;
    std::array<Cartesian, 3> inverse_; ///< World gradients of the cell coordinates and ζ.
    core::PlannedBuffer<Cartesian> cells_;
};

} // namespace uvlas::structure::detail
