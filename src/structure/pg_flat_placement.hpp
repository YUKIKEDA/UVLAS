#pragma once

#include <uvlas/structure/pg_shell_material.hpp>

namespace uvlas::structure::detail {

/// Polynomial coefficients of the world Cartesian F components, in row-major order.
/// Coordinates are the owning triangle's canonical u,v and the layer fraction depth.
struct PgFlatGradientTerm {
    unsigned u{}, v{}, depth{};
    std::array<ExactRational, 9> tensor;
};

enum class PgFlatGradientKind { Placement, Direction };

struct PgFlatVolumeGradient {
    PgPreparedPatchIdentity patch;
    core::Index volume, triangle;
    core::LayerId layer;
    PgFlatGradientKind kind;
    ExactRational jacobian_cubic_metres; ///< dX / d(u,v,depth) on the entire volume.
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

    [[nodiscard]] static core::Result<PgFlatPlacement>
    prepare_direction(const PgPreparedPatch&, const PgShellPatchDirection&,
                      const PgReferenceLimits&, core::ResourcePlan&) noexcept;

    [[nodiscard]] core::Result<PgFlatVolumeGradient> gradient(const PgPreparedPatch&,
                                                              core::Index volume,
                                                              const PgReferenceLimits&,
                                                              core::ResourcePlan&) const noexcept;

private:
    using Cartesian = PgCartesianExactPosition;
    PgFlatPlacement(PgPreparedPatchIdentity patch, PgFlatGradientKind kind, core::Index cell_axis,
                    std::array<Cartesian, 3>&& inverse, ExactRational&& chart_jacobian,
                    core::PlannedBuffer<Cartesian>&& cells) noexcept
        : patch_(patch),
          kind_(kind),
          cell_axis_(cell_axis),
          inverse_(std::move(inverse)),
          chart_jacobian_(std::move(chart_jacobian)),
          cells_(std::move(cells)) {}

    [[nodiscard]] static core::Result<PgFlatPlacement>
    prepare_impl(const PgPreparedPatch&, PgPreparedPatchIdentity, std::span<const Cartesian>,
                 PgFlatGradientKind, const PgReferenceLimits&, core::ResourcePlan&) noexcept;

    PgPreparedPatchIdentity patch_;
    PgFlatGradientKind kind_;
    core::Index cell_axis_;
    std::array<Cartesian, 3> inverse_; ///< World gradients of the cell coordinates and ζ.
    ExactRational chart_jacobian_;     ///< dX / d(s,t,ζ).
    core::PlannedBuffer<Cartesian> cells_;
};

} // namespace uvlas::structure::detail
