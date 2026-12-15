#pragma once

#include <optional>
#include <uvlas/structure/pg_shell_material.hpp>

namespace uvlas::structure::detail {

/// Polynomial coefficients of the world Cartesian F components, in row-major order.
/// Coordinates are the owning triangle's canonical u,v and the layer fraction depth.
struct PgFlatGradientTerm {
    unsigned u{}, v{}, depth{};
    std::array<ExactRational, 9> tensor;
};

enum class PgFlatGradientKind : std::uint8_t { Placement, Direction };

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

struct ReferenceArithmetic;
struct PgFlatActionScratch;

/// Check the original patch, triangle, material side and exact volume measure.
void verify_pg_flat_gradient_domain(const PgPreparedPatch&, const PgFlatVolumeGradient&,
                                    ReferenceArithmetic&);

/// Duals for all canonical gradient monomials in the same tensor order as terms.
using PgFlatGradientDual = std::array<ExactRational, 9>;

/// Pull a canonical gradient functional back to the original Cartesian rows.
/// Report spent work on both outcomes so a bounded retry can debit the same call ledger.
[[nodiscard]] core::Result<core::PlannedBuffer<PgCartesianExactPosition>>
scatter_pg_flat_gradient(const PgPreparedPatch&, const PgFlatVolumeGradient&,
                         std::span<const PgFlatGradientDual>, const PgReferenceLimits&,
                         core::ResourcePlan&, PgReferenceCallInfo& spent,
                         PgFlatActionScratch* = nullptr) noexcept;

struct PgFlatScalarGradientTerm {
    unsigned u{}, v{}, depth{};
    PgCartesianExactPosition physical;
};

// A row may have spare capacity after reuse on a smaller volume. Never
// expose inactive terms to the moment contraction.
struct PgFlatBasisRow {
    core::PlannedBuffer<PgFlatScalarGradientTerm> storage;
    std::size_t used = 0;
    [[nodiscard]] std::span<const PgFlatScalarGradientTerm> values() const& noexcept {
        return storage.values().first(used);
    }
    void clear() noexcept {
        for (auto& term : storage.values().first(used))
            term = {};
        used = 0;
    }
};

/// Volume-independent work arrays for one sequential original-basis sweep.
class PgFlatOriginalBasisWorkspace {
public:
    PgFlatOriginalBasisWorkspace(PgFlatOriginalBasisWorkspace&&) noexcept;
    PgFlatOriginalBasisWorkspace& operator=(PgFlatOriginalBasisWorkspace&&) noexcept;
    ~PgFlatOriginalBasisWorkspace();

    [[nodiscard]] static core::Result<PgFlatOriginalBasisWorkspace>
    prepare(const PgReferenceLimits&, core::ResourcePlan&) noexcept;

private:
    friend class PgFlatOriginalBasisVolume;
    struct State;
    explicit PgFlatOriginalBasisWorkspace(core::PlannedBuffer<State>) noexcept;
    core::PlannedBuffer<State> state_;
};

/// Exact canonical gradients for the requested original scalar coefficients,
/// shared by all three displacement lanes and reusable across trial placements.
class PgFlatOriginalBasisVolume {
public:
    PgFlatOriginalBasisVolume(PgFlatOriginalBasisVolume&&) noexcept = default;
    PgFlatOriginalBasisVolume& operator=(PgFlatOriginalBasisVolume&&) noexcept = default;

    [[nodiscard]] static core::Result<PgFlatOriginalBasisVolume>
    prepare(const PgPreparedPatch&, const PgFlatVolumeGradient& placement,
            std::span<const core::Index> original_columns, const PgReferenceLimits&,
            core::ResourcePlan&) noexcept;

    [[nodiscard]] static core::Result<PgFlatOriginalBasisVolume>
    prepare(const PgPreparedPatch&, const PgFlatVolumeGradient& placement,
            std::span<const core::Index> original_columns, const PgReferenceLimits&,
            core::ResourcePlan&, PgFlatOriginalBasisWorkspace*) noexcept;

    [[nodiscard]] PgPreparedPatchIdentity patch() const noexcept {
        return patch_;
    }
    [[nodiscard]] core::Index volume() const noexcept {
        return volume_;
    }
    [[nodiscard]] core::Index triangle() const noexcept {
        return triangle_;
    }
    [[nodiscard]] core::LayerId layer() const noexcept {
        return layer_;
    }
    [[nodiscard]] const ExactRational& measure() const& noexcept {
        return measure_;
    }
    [[nodiscard]] const ExactRational& measure() const&& = delete;
    [[nodiscard]] core::Index native_order() const noexcept {
        return native_order_;
    }
    [[nodiscard]] std::uint64_t retained_rational_slots() const noexcept {
        return coefficients_.size() == 0 ? 1 : 1 + 3 * coefficient_count_;
    }
    [[nodiscard]] PgReferenceCallInfo work() const noexcept {
        return work_;
    }
    [[nodiscard]] std::span<const core::Index> columns() const& noexcept {
        return columns_.values();
    }
    [[nodiscard]] std::span<const core::Index> columns() const&& = delete;
    [[nodiscard]] core::Result<std::span<const PgFlatScalarGradientTerm>>
    gradient(std::size_t column_ordinal) const& noexcept;
    [[nodiscard]] core::Result<std::span<const PgFlatScalarGradientTerm>>
    gradient(std::size_t) const&& = delete;

    /// Return empty coefficient buffers to the originating sequential sweep.
    [[nodiscard]] core::Result<void> recycle(PgFlatOriginalBasisWorkspace&) && noexcept;

private:
    using BasisRow = PgFlatBasisRow;
    PgFlatOriginalBasisVolume(const PgFlatVolumeGradient&, core::Index, ExactRational&&,
                              core::PlannedBuffer<core::Index>&&, core::PlannedBuffer<BasisRow>&&,
                              std::uint64_t coefficient_count, PgReferenceCallInfo) noexcept;

    PgPreparedPatchIdentity patch_;
    core::Index volume_, triangle_, native_order_;
    core::LayerId layer_;
    ExactRational measure_;
    core::PlannedBuffer<core::Index> columns_;
    core::PlannedBuffer<BasisRow> coefficients_;
    std::uint64_t coefficient_count_ = 0;
    PgReferenceCallInfo work_;
};

class PgFlatMoments;

struct PgFlatOriginalMassAction {
    PgPreparedPatchIdentity patch;
    ExactRational mass_kg;
    core::PlannedBuffer<PgCartesianExactPosition> action_kg_metres;
    PgReferenceCallInfo work;
};

/// Storage private to one reference mass application, shared only across its volumes.
class PgFlatMassScratch {
public:
    explicit PgFlatMassScratch(core::ResourcePlan&) noexcept;
    ~PgFlatMassScratch();
    PgFlatMassScratch(const PgFlatMassScratch&) = delete;
    PgFlatMassScratch& operator=(const PgFlatMassScratch&) = delete;

private:
    friend class PgFlatPlacement;
    struct State;
    core::ResourcePlan& memory_;
    core::PlannedBuffer<State> state_;
};

/// Temporary coefficients for successive cell derivatives. Each result owns its terms.
class PgFlatGradientScratch {
public:
    explicit PgFlatGradientScratch(core::ResourcePlan&) noexcept;
    ~PgFlatGradientScratch();
    PgFlatGradientScratch(const PgFlatGradientScratch&) = delete;
    PgFlatGradientScratch& operator=(const PgFlatGradientScratch&) = delete;

private:
    friend class PgFlatPlacement;
    struct State;
    core::ResourcePlan& memory_;
    core::PlannedBuffer<State> state_;
};

/// Storage for sequential direction columns in one reduction.
class PgFlatDirectionScratch {
public:
    explicit PgFlatDirectionScratch(core::ResourcePlan& memory) noexcept : memory_(memory) {}

private:
    friend class PgFlatPlacement;
    core::ResourcePlan& memory_;
    core::PlannedBuffer<PgCartesianExactPosition> raw_, cells_;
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
                      const PgReferenceLimits&, core::ResourcePlan&,
                      PgFlatDirectionScratch* = nullptr) noexcept;

    [[nodiscard]] core::Result<void> recycle_direction(PgFlatDirectionScratch&) && noexcept;

    [[nodiscard]] core::Result<PgFlatVolumeGradient>
    gradient(const PgPreparedPatch&, core::Index volume, const PgReferenceLimits&,
             core::ResourcePlan&, PgFlatGradientScratch* = nullptr) const noexcept;

    struct DirectionParity {
        bool odd = true;
        bool even = true;
    };

    /// Empty for oblique normals or layers not centered on the reference plane.
    [[nodiscard]] std::optional<DirectionParity>
    centered_direction_parity(const PgPreparedPatch&, const PgFlatVolumeGradient&,
                              ReferenceArithmetic&) const;

    /// Integrate the consistent reference mass on one owned layer volume using this direction.
    [[nodiscard]] core::Result<PgFlatOriginalMassAction>
    mass_volume(const PgPreparedPatch&, core::Index volume, core::LayerId,
                const ExactRational& density, const PgFlatMoments&, const PgReferenceLimits&,
                PgFlatMassScratch&) const noexcept;

    /// Known scalar storage of this placement, for nested live-budget admission.
    [[nodiscard]] std::uint64_t rational_slots() const noexcept {
        return rational_slots_;
    }

    [[nodiscard]] PgReferenceCallInfo work() const noexcept {
        return work_;
    }

private:
    using Cartesian = PgCartesianExactPosition;
    PgFlatPlacement(PgPreparedPatchIdentity patch, PgFlatGradientKind kind, core::Index cell_axis,
                    std::array<Cartesian, 3>&& inverse, ExactRational&& chart_jacobian,
                    core::PlannedBuffer<Cartesian>&& cells, PgReferenceCallInfo work,
                    std::uint64_t rational_slots, const core::ResourcePlan& memory) noexcept
        : patch_(patch),
          kind_(kind),
          cell_axis_(cell_axis),
          inverse_(std::move(inverse)),
          chart_jacobian_(std::move(chart_jacobian)),
          cells_(std::move(cells)),
          work_(work),
          rational_slots_(rational_slots),
          memory_(&memory) {}

    [[nodiscard]] static core::Result<PgFlatPlacement>
    prepare_impl(const PgPreparedPatch&, PgPreparedPatchIdentity, std::span<const Cartesian>,
                 PgFlatGradientKind, const PgReferenceLimits&, core::ResourcePlan&,
                 PgFlatDirectionScratch* = nullptr) noexcept;

    PgPreparedPatchIdentity patch_;
    PgFlatGradientKind kind_;
    core::Index cell_axis_;
    std::array<Cartesian, 3> inverse_; ///< World gradients of the cell coordinates and ζ.
    ExactRational chart_jacobian_;     ///< dX / d(s,t,ζ).
    core::PlannedBuffer<Cartesian> cells_;
    PgReferenceCallInfo work_;
    std::uint64_t rational_slots_;
    const core::ResourcePlan* memory_;
};

} // namespace uvlas::structure::detail
