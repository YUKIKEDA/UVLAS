#pragma once

#include "exact_polynomial_detail.hpp"
#include "pg_flat_placement.hpp"

namespace uvlas::structure::detail {

/// Canonical triangle and layer moments, continuous or from one retained Duffy rule.
class PgFlatMoments {
public:
    PgFlatMoments(PgFlatMoments&&) noexcept = default;
    PgFlatMoments& operator=(PgFlatMoments&&) noexcept = default;

    [[nodiscard]] static core::Result<PgFlatMoments> prepare(const PgReferenceLimits&,
                                                             core::ResourcePlan&) noexcept;

    [[nodiscard]] static core::Result<PgFlatMoments>
    from_product(PgVolumeProductRule, const PgReferenceLimits&, core::ResourcePlan&) noexcept;

    [[nodiscard]] std::span<const ExactRational> plane() const& noexcept {
        return plane_.values();
    }
    [[nodiscard]] std::span<const ExactRational> plane() const&& = delete;
    [[nodiscard]] std::span<const ExactRational> depth() const& noexcept {
        return depth_.values();
    }
    [[nodiscard]] std::span<const ExactRational> depth() const&& = delete;

    [[nodiscard]] PgReferenceCallInfo work() const noexcept {
        return work_;
    }

private:
    PgFlatMoments(core::PlannedBuffer<ExactRational>&& plane,
                  core::PlannedBuffer<ExactRational>&& depth, PgReferenceCallInfo work) noexcept
        : plane_(std::move(plane)), depth_(std::move(depth)), work_(work) {}

    core::PlannedBuffer<ExactRational> plane_, depth_;
    PgReferenceCallInfo work_;
};

/// Confirm that the complete normalized material operator equals a stable isotropic law.
[[nodiscard]] core::Result<PgReferenceCallInfo>
qualify_pg_flat_isotropic(const PgShellElasticLaw&, const PgReferenceLimits&,
                          core::ResourcePlan&) noexcept;

/// Working arrays for the exact and projected strains along one line search direction.
/// Only cleared arrays survive a volume. No coefficients from a parent are borrowed.
struct PgFlatEnergyScratch {
    explicit PgFlatEnergyScratch(core::ResourcePlan& plan) noexcept : memory(plan) {}
    core::ResourcePlan& memory;
    struct Terms {
        core::PlannedBuffer<ExactRational> values;
        core::PlannedBuffer<unsigned> indices;
    };
    Terms green, mixed, gram;
    Terms projected_green, projected_mixed, projected_gram;
    core::PlannedBuffer<PgFlatGradientTerm> placement, direction;
    // Gram products finish before integration of the energy coefficients.
    core::PlannedBuffer<Integer> products;
};

/// Reuse storage only. Exact and projected evaluations never share values.
struct PgFlatActionScratch {
    explicit PgFlatActionScratch(core::ResourcePlan& plan) noexcept : memory(plan) {}
    core::ResourcePlan& memory;
    // Exact strain remains live while the energy uses its own projection.
    PgFlatEnergyScratch::Terms green, projected_green;
    core::PlannedBuffer<PgFlatGradientTerm> gradient;
    // Strain and stress moments never overlap. Keep only the allocated slots.
    core::PlannedBuffer<Integer> products;
    struct Powers {
        unsigned u, v, depth;
    };
    core::PlannedBuffer<Powers> active_stress;
    core::PlannedBuffer<PgFlatGradientDual> piola, dual;
    // Pull back a volume force without retaining any coefficients between calls.
    core::PlannedBuffer<PgFlatGradientDual> cell_dual;
    core::PlannedBuffer<PgCartesianExactPosition> shape_dual, raw_force;
    std::optional<PgFlatOriginalBasisWorkspace> basis;
    struct Stress {
        core::PlannedBuffer<std::array<ExactRational, 6>> values;
        core::PlannedBuffer<unsigned> keys;
        std::size_t count{};
    };
    Stress second, projected;
    // Only a consumed volume may return its rows. Each live result owns its output.
    core::PlannedBuffer<PgShellCartesianEnclosure> retired_force;
};

struct PgFlatElasticEnergyCoefficients {
    PgMaterialEnclosure quadratic, cubic, quartic; ///< Coefficients of alpha^2..4 in joules.
    PgReferenceCallInfo work;
    std::optional<std::uint32_t>
        projection_fractional_bits; ///< Empty when all endpoints are exact.
};

/// Integrate the higher energy coefficients along one homogeneous direction.
/// The parent potential and its first derivative are handled by the trial owner.
[[nodiscard]] core::Result<PgFlatElasticEnergyCoefficients>
integrate_pg_flat_elastic_energy_coefficients(const PgFlatMoments&, const PgShellElasticLaw&,
                                              const PgFlatVolumeGradient& placement,
                                              const PgFlatVolumeGradient& direction,
                                              const PgReferenceLimits&, core::ResourcePlan&,
                                              PgFlatEnergyScratch* = nullptr) noexcept;

struct PgFlatElasticTangentWork {
    ExactRational material_joules, geometric_joules;
};

struct PgFlatElasticWork {
    PgPreparedPatchIdentity patch;
    core::Index volume;
    core::LayerId layer;
    ExactRational energy_joules;
    ExactRational original_force_work_joules; ///< Original Cartesian force paired with the probe.
    std::optional<PgFlatElasticTangentWork> tangent;
    PgReferenceCallInfo work;
};

/// One symmetric pair of physical gradient tensor lanes. A lane is
/// 3 * Cartesian displacement axis + physical derivative axis.
struct PgFlatTangentMomentKey {
    unsigned first{}, second{}, u{}, v{}, depth{};
};

/// The exact constitutive kernel integrated against each possible sum of two
/// native gradient monomials. The major-symmetric tensor is held as one triangle.
struct PgFlatTangentContraction {
    ExactRational joules;
    PgReferenceCallInfo work;
};

struct PgFlatNativeStiffnessEntry {
    core::Index row{}, column{};
    ExactRational newtons_per_metre;
};

enum class PgFlatTangentAssembly : std::uint8_t { Exact, BoundedDyadic, RefinedDyadic };
inline constexpr std::uint32_t refined_tangent_bits = 384;

struct PgFlatNativeStiffnessTriangle {
    PgPreparedPatchIdentity patch;
    core::Index volume, native_order;
    core::LayerId layer;
    std::size_t scalar_columns;
    core::PlannedBuffer<PgFlatNativeStiffnessEntry> storage;
    std::size_t used;
    PgReferenceCallInfo work;

    ExactRational entry_radius; ///< Shared by all entries, including implicit zeros.

    /// Nonzero upper centers sorted by column and then row.
    [[nodiscard]] std::span<const PgFlatNativeStiffnessEntry> entries() const& noexcept {
        return storage.values().first(used);
    }
    [[nodiscard]] std::span<const PgFlatNativeStiffnessEntry> entries() const&& = delete;
};

/// Reuses fixed-size exact contraction arrays across sequential volumes.
class PgFlatNativeTangentWorkspace {
public:
    PgFlatNativeTangentWorkspace(PgFlatNativeTangentWorkspace&&) noexcept;
    PgFlatNativeTangentWorkspace& operator=(PgFlatNativeTangentWorkspace&&) noexcept;
    ~PgFlatNativeTangentWorkspace();

    [[nodiscard]] static core::Result<PgFlatNativeTangentWorkspace>
    prepare(std::uint64_t maximum_triangle_entries, const PgReferenceLimits&,
            core::ResourcePlan&) noexcept;

    /// Return the cleared output array after the Case has consumed this volume.
    [[nodiscard]] core::Result<void> recycle(PgFlatNativeStiffnessTriangle&&) noexcept;

private:
    friend class PgFlatTangentMoments;
    struct State;
    explicit PgFlatNativeTangentWorkspace(core::PlannedBuffer<State>) noexcept;
    core::PlannedBuffer<State> state_;
};

/// Fixed-reference viscosity in Pa s, not a stiffness or Rayleigh coefficient.
struct PgFlatRestViscosity {
    const ExactRational& lambda;
    const ExactRational& twice_mu;
};

class PgFlatTangentMoments {
public:
    PgFlatTangentMoments(PgFlatTangentMoments&&) noexcept = default;
    PgFlatTangentMoments& operator=(PgFlatTangentMoments&&) noexcept = default;

    /// Exact velocity derivative only at F=I. Both volumetric and
    /// deviatoric dissipation may vanish separately.
    [[nodiscard]] static core::Result<PgFlatTangentMoments>
    prepare_viscosity(const PgFlatMoments&, PgFlatRestViscosity, const PgFlatVolumeGradient&,
                      const PgReferenceLimits&, core::ResourcePlan&) noexcept;

    /// Exact isotropic StVK with zero initial Green strain.
    [[nodiscard]] static core::Result<PgFlatTangentMoments>
    prepare(const PgFlatMoments&, const PgShellElasticLaw&, const PgFlatVolumeGradient&,
            const PgReferenceLimits&, core::ResourcePlan&,
            PgFlatTangentAssembly = PgFlatTangentAssembly::Exact,
            PgFlatNativeTangentWorkspace* = nullptr) noexcept;

    /// Return the table storage after this volume has been consumed.
    [[nodiscard]] core::Result<void> recycle_tables(PgFlatNativeTangentWorkspace&) && noexcept;

    [[nodiscard]] core::Result<std::reference_wrapper<const ExactRational>>
        moment(PgFlatTangentMomentKey) const& noexcept;
    [[nodiscard]] core::Result<std::reference_wrapper<const ExactRational>>
        moment(PgFlatTangentMomentKey) const&& = delete;

    [[nodiscard]] core::Result<PgFlatTangentContraction>
    contract(const PgFlatVolumeGradient& probe, const PgFlatVolumeGradient& direction,
             const PgReferenceLimits&, core::ResourcePlan&) const noexcept;

    /// Assemble the upper triangle for the basis owner's whole column roster.
    /// Native coordinates keep their original index even for a subset of columns.
    [[nodiscard]] core::Result<PgFlatNativeStiffnessTriangle>
    assemble_native(const PgFlatOriginalBasisVolume&, std::uint64_t maximum_entries,
                    const PgReferenceLimits&, core::ResourcePlan&,
                    PgFlatTangentAssembly = PgFlatTangentAssembly::Exact) const noexcept;

    [[nodiscard]] core::Result<PgFlatNativeStiffnessTriangle>
    assemble_native(const PgFlatOriginalBasisVolume&, std::uint64_t maximum_entries,
                    const PgReferenceLimits&, core::ResourcePlan&, PgFlatTangentAssembly,
                    PgFlatNativeTangentWorkspace*) const noexcept;

    [[nodiscard]] std::uint64_t retained_rational_slots() const noexcept;

    PgReferenceCallInfo work;

private:
    using Entries = std::array<core::PlannedBuffer<ExactRational>, 45>;
    using EntryIndices = std::array<unsigned, 45>;
    PgFlatTangentMoments(const PgFlatVolumeGradient&, ExactRational&&, Entries&&, EntryIndices,
                         ExactRational&& projected_volume_error, PgReferenceCallInfo) noexcept;

    PgPreparedPatchIdentity patch_;
    core::Index volume_, triangle_;
    core::LayerId layer_;
    ExactRational measure_, zero_, projected_volume_error_;
    Entries entries_;
    EntryIndices entry_indices_;
    const core::ResourcePlan* table_plan_ = nullptr;
};

enum class PgFlatForceGrid : std::uint8_t { Standard, Refined };

struct PgFlatOriginalElasticVolumeAction {
    PgPreparedPatchIdentity patch;
    core::Index volume;
    core::LayerId layer;
    PgMaterialEnclosure energy_joules;
    core::PlannedBuffer<PgShellCartesianEnclosure> original_force;
    std::optional<core::PlannedBuffer<PgCartesianExactPosition>> original_tangent_action;
    PgReferenceCallInfo work;
    std::optional<std::uint32_t> force_projection_fractional_bits; ///< Empty for exact rows.
};

/// Integrate P and optionally DP[H] once, then apply the exact transpose of the
/// canonical basis/conditioning map to every original Cartesian row. A proved
/// bit-width failure in the force uses an outward bound on that same action.
/// Without a tangent request, this also covers overflow in strain or stress
/// assembly.
[[nodiscard]] core::Result<PgFlatOriginalElasticVolumeAction>
integrate_pg_flat_original_elastic_action(const PgPreparedPatch&, const PgFlatMoments&,
                                          const PgShellElasticLaw&,
                                          const PgFlatVolumeGradient& placement,
                                          const PgFlatVolumeGradient* tangent_direction,
                                          const PgReferenceLimits&, core::ResourcePlan&,
                                          PgFlatActionScratch* = nullptr,
                                          PgFlatForceGrid = PgFlatForceGrid::Standard) noexcept;

/// Exact isotropic StVK with zero initial Green strain. The three gradients
/// must use the same original patch, volume and material side. Both direction
/// gradients are homogeneous. Passing an original-coordinate unit probe yields
/// one component of the original force and the tangent action on that component.
/// The Case owner qualifies material fields and trial orientation separately.
[[nodiscard]] core::Result<PgFlatElasticWork> integrate_pg_flat_elastic_work(
    const PgFlatMoments&, const PgShellElasticLaw&, const PgFlatVolumeGradient& placement,
    const PgFlatVolumeGradient& probe, const PgFlatVolumeGradient* tangent_direction,
    const PgReferenceLimits&, core::ResourcePlan&) noexcept;

} // namespace uvlas::structure::detail
