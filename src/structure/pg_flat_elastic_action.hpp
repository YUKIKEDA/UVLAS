#pragma once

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

struct PgFlatElasticEnergyCoefficients {
    ExactRational quadratic, cubic,
        quartic; ///< Coefficients of alpha^2, alpha^3, alpha^4 in joules.
    PgReferenceCallInfo work;
};

/// Integrate the higher energy coefficients along one homogeneous direction.
/// The parent potential and its first derivative are handled by the trial owner.
[[nodiscard]] core::Result<PgFlatElasticEnergyCoefficients>
integrate_pg_flat_elastic_energy_coefficients(const PgFlatMoments&, const PgShellElasticLaw&,
                                              const PgFlatVolumeGradient& placement,
                                              const PgFlatVolumeGradient& direction,
                                              const PgReferenceLimits&,
                                              core::ResourcePlan&) noexcept;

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

struct PgFlatOriginalElasticVolumeAction {
    PgPreparedPatchIdentity patch;
    core::Index volume;
    core::LayerId layer;
    ExactRational energy_joules;
    core::PlannedBuffer<PgCartesianExactPosition> original_force;
    std::optional<core::PlannedBuffer<PgCartesianExactPosition>> original_tangent_action;
    PgReferenceCallInfo work;
};

/// Integrate P and optionally DP[H] once, then apply the exact transpose of the
/// canonical basis/conditioning map to every original Cartesian row.
[[nodiscard]] core::Result<PgFlatOriginalElasticVolumeAction>
integrate_pg_flat_original_elastic_action(const PgPreparedPatch&, const PgFlatMoments&,
                                          const PgShellElasticLaw&,
                                          const PgFlatVolumeGradient& placement,
                                          const PgFlatVolumeGradient* tangent_direction,
                                          const PgReferenceLimits&, core::ResourcePlan&) noexcept;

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
