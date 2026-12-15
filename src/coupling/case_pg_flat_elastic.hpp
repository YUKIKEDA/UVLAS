#pragma once

#include "case_pg_flat_quadrature.hpp"
#include "case_pg_shell_material.hpp"
#include "structure/pg_flat_elastic_action.hpp"

namespace uvlas::coupling::detail {

/// The zero-initial-strain, isotropic Case elasticity of the same owned patch
/// and layers as the qualified FD-10 rule pair.
class CasePgFlatElastic {
public:
    [[nodiscard]] static core::Result<CasePgFlatElastic>
    prepare(const io::SiCase&, const CaseStaticPgPointPatch&, const CasePgFlatQuadrature&,
            const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

    [[nodiscard]] core::Result<structure::detail::PgFlatElasticWork>
    volume_work(const structure::detail::PgFlatVolumeGradient& placement,
                const structure::detail::PgFlatVolumeGradient& probe,
                const structure::detail::PgFlatVolumeGradient* tangent_direction,
                const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

    /// Return all original conditioned rows for this volume and optional homogeneous action.
    [[nodiscard]] core::Result<structure::detail::PgFlatOriginalElasticVolumeAction>
    volume_actions(const CaseStaticPgPointPatch&, const structure::detail::PgFlatVolumeGradient&,
                   const structure::detail::PgFlatVolumeGradient* tangent_direction,
                   const structure::PgReferenceLimits&, core::ResourcePlan&,
                   structure::detail::PgFlatActionScratch* = nullptr,
                   structure::detail::PgFlatForceGrid =
                       structure::detail::PgFlatForceGrid::Standard) const noexcept;

    /// Prepare one exact native constitutive triangle reusable across selected directions.
    [[nodiscard]] core::Result<structure::detail::PgFlatTangentMoments> volume_tangent_moments(
        const CaseStaticPgPointPatch&, const structure::detail::PgFlatVolumeGradient&,
        const structure::PgReferenceLimits&, core::ResourcePlan&,
        structure::detail::PgFlatTangentAssembly = structure::detail::PgFlatTangentAssembly::Exact,
        structure::detail::PgFlatNativeTangentWorkspace* = nullptr) const noexcept;

    [[nodiscard]] core::Result<structure::detail::PgFlatElasticEnergyCoefficients>
    volume_energy_coefficients(const CaseStaticPgPointPatch&,
                               const structure::detail::PgFlatVolumeGradient& placement,
                               const structure::detail::PgFlatVolumeGradient& direction,
                               const structure::PgReferenceLimits&, core::ResourcePlan&,
                               structure::detail::PgFlatEnergyScratch* = nullptr) const noexcept;

    /// Apply the Case's consistent reference mass in the original selected Cartesian basis.
    [[nodiscard]] core::Result<structure::detail::PgFlatOriginalMassAction>
    mass_action(const CaseStaticPgPointPatch&, const structure::PgShellPatchDirection&,
                const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

    [[nodiscard]] structure::PgReferenceCallInfo work() const noexcept {
        return work_;
    }

private:
    friend class CaseFlatCheckpointGroups;
    friend class CasePgFlatReplay;
    using Moments = structure::detail::PgFlatMoments;
    CasePgFlatElastic(io::SchemaIdentity source, structure::PgPreparedPatchIdentity patch,
                      CasePgShellMaterials&& materials, Moments&& primary, Moments&& independent,
                      Moments&& continuous, structure::PgReferenceCallInfo work) noexcept
        : source_(source),
          patch_(patch),
          materials_(std::move(materials)),
          primary_(std::move(primary)),
          independent_(std::move(independent)),
          continuous_(std::move(continuous)),
          work_(work) {}

    io::SchemaIdentity source_;
    structure::PgPreparedPatchIdentity patch_;
    CasePgShellMaterials materials_;
    Moments primary_, independent_, continuous_;
    structure::PgReferenceCallInfo work_;
};

} // namespace uvlas::coupling::detail
