#pragma once

#include "case_pg_lateral_traction.hpp"
#include "case_pg_prescribed_pressure.hpp"
#include "case_pg_shell_material.hpp"
#include "j1_initial_system.hpp"

namespace uvlas::coupling::detail {

struct CasePgJ1StructureProjection {
    std::uint64_t maximum_rational_bits, maximum_interval_steps;
};

struct CasePgJ1ShellForceLimits {
    const structure::PgShellVolumeResolution& elastic;
    const structure::PgShellViscousVolumeResolution& viscous;
    const structure::PgReferenceLimits& volume;
    const CasePgLateralTractionAccuracy& traction;
    const CasePgLateralTractionLimits& side;
    const CaseUniformFlowLimits& gravity_curve;
    CasePgJ1StructureProjection projection;
};

struct CasePgJ1ShellForce {
    structure::PgPreparedPatchIdentity patch;
    /// Applied shell forces minus elastic and viscous forces, in original XYZ order.
    core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>> newtons;
    structure::PgReferenceCallInfo volume_work, side_work;
    std::uint64_t interval_steps, gravity_curve_steps;
    structure::PgReferenceCallInfo pressure_reference_work;
    std::uint64_t pressure_interval_steps;
};

struct CasePgJ1PressureRule {
    std::span<const CasePgPressurePoint> points;
    const CasePgPressureLimits& limits;
};

class CasePgJ1Mass;

/// Evaluate the supported shell force contributions at one retained bare trial.
/// Case pressure requires a matching face rule. Integration accuracy remains
/// the caller's responsibility, independently of the load and region checks.
/// The returned structural contribution is added to the circulatory force.
[[nodiscard]] core::Result<CasePgJ1ShellForce> evaluate_case_pg_j1_shell_force(
    const io::SiCase&, const CasePgMaterialPatch&, const case_clock_detail::Grid&,
    const PgAeroTrial&, const CasePgShellVolume&, const CasePgJ1Mass&,
    const CasePgLateralTractionRule&, std::optional<CasePgJ1PressureRule>,
    const CasePgJ1ShellForceLimits&, aero::detail::UniformFlowWorkspace&,
    core::ResourcePlan&) noexcept;

/// Own the scalar J1 mass block in the original Cartesian coefficient order.
class CasePgJ1Mass {
public:
    [[nodiscard]] structure::PgPreparedPatchIdentity patch() const noexcept {
        return patch_;
    }
    [[nodiscard]] std::uint64_t interval_steps() const noexcept {
        return steps_;
    }
    [[nodiscard]] io::SchemaIdentity source() const noexcept {
        return source_;
    }
    [[nodiscard]] numerics::PatchId shell() const noexcept {
        return shell_;
    }
    [[nodiscard]] J1CartesianMass matrix() const& noexcept {
        return {lower_.values()};
    }
    [[nodiscard]] J1CartesianMass matrix() const&& = delete;
    [[nodiscard]] core::Result<J1InitialRows> bind(J1InitialRows) const& noexcept;
    [[nodiscard]] core::Result<J1InitialRows> bind(J1InitialRows) const&& = delete;

private:
    friend core::Result<CasePgJ1Mass> project_case_pg_j1_mass(const CasePgMaterialPatch&,
                                                              const CasePgShellMassMatrix&,
                                                              const CasePgJ1StructureProjection&,
                                                              core::ResourcePlan&,
                                                              const std::stop_token&) noexcept;

    friend core::Result<CasePgJ1Mass>
    project_case_pg_j1_flat_mass(const CasePgMaterialPatch&, const CasePgShellVolume&,
                                 const structure::PgReferenceLimits&,
                                 const CasePgJ1StructureProjection&, core::ResourcePlan&) noexcept;

    using Entries = core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>>;
    CasePgJ1Mass(io::SchemaIdentity source, numerics::PatchId shell,
                 structure::PgPreparedPatchIdentity patch, std::size_t acceleration,
                 Entries&& entries, std::uint64_t steps) noexcept
        : source_(source),
          shell_(shell),
          patch_(patch),
          acceleration_(acceleration),
          lower_(std::move(entries)),
          steps_(steps) {}

    io::SchemaIdentity source_;
    numerics::PatchId shell_;
    structure::PgPreparedPatchIdentity patch_;
    std::size_t acceleration_;
    Entries lower_;
    std::uint64_t steps_;
};

/// Project the already assembled finite-rule mass enclosures. The rule's
/// integration accuracy and physical rank remain part of the caller's J1 qualification.
[[nodiscard]] core::Result<CasePgJ1Mass>
project_case_pg_j1_mass(const CasePgMaterialPatch&, const CasePgShellMassMatrix&,
                        const CasePgJ1StructureProjection&, core::ResourcePlan&,
                        const std::stop_token& = {}) noexcept;

/// Use the actual continuous Gram certificate and the common Case density.
/// Restore the physical mass scale rho L_ref³ and bound all scalar coefficients.
[[nodiscard]] core::Result<CasePgJ1Mass>
project_case_pg_j1_flat_mass(const CasePgMaterialPatch&, const CasePgShellVolume&,
                             const structure::PgReferenceLimits&,
                             const CasePgJ1StructureProjection&, core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
