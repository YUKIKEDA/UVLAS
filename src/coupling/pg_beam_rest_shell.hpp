#pragma once

#include "case_beam_modal.hpp"
#include "structure/pg_flat_sparse_tangent.hpp"
#include "structure/pg_rigid_trace_action.hpp"

#include <optional>
#include <uvlas/structure/pg_shell_material.hpp>

namespace uvlas::coupling::detail {

/// One variation in [endpoint translation, right rotation, free triples] order.
struct PgBeamRestVariation {
    std::array<structure::ExactRational, 6> endpoint;
    std::span<const structure::PgCartesianExactPosition> free;
};

struct PgBeamRestState {
    structure::PgSparseChartIdentity chart;
    core::NumericalGeneration generation;
    PgBeamRestVariation displacement, velocity, acceleration;
    std::span<const structure::PgCartesianExactPosition> external_force;
};

struct PgBeamRestRecovery {
    using Field = core::PlannedBuffer<structure::PgCartesianExactPosition>;
    Field displacement, velocity, acceleration;
    /// Native residual r = Kx + Cv + Ma - f and its two reduced blocks.
    Field residual, free_residual;
    std::array<structure::ExactRational, 6> endpoint_residual;
    /// Physical connection forces on the shell and on the beam. The
    /// endpoint residual equals minus the beam wrench only at free balance.
    Field multipliers, shell_force;
    structure::PgCartesianExactPosition world_force, local_moment;
    structure::ExactRational shell_power, endpoint_power;
};

/// One homogeneous, initially unstressed flat patch on a single moving
/// support. The free coordinates are Cartesian triples in sparse chart
/// order, relative to rigid motion about the explicitly supplied frame.
class PgBeamRestShell {
public:
    PgBeamRestShell(PgBeamRestShell&&) noexcept = default;
    PgBeamRestShell& operator=(PgBeamRestShell&&) noexcept = default;

    /// Arithmetic limits apply per kernel, with a shared memory plan.
    /// The entry cap bounds each native triangle and each reduced matrix.
    [[nodiscard]] static core::Result<PgBeamRestShell>
    prepare(const structure::PgPreparedPatch&, const structure::PgRigidSupportRows&,
            structure::detail::BeamReferenceFrame, const structure::PgShellElasticLaw&,
            core::NumericalGeneration, const structure::PgReferenceLimits&,
            std::uint64_t maximum_entries, std::uint64_t interval_steps, core::Workspace&,
            core::ResourcePlan&, const structure::detail::PgFlatRestViscosity* = nullptr) noexcept;

    /// First variations about rest. Acceleration omits second-order spin terms.
    [[nodiscard]] core::Result<PgBeamRestRecovery>
    recover(const structure::PgPreparedPatch&, const structure::PgRigidSupportRows&,
            const PgBeamRestState&, const structure::PgReferenceLimits&, core::Workspace&,
            core::ResourcePlan&) const noexcept;

    /// One retained undamped mode at unit amplitude and zero speed.
    [[nodiscard]] core::Result<PgBeamRestRecovery>
    recover_mode(const structure::PgPreparedPatch&, const structure::PgRigidSupportRows&,
                 const PgBeamRestSpectrum&, core::EvaluationTarget, core::NumericalGeneration,
                 std::size_t column, const structure::PgReferenceLimits&, core::Workspace&,
                 core::ResourcePlan&) const noexcept;
    /// The returned operators borrow this immutable owner for the solve.
    [[nodiscard]] core::Result<PgBeamRestAttachment> bind(structure::PgSparseChartIdentity,
                                                          numerics::linear::Context,
                                                          core::EvaluationTarget) const& noexcept;
    [[nodiscard]] core::Result<PgBeamRestAttachment> bind(structure::PgSparseChartIdentity,
                                                          numerics::linear::Context,
                                                          core::EvaluationTarget) const&& = delete;

private:
    explicit PgBeamRestShell(core::NumericalGeneration generation) noexcept
        : generation_(generation) {}
    core::NumericalGeneration generation_;
    structure::PgSparseChartIdentity chart_;
    CaseBeamReferenceEndpoint frame_;
    PgBeamShellIdentity identity_;
    std::size_t order_{};
    std::optional<structure::detail::PgFlatSparseTangent> native_k_, native_c_;
    core::PlannedBuffer<structure::ExactRational> native_mass_;
    std::array<PgBeamRestRecovery::Field, 6> rigid_;
    core::PlannedBuffer<BeamMassInterval> stiffness_, mass_, damping_;
};

} // namespace uvlas::coupling::detail
