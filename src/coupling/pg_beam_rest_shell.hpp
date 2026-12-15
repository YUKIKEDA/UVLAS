#pragma once

#include "case_beam_modal.hpp"
#include "structure/pg_flat_elastic_action.hpp"
#include "structure/pg_rigid_trace_action.hpp"

#include <uvlas/structure/pg_shell_material.hpp>

namespace uvlas::coupling::detail {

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
    std::size_t order_{};
    core::PlannedBuffer<BeamMassInterval> stiffness_, mass_, damping_;
};

} // namespace uvlas::coupling::detail
