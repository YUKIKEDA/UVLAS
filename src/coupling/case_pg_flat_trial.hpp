#pragma once

#include "case_pg_flat_elastic.hpp"
#include "structure/pg_flat_sparse_tangent.hpp"

#include <optional>

namespace uvlas::structure::detail {
struct PgFlatNewtonCorrection;
}

namespace uvlas::coupling::detail {

struct CasePgFlatTrialPatch {
    CaseStaticPgPointPatch bound;
    const CasePgFlatElastic& elasticity;
    const CasePgLateralTractionForce& force;
};

/// Own the flat elastic action and evaluated dead traction for one Case shell.
/// Keep the immutable chart and this owner alive and at their original addresses
/// while a trial borrows from them.
class CasePgFlatPreparedPatch {
public:
    [[nodiscard]] static core::Result<CasePgFlatPreparedPatch>
    prepare(const io::SiCase&, const CasePgChart&, numerics::PatchId,
            std::uint64_t maximum_patch_visits, const CasePgFlatQuadrature&,
            const structure::PgReferenceLimits& elastic_limits,
            const CasePgLateralTractionAccuracy&, const CasePgLateralTractionLimits&,
            core::ResourcePlan&) noexcept;

    /// Fixed support and no prescribed structural loads, damping or attached mass.
    /// The aerodynamic contribution belongs to the coupled residual, never to this dead load.
    [[nodiscard]] static core::Result<CasePgFlatPreparedPatch>
    prepare_unloaded_transient(const io::SiCase&, const CasePgChart&, numerics::PatchId,
                               std::uint64_t maximum_patch_visits, const CasePgFlatQuadrature&,
                               const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

    [[nodiscard]] CasePgFlatTrialPatch trial_input() const& noexcept {
        return {bound_, elasticity_, force_};
    }
    [[nodiscard]] CasePgFlatTrialPatch trial_input() const&& = delete;

private:
    CasePgFlatPreparedPatch(const CaseStaticPgPointPatch& bound, CasePgFlatElastic&& elasticity,
                            CasePgLateralTractionForce&& force) noexcept
        : bound_(bound), elasticity_(std::move(elasticity)), force_(std::move(force)) {}

    CaseStaticPgPointPatch bound_;
    CasePgFlatElastic elasticity_;
    CasePgLateralTractionForce force_;
};

struct CasePgFlatTrialLimits {
    structure::PgReferenceLimits arithmetic; ///< Shared placement, orientation and action budget.
    structure::PgReferenceLimits constraint_call;
    std::uint64_t maximum_volumes{};
    std::uint64_t maximum_subdivisions{};
};

struct CasePgFlatDirectionalPotential {
    std::array<structure::PgMaterialEnclosure, 5> coefficients; ///< Ascending order in alpha.
    structure::PgReferenceCallInfo work;
};

struct CasePgFlatChartMassAction {
    structure::PgSparseChartIdentity chart;
    structure::ExactRational mass_kg;
    core::PlannedBuffer<structure::PgCartesianExactPosition> original_kg_metres;
    structure::PgReferenceCallInfo work;
};

/// Storage for one solve, independent of the assembled matrices. An
/// interrupted assembly never returns a partially written buffer here.
class CasePgFlatTangentScratch {
public:
    explicit CasePgFlatTangentScratch(core::ResourcePlan& plan) noexcept
        : plan_(plan), matrix_(plan) {}

    void retire(structure::detail::PgFlatSparseTangent& tangent) noexcept {
        matrix_.retire(tangent);
    }

private:
    friend class CasePgFlatTrial;
    core::ResourcePlan& plan_;
    structure::detail::PgFlatSparseTangent::Workspace matrix_;
    std::uint64_t capacity_{};
    std::optional<structure::detail::PgFlatOriginalBasisWorkspace> basis_;
    std::optional<structure::detail::PgFlatNativeTangentWorkspace> tangent_;
};

/// One Newton solve owns both workspaces. Trial data never borrows their buffers.
struct CasePgFlatStepScratch {
    explicit CasePgFlatStepScratch(core::ResourcePlan& plan) noexcept
        : action(plan), energy(plan) {}
    structure::detail::PgFlatActionScratch action;
    structure::detail::PgFlatEnergyScratch energy;
};

/// Own the gradients and original residual of one admissible fixed-chart trial.
/// The chart's patches and prepared material/rule owners remain borrowed and
/// immutable for the life of this object. The trial owns the dead load bounds.
class CasePgFlatTrial final : public structure::detail::PgFlatOriginalTangent,
                              public structure::detail::PgFlatResidualZeroCheck {
public:
    CasePgFlatTrial(CasePgFlatTrial&&) noexcept = default;
    CasePgFlatTrial& operator=(CasePgFlatTrial&&) noexcept = default;

    [[nodiscard]] static core::Result<CasePgFlatTrial>
    prepare(const CasePgChart&, std::span<const CasePgFlatTrialPatch>,
            structure::PgSparseChartInput placement_metres, const CasePgFlatTrialLimits&,
            core::Workspace&, core::ResourcePlan&,
            structure::detail::PgFlatForceGrid = structure::detail::PgFlatForceGrid::Standard,
            structure::detail::PgFlatActionScratch* = nullptr) noexcept;

    /// Evaluate a line-search candidate after the directional energy is complete.
    [[nodiscard]] static core::Result<CasePgFlatTrial>
    prepare_candidate(const CasePgChart&, std::span<const CasePgFlatTrialPatch>,
                      structure::PgSparseChartInput, const CasePgFlatTrialLimits&, core::Workspace&,
                      core::ResourcePlan&, structure::detail::PgFlatForceGrid,
                      CasePgFlatStepScratch*) noexcept;

    [[nodiscard]] structure::detail::PgFlatOriginalResidual residual() const& noexcept {
        return {chart_, residual_.values(), reflection_invariant_ ? this : nullptr};
    }
    [[nodiscard]] structure::detail::PgFlatOriginalResidual residual() const&& = delete;

    /// Certify vanishing internal and applied work in an odd thickness direction.
    [[nodiscard]] core::Result<structure::detail::PgFlatResidualZeroProof>
    certify_zero_virtual_work(structure::PgSparseChartInput, const structure::PgReferenceLimits&,
                              core::ResourcePlan&, bool classify_tangent,
                              structure::detail::PgFlatDirectionScratch&) const noexcept override;

    [[nodiscard]] const structure::PgMaterialEnclosure& potential() const& noexcept {
        return potential_;
    }
    [[nodiscard]] const structure::PgMaterialEnclosure& potential() const&& = delete;

    [[nodiscard]] structure::PgReferenceCallInfo work() const noexcept {
        return work_;
    }

    [[nodiscard]] std::uint64_t retained_rationals() const noexcept {
        return retained_rationals_;
    }

    /// Total potential along original coordinates q + alpha * direction.
    /// The linear coefficient preserves the full original residual interval.
    [[nodiscard]] core::Result<CasePgFlatDirectionalPotential>
    directional_potential(structure::PgSparseChartInput direction,
                          const structure::PgReferenceLimits&, core::ResourcePlan&,
                          structure::detail::PgFlatEnergyScratch* = nullptr) const noexcept;

    /// Assemble one original upper triangle for every native scalar column.
    /// The result can be reused by the chart reducer without reintegrating elasticity.
    [[nodiscard]] core::Result<structure::detail::PgFlatSparseTangent> assemble_native_tangent(
        std::uint64_t maximum_entries, const structure::PgReferenceLimits&, core::ResourcePlan&,
        structure::detail::PgFlatTangentAssembly = structure::detail::PgFlatTangentAssembly::Exact,
        CasePgFlatTangentScratch* = nullptr) const noexcept;

    /// The same Case's consistent mass in the original Cartesian chart, with
    /// constant reference geometry and the qualified SI density of each layer.
    [[nodiscard]] core::Result<CasePgFlatChartMassAction>
    original_mass_action(structure::PgSparseChartInput, const structure::PgReferenceLimits&,
                         core::ResourcePlan&) const noexcept;

    /// Evaluate the actual original structural tangent on one
    /// full-chart coefficient direction. A dead load contributes no tangent.
    [[nodiscard]] core::Result<core::PlannedBuffer<structure::PgCartesianExactPosition>>
    apply(structure::PgSparseChartInput original_direction, const structure::PgReferenceLimits&,
          core::ResourcePlan&) const noexcept override;

private:
    using Gradient = structure::detail::PgFlatVolumeGradient;
    struct Patch {
        std::optional<CaseStaticPgPointPatch> bound;
        const CasePgFlatElastic* elasticity{};
        const std::array<structure::ExactRational, 9>* rotation{};
        structure::PgConstraintPatchLayout layout;
        core::PlannedBuffer<std::optional<Gradient>> volumes;
    };

    CasePgFlatTrial(structure::PgSparseChartIdentity chart, core::PlannedBuffer<Patch>&& patches,
                    core::PlannedBuffer<structure::PgShellCartesianEnclosure>&& residual,
                    core::PlannedBuffer<structure::PgShellCartesianEnclosure>&& applied_load,
                    structure::PgMaterialEnclosure&& potential, std::uint64_t retained_rationals,
                    bool reflection_invariant, structure::PgReferenceCallInfo accounting) noexcept
        : chart_(chart),
          patches_(std::move(patches)),
          residual_(std::move(residual)),
          applied_load_(std::move(applied_load)),
          potential_(std::move(potential)),
          retained_rationals_(retained_rationals),
          reflection_invariant_(reflection_invariant),
          work_(accounting) {}

    structure::PgSparseChartIdentity chart_;
    core::PlannedBuffer<Patch> patches_;
    core::PlannedBuffer<structure::PgShellCartesianEnclosure> residual_;
    core::PlannedBuffer<structure::PgShellCartesianEnclosure> applied_load_;
    structure::PgMaterialEnclosure potential_;
    std::uint64_t retained_rationals_;
    bool reflection_invariant_;
    structure::PgReferenceCallInfo work_;
};

/// An admitted Newton iterate with its exact original position and physical trial.
/// A failed step leaves the parent intact for diagnostics.
class CasePgFlatIterate {
public:
    CasePgFlatIterate(CasePgFlatIterate&&) noexcept = default;
    CasePgFlatIterate& operator=(CasePgFlatIterate&&) noexcept = default;

    [[nodiscard]] static core::Result<CasePgFlatIterate>
    reference(const io::SiCase&, const CasePgChart&, std::span<const CasePgFlatTrialPatch>,
              const CasePgFlatTrialLimits&, core::Workspace&, core::ResourcePlan&) noexcept;

    [[nodiscard]] core::Result<CasePgFlatIterate>
    advance(const io::SiCase&, const CasePgChart&, std::span<const CasePgFlatTrialPatch>,
            const structure::detail::PgFlatReducedSystem&,
            const structure::detail::PgFlatNewtonCorrection&, const CasePgFlatTrialLimits&,
            core::Workspace&, core::ResourcePlan&,
            structure::detail::PgFlatForceGrid = structure::detail::PgFlatForceGrid::Standard,
            CasePgFlatStepScratch* = nullptr) const noexcept;

    [[nodiscard]] structure::PgSparseChartInput placement() const& noexcept {
        return {trial_.residual().chart, position_.values()};
    }
    [[nodiscard]] structure::PgSparseChartInput placement() const&& = delete;
    [[nodiscard]] const CasePgFlatTrial& trial() const& noexcept {
        return trial_;
    }
    [[nodiscard]] const CasePgFlatTrial& trial() const&& = delete;
    [[nodiscard]] const structure::ExactRational& accepted_step() const& noexcept {
        return step_;
    }
    [[nodiscard]] const structure::ExactRational& accepted_step() const&& = delete;

private:
    CasePgFlatIterate(io::SchemaIdentity source,
                      core::PlannedBuffer<structure::PgCartesianExactPosition>&& position,
                      CasePgFlatTrial&& trial, structure::ExactRational&& step) noexcept
        : source_(source),
          position_(std::move(position)),
          trial_(std::move(trial)),
          step_(std::move(step)) {}

    io::SchemaIdentity source_;
    core::PlannedBuffer<structure::PgCartesianExactPosition> position_;
    CasePgFlatTrial trial_;
    structure::ExactRational step_;
};

} // namespace uvlas::coupling::detail
