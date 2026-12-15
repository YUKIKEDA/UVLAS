#pragma once

#include "case_beam_inertia_newton.hpp"

#include <cstddef>

namespace uvlas::coupling::detail {

/// Read the two physical frames of the Case's actual cold start. The
/// angular velocity from the Case body axes is carried into the world axes.
[[nodiscard]] core::Result<std::array<CaseBeamPhysicalNode, 2>>
prepare_case_beam_cold_start_nodes(const io::SiCase&, const CaseBeamReference&,
                                   const structure::PgReferenceLimits&,
                                   core::ResourcePlan&) noexcept;

/// Read a single member of a structural cold start. The chain solver checks
/// the joint topology before solving the coupled initial acceleration.
[[nodiscard]] core::Result<std::array<CaseBeamPhysicalNode, 2>>
prepare_case_weld_member_nodes(const io::SiCase&, const CaseBeamReference&,
                               const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

[[nodiscard]] core::Result<core::Model> prepare_case_beam_step_model(const CaseBeamReference&,
                                                                     core::ModelGeneration,
                                                                     core::AcceptancePlan,
                                                                     core::ResourcePlan&) noexcept;

/// Owns the canonical bytes and the same decoded physical endpoints. Only a
/// report evaluated on the actual immutable trial can transfer this ownership.
class CaseBeamStepState {
public:
    CaseBeamStepState(CaseBeamStepState&&) noexcept = default;
    CaseBeamStepState& operator=(CaseBeamStepState&&) noexcept = default;
    CaseBeamStepState(const CaseBeamStepState&) = delete;
    CaseBeamStepState& operator=(const CaseBeamStepState&) = delete;

    [[nodiscard]] const core::AcceptedState& accepted() const& noexcept {
        return accepted_;
    }
    [[nodiscard]] const core::AcceptedState& accepted() const&& = delete;
    [[nodiscard]] const CaseBeamCurrentPlacement& placement() const& noexcept {
        return placement_;
    }
    [[nodiscard]] const CaseBeamCurrentPlacement& placement() const&& = delete;
    [[nodiscard]] const CaseBeamProjectedWorldVelocity& velocity() const& noexcept {
        return velocity_;
    }
    [[nodiscard]] const CaseBeamProjectedWorldVelocity& velocity() const&& = delete;
    [[nodiscard]] CaseBeamAcceptedPlacement history() const& noexcept;
    [[nodiscard]] CaseBeamAcceptedPlacement history() const&& = delete;

private:
    friend class CaseBeamStepTrial;
    CaseBeamStepState(core::AcceptedState&& accepted, CaseBeamCurrentPlacement&& placement,
                      CaseBeamProjectedWorldVelocity&& velocity) noexcept
        : accepted_(std::move(accepted)),
          placement_(std::move(placement)),
          velocity_(std::move(velocity)) {}

    core::AcceptedState accepted_;
    CaseBeamCurrentPlacement placement_;
    CaseBeamProjectedWorldVelocity velocity_;
};

class CaseBeamStepTrial {
public:
    /// Create the immutable initial candidate for the supplied physical model.
    /// The canonical SI values are encoded without projecting the matrix entries
    /// of the physical and anchor rotations. The designated numerical precision
    /// identifies the assessments, not a rounding of the state payload.
    [[nodiscard]] static core::Result<CaseBeamStepTrial>
    initial(const core::Model&, core::TrialId, core::NumericalGeneration, const CaseBeamReference&,
            CaseBeamMassGenerations, CaseFlowClockQuery, std::array<CaseBeamPhysicalNode, 2>&&,
            core::Precision, const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

    [[nodiscard]] static core::Result<CaseBeamStepTrial>
    begin(const CaseBeamStepState&, core::TrialId, core::NumericalGeneration,
          const CaseBeamReference&, CaseBeamMassGenerations, CaseFlowClockQuery,
          std::array<CaseBeamPhysicalNode, 2>&&, core::Precision,
          const structure::PgReferenceLimits&, core::ResourcePlan&,
          const case_clock_detail::Grid* = nullptr) noexcept;

    CaseBeamStepTrial(CaseBeamStepTrial&&) noexcept = default;
    CaseBeamStepTrial& operator=(CaseBeamStepTrial&&) noexcept = default;
    CaseBeamStepTrial(const CaseBeamStepTrial&) = delete;
    CaseBeamStepTrial& operator=(const CaseBeamStepTrial&) = delete;

    [[nodiscard]] const core::TrialState& trial() const& noexcept {
        return trial_;
    }
    [[nodiscard]] const core::TrialState& trial() const&& = delete;
    [[nodiscard]] const CaseBeamCurrentPlacement& placement() const& noexcept {
        return placement_;
    }
    [[nodiscard]] const CaseBeamCurrentPlacement& placement() const&& = delete;
    [[nodiscard]] const CaseBeamProjectedWorldVelocity& velocity() const& noexcept {
        return velocity_;
    }
    [[nodiscard]] const CaseBeamProjectedWorldVelocity& velocity() const&& = delete;

private:
    friend struct CaseBeamUniformTranslationCommit;
    friend class CaseBeamLoadedInitial;
    friend struct CaseBeamWeldIntegrator;
    friend struct CaseBeamFirstNewtonCommit;

    /// The full Case assessor must measure all conditions of this exact target.
    /// These ownership operations never issue or substitute physical evidence.
    [[nodiscard]] core::Result<CaseBeamStepState> commit_initial(const core::EvaluationReport&,
                                                                 core::AcceptedStateId,
                                                                 const std::stop_token&) & noexcept;
    [[nodiscard]] core::Result<CaseBeamStepState> commit(const CaseBeamStepState&,
                                                         const core::EvaluationReport&,
                                                         const std::stop_token&) & noexcept;

    [[nodiscard]] static core::Result<CaseBeamStepTrial>
    make(const core::Model&, const CaseBeamStepState*, core::TrialId, core::NumericalGeneration,
         const CaseBeamReference&, CaseBeamMassGenerations, CaseFlowClockQuery,
         std::array<CaseBeamPhysicalNode, 2>&&, core::Precision,
         const structure::PgReferenceLimits&, core::ResourcePlan&, bool restart = false,
         const case_clock_detail::Grid* = nullptr) noexcept;
    CaseBeamStepTrial(core::TrialState&& trial, CaseBeamCurrentPlacement&& placement,
                      CaseBeamProjectedWorldVelocity&& velocity) noexcept
        : trial_(std::move(trial)),
          placement_(std::move(placement)),
          velocity_(std::move(velocity)) {}

    core::TrialState trial_;
    CaseBeamCurrentPlacement placement_;
    CaseBeamProjectedWorldVelocity velocity_;
};

} // namespace uvlas::coupling::detail
