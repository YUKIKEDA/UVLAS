#pragma once
#include "case_beam_first_newton.hpp"

namespace uvlas::coupling::detail::beam_newton {
struct Scales {
    std::array<BeamMassInterval, 12> placement, velocity, force;
};
struct Evaluated {
    CaseBeamStepTrial trial;
    CaseBeamInertiaNewton stage;
    CaseBeamBdf2Kinematics kinematic;
    CaseBeamStructuralAction momentum;
};
struct PointAssessment {
    core::PlannedBuffer<std::optional<CaseBeamFirstPoint>> points;
    double maximum;
};
Scales case_scales(const io::SiCase& source, const io::schema::Case& root, std::uint64_t beam,
                   structure::detail::ReferenceArithmetic& math, aero::detail::p1::Work& work);
const BeamMassInterval& force_row(const std::array<CaseBeamMassRow, 2>& rows, std::size_t i);
structure::ExactRational retained(const BeamMassInterval& word, core::Precision rep,
                                  aero::detail::LocalRootScratch& scratch,
                                  structure::detail::ReferenceArithmetic& math);
CaseBeamStructuralAction
eliminated_action(const CaseBeamInertiaNewton& stage, const core::TrialState& trial,
                  CaseBeamMassGenerations generations, const CaseBeamConstitutiveReference& law,
                  std::span<const BeamMassInterval, 12> values, const BeamMassInterval& slope,
                  const CaseBeamMassLimits& mass, CaseBeamInertiaWorkspace& workspace,
                  aero::detail::p1::Work& work);
PointAssessment assess_member_points(
    const io::SiCase& source, const io::schema::Case& root, const CaseBeamReferenceData& reference,
    const structure::ExactRational& time, const CaseBeamStepTrial& candidate,
    const CaseBeamInertiaNewton& stage, const Evaluated* previous,
    CaseBeamMassGenerations generations, const CaseBeamMassLimits& mass,
    CaseBeamInertiaWorkspace& workspace, bool exact_zero_correction, core::Precision rep,
    const structure::PgReferenceLimits& geometry, structure::detail::ReferenceArithmetic& math,
    aero::detail::p1::Work& work, core::ResourcePlan& plan, const CaseBeamPhysicalSample& now,
    const CaseBeamPhysicalSample* before, bool boundary);
void solve_weld_mass(std::span<BeamMassInterval>, std::span<BeamMassInterval>,
                     aero::detail::p1::Work&);
void check_clamp(const CaseBeamFixedSupportRows&, aero::detail::p1::Work&);
} // namespace uvlas::coupling::detail::beam_newton
