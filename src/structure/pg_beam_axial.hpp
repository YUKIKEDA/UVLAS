#pragma once

#include "pg_rigid_trace_action.hpp"

namespace uvlas::structure::detail {

/// Straight fixed-root beam in series with a rectangular, homogeneous
/// StVK patch (Poisson ratio zero). Explicit, coincident attachment and
/// endpoint frames. End traces span the thickness and use t in [0,1].
struct PgBeamAxialInput {
    const PgPreparedPatch& patch;
    const PgRigidSupportRows& attachment;
    const PgFullTrace& loaded_face;
    BeamReferenceFrame root, endpoint;
    const ExactRational& beam_rigidity_newtons;
    const ExactRational& shell_young_pascal;
    const ExactRational& tension_newtons;
    const ExactRational& force_tolerance_newtons;
    std::uint32_t maximum_updates;
};

struct PgBeamAxialSolution {
    PgSparseChartIdentity chart;
    ExactRational beam_extension, shell_entry_displacement, loaded_face_displacement;
    ExactRational joint_tension, root_reaction, shell_resultant;
    std::uint32_t updates{};
    /// Multipliers give one uniform traction representative. Only the
    /// action on admissible variations is independent of redundant rows.
    core::PlannedBuffer<PgCartesianExactPosition> coordinates, multipliers, external_force;
    PgRigidTraceAction attachment;
};

/// Uniform extension subspace, exact arithmetic. Limits apply to the
/// reduction and each trace call separately, with one shared resource plan.
[[nodiscard]] core::Result<PgBeamAxialSolution> solve_pg_beam_axial(const PgBeamAxialInput&,
                                                                    const PgReferenceLimits&,
                                                                    core::Workspace&,
                                                                    core::ResourcePlan&) noexcept;
} // namespace uvlas::structure::detail
