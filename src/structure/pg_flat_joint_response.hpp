#pragma once

#include <optional>
#include <uvlas/numerics/sparse_solve.hpp>
#include <uvlas/structure/pg_shell_material.hpp>
#include <uvlas/structure/pg_sparse_chart.hpp>

namespace uvlas::structure::detail {

/// Names for a single correction against the unprojected operator.
struct PgFlatJointRefinement {
    core::RhsGeneration rhs;
    core::NumericalGeneration residual, correction;
};

/// Linear verification at the undeformed state. The first 3*N entries are
/// displacement (m), followed by 3*rank scaled KKT multipliers (N).
struct PgFlatJointRequest {
    const numerics::linear::Scales& scales;
    const numerics::linear::Precision<double>& precision;
    const numerics::linear::Accuracy& accuracy;
    const numerics::linear::Limits& linear_limits;
    core::RhsGeneration rhs{0};
    core::NumericalGeneration load_generation{0};
    std::uint64_t maximum_native_entries{};
    std::uint64_t maximum_kkt_entries{};
    const ExactRational& maximum_gap_metres;
    const ExactRational& maximum_imbalance_newtons;
    const ExactRational& maximum_constraint_work_joules;
    std::optional<PgFlatJointRefinement> refinement{};
};

/// Recovered fields are in original, unscaled chart order. The multipliers
/// represent forces ON the structure, not the multipliers on the KKT left.
/// Dependent rows get zero; only the resulting generalized force is unique.
struct PgFlatJointResponse {
    using Field = core::PlannedBuffer<PgCartesianExactPosition>;
    PgSparseChartIdentity chart;
    // Each certificate refers to its own projected RHS. The fields below
    // include both increments and are checked against the original equations.
    numerics::linear::Solution<double> initial_solution;
    std::optional<numerics::linear::Solution<double>> correction;
    core::PlannedBuffer<ExactRational> pivot_row_divisors;
    Field displacement_metres, original_multipliers_newtons, reaction_newtons;
    Field gap_metres, imbalance_newtons;
    ExactRational load_work_joules, twice_strain_energy_joules, constraint_work_joules;
};

/// Original static KKT for checking a homogeneous flat material across
/// multiple patches with fixed supports in the reference configuration.
[[nodiscard]] core::Result<PgFlatJointResponse>
solve_pg_flat_joint_response(const PgSparseChart&, std::span<const PgConstraintPatchBinding>,
                             const PgShellElasticLaw&, PgSparseChartInput load_newtons,
                             const PgFlatJointRequest&, const PgReferenceLimits&, core::Workspace&,
                             core::ResourcePlan&) noexcept;

} // namespace uvlas::structure::detail
