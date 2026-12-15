#pragma once

#include <uvlas/numerics/sparse_solve.hpp>
#include <uvlas/structure/pg_shell_material.hpp>

namespace uvlas::structure::detail {

/// Borrow the same original free layout of a prepared static trial. Tangent
/// radii are finite outward absolute bounds in the full CSC order and
/// include center projection error. Original RHS bounds enclose -J^T(f_e-f_L)
/// independently of its rounded linear representation.
struct PgFlatNewtonSystem {
    const numerics::linear::SparseOperator& center;
    std::span<const double> tangent_radii;
    const numerics::linear::Rhs<double>& projected_rhs;
    std::span<const PgMaterialEnclosure> original_rhs;
    const numerics::linear::Scales& scales;
};

struct PgFlatNewtonCorrection {
    numerics::linear::Solution<double> solution;
    double tangent_radius_norm_upper;
    PgReferenceCallInfo original_action_work;
};

struct ReferenceArithmetic;

/// Decode the actual retained correction entry, after validating its column shape.
[[nodiscard]] ExactRational pg_flat_correction_entry(const numerics::PrecisionBuffer<double>&,
                                                     std::size_t, ReferenceArithmetic&);

/// Qualify positive definiteness for the physical enclosure before using LLT
/// on its unshifted center. Recheck normalized residual and componentwise
/// backward bounds of the actual returned correction against the physical
/// interval system, retaining both words. Failures leave the trial unchanged.
/// The optional diagnostic identifies a failed row bound with tangent uncertainty.
[[nodiscard]] core::Result<PgFlatNewtonCorrection>
solve_pg_flat_correction(const PgFlatNewtonSystem&, const numerics::linear::Precision<double>&,
                         const numerics::linear::Accuracy&, const numerics::linear::Limits&,
                         const PgReferenceLimits&, core::ResourcePlan&,
                         bool* uncertain_tangent = nullptr) noexcept;

} // namespace uvlas::structure::detail
