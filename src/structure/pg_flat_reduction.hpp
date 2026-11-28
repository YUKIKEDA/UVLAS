#pragma once

#include <uvlas/numerics/sparse_solve.hpp>
#include <uvlas/structure/pg_shell_material.hpp>
#include <uvlas/structure/pg_sparse_chart.hpp>

namespace uvlas::structure::detail {

/// Apply the original elastic tangent of one immutable flat-shell trial.
/// Input and output use the full chart's exact coefficient triples, in XYZ order.
class PgFlatOriginalTangent {
public:
    virtual ~PgFlatOriginalTangent() = default;
    [[nodiscard]] virtual core::Result<core::PlannedBuffer<PgCartesianExactPosition>>
    apply(PgSparseChartInput original_direction, const PgReferenceLimits&,
          core::ResourcePlan&) const = 0;
};

struct PgFlatReductionLimits {
    PgReferenceLimits assembly;     ///< Total reduction and projection arithmetic.
    PgReferenceLimits chart_call;   ///< Each of at most 2 * maximum_columns chart applications.
    PgReferenceLimits tangent_call; ///< Each of at most maximum_columns original tangent actions.
    std::uint64_t maximum_columns;
    std::uint64_t maximum_nonzeros;
};

struct PgFlatOriginalResidual {
    PgSparseChartIdentity chart;
    std::span<const PgShellCartesianEnclosure> values;
};

class PgFlatReducedSystem {
public:
    PgFlatReducedSystem(PgSparseChartIdentity id, numerics::SparseReal&& matrix,
                        core::PlannedBuffer<double>&& radii,
                        numerics::PrecisionBuffer<double>&& rhs,
                        core::PlannedBuffer<PgMaterialEnclosure>&& exact_rhs,
                        PgReferenceCallInfo accounting) noexcept
        : chart(id),
          center(std::move(matrix)),
          projected_rhs(std::move(rhs)),
          original_rhs(std::move(exact_rhs)),
          work(accounting),
          radii_(std::move(radii)) {}

    [[nodiscard]] std::span<const double> tangent_radii() const& noexcept {
        return radii_.values().first(center.values().size());
    }
    [[nodiscard]] std::span<const double> tangent_radii() const&& = delete;

    PgSparseChartIdentity chart;
    numerics::SparseReal center;
    numerics::PrecisionBuffer<double> projected_rhs;
    core::PlannedBuffer<PgMaterialEnclosure> original_rhs;
    PgReferenceCallInfo work;

private:
    core::PlannedBuffer<double> radii_;
};

/// Form -J^T R0 and J^T K J from the fixed chart, retaining all nonzero
/// columns in sparse CSC. The physical original tangent and residual must
/// already belong to the same qualified trial. Each transpose pair is checked
/// for exact symmetry before publishing the reduced LLT center.
[[nodiscard]] core::Result<PgFlatReducedSystem>
reduce_pg_flat_newton_system(const PgSparseChart&, PgFlatOriginalResidual original_residual,
                             const PgFlatOriginalTangent&, core::NumericalGeneration rhs_generation,
                             const PgFlatReductionLimits&, core::Workspace&,
                             core::ResourcePlan&) noexcept;

} // namespace uvlas::structure::detail
