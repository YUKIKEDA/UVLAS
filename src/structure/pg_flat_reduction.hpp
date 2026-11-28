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

    /// Shared physical bound for all original entries. Null denotes exact action.
    [[nodiscard]] virtual const ExactRational* absolute_entry_radius() const noexcept {
        return nullptr;
    }
    [[nodiscard]] virtual core::Result<core::PlannedBuffer<PgCartesianExactPosition>>
    apply(PgSparseChartInput original_direction, const PgReferenceLimits&,
          core::ResourcePlan&) const = 0;
};

struct PgFlatReductionLimits {
    PgReferenceLimits assembly;     ///< Total reduction and projection arithmetic.
    PgReferenceLimits chart_call;   ///< Each of at most 3 * maximum_columns chart applications.
    PgReferenceLimits tangent_call; ///< Each of at most maximum_columns original tangent actions.
    std::uint64_t maximum_columns;
    std::uint64_t maximum_nonzeros; ///< Includes stored zero centers with positive radius.
};

enum class PgFlatReflectionParity { Unknown, Even, Odd };

struct PgFlatResidualZeroProof {
    bool exact_zero;
    PgReferenceCallInfo work;
    PgFlatReflectionParity parity = PgFlatReflectionParity::Unknown;
};

/// Optional exact virtual-work identity owned by the same original trial.
class PgFlatResidualZeroCheck {
public:
    virtual ~PgFlatResidualZeroCheck() = default;
    [[nodiscard]] virtual core::Result<PgFlatResidualZeroProof>
    certify_zero_virtual_work(PgSparseChartInput, const PgReferenceLimits&, core::ResourcePlan&,
                              bool classify_tangent = false) const = 0;
};

struct PgFlatOriginalResidual {
    PgSparseChartIdentity chart;
    std::span<const PgShellCartesianEnclosure> values;
    const PgFlatResidualZeroCheck* zero_check = nullptr;
};

/// The fixed chart's reduced force enclosure and symmetric CSC tangent.
/// A published radius array is always aligned with the exact center's pattern.
class PgFlatReducedSystem {
public:
    PgFlatReducedSystem(PgFlatReducedSystem&&) noexcept = default;
    PgFlatReducedSystem& operator=(PgFlatReducedSystem&&) noexcept = default;

    /// Form -J^T R0 and J^T K J from the same qualified trial. Each transpose
    /// pair is checked for exact symmetry before publishing the LLT center.
    [[nodiscard]] static core::Result<PgFlatReducedSystem>
    prepare(const PgSparseChart&, PgFlatOriginalResidual, const PgFlatOriginalTangent&,
            core::NumericalGeneration rhs_generation, const PgFlatReductionLimits&,
            core::Workspace&, core::ResourcePlan&) noexcept;

    [[nodiscard]] PgSparseChartIdentity chart() const noexcept {
        return chart_;
    }
    [[nodiscard]] const numerics::SparseReal& center() const& noexcept {
        return center_;
    }
    [[nodiscard]] const numerics::SparseReal& center() const&& = delete;
    [[nodiscard]] const numerics::PrecisionBuffer<double>& projected_rhs() const& noexcept {
        return projected_rhs_;
    }
    [[nodiscard]] const numerics::PrecisionBuffer<double>& projected_rhs() const&& = delete;
    [[nodiscard]] std::span<const PgMaterialEnclosure> original_rhs() const& noexcept {
        return original_rhs_.values();
    }
    [[nodiscard]] std::span<const PgMaterialEnclosure> original_rhs() const&& = delete;
    [[nodiscard]] std::span<const double> tangent_radii() const& noexcept {
        return radii_.values().first(center_.values().size());
    }
    [[nodiscard]] std::span<const double> tangent_radii() const&& = delete;
    [[nodiscard]] PgReferenceCallInfo work() const noexcept {
        return work_;
    }

private:
    PgFlatReducedSystem(PgSparseChartIdentity id, numerics::SparseReal&& matrix,
                        core::PlannedBuffer<double>&& radii,
                        numerics::PrecisionBuffer<double>&& rhs,
                        core::PlannedBuffer<PgMaterialEnclosure>&& exact_rhs,
                        PgReferenceCallInfo accounting) noexcept
        : chart_(id),
          center_(std::move(matrix)),
          projected_rhs_(std::move(rhs)),
          original_rhs_(std::move(exact_rhs)),
          work_(accounting),
          radii_(std::move(radii)) {}

    [[nodiscard]] static PgFlatReducedSystem reduce(const PgSparseChart&, PgFlatOriginalResidual,
                                                    const PgFlatOriginalTangent&,
                                                    core::NumericalGeneration,
                                                    const PgFlatReductionLimits&, core::Workspace&,
                                                    core::ResourcePlan&);

    PgSparseChartIdentity chart_;
    numerics::SparseReal center_;
    numerics::PrecisionBuffer<double> projected_rhs_;
    core::PlannedBuffer<PgMaterialEnclosure> original_rhs_;
    PgReferenceCallInfo work_;
    core::PlannedBuffer<double> radii_;
};

} // namespace uvlas::structure::detail
