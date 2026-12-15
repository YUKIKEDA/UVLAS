#pragma once

#include <optional>
#include <stop_token>
#include <uvlas/numerics/sparse_solve.hpp>
#include <uvlas/structure/pg_shell_material.hpp>
#include <uvlas/structure/pg_sparse_chart.hpp>

namespace uvlas::structure::detail {

struct ReferenceArithmetic;
struct PgFlatColumnScratch;
struct PgFlatNativeStiffnessEntry;
class PgFlatDirectionScratch;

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

private:
    friend class PgFlatReducedSystem;
    // An empty view supplies no structural bound. Only exact actions can
    // use the absence of an entry to exclude a reduced pair.
    [[nodiscard]] virtual std::span<const PgFlatNativeStiffnessEntry>
    exact_pattern(PgSparseChartIdentity, std::size_t) const noexcept {
        return {};
    }
    // Scratch belongs to this reduction of one immutable tangent only.
    [[nodiscard]] virtual std::uint64_t column_rationals() const noexcept {
        return 0;
    }
    [[nodiscard]] virtual core::Result<core::PlannedBuffer<PgCartesianExactPosition>>
    apply_column(PgSparseChartInput input, const PgReferenceLimits& limits,
                 core::ResourcePlan& plan, PgFlatColumnScratch*) const {
        return apply(input, limits, plan);
    }
};

enum class PgFlatTangentRetention : std::uint8_t { Projected, OriginalEnclosure };

struct PgFlatReductionLimits {
    PgReferenceLimits assembly;     ///< Total reduction and projection arithmetic.
    PgReferenceLimits chart_call;   ///< Each of at most 3 * maximum_columns chart applications.
    PgReferenceLimits tangent_call; ///< Each of at most maximum_columns original tangent actions.
    std::uint64_t maximum_columns{};
    std::uint64_t maximum_nonzeros{}; ///< Includes stored zero centers with positive radius.
    PgFlatTangentRetention tangent_retention = PgFlatTangentRetention::Projected;
};

enum class PgFlatReflectionParity : std::uint8_t { Unknown, Even, Odd };

struct PgFlatResidualZeroProof {
    bool exact_zero{};
    PgReferenceCallInfo work;
    PgFlatReflectionParity parity = PgFlatReflectionParity::Unknown;
};

/// Optional exact virtual-work identity owned by the same original trial.
class PgFlatResidualZeroCheck {
public:
    virtual ~PgFlatResidualZeroCheck() = default;
    [[nodiscard]] virtual core::Result<PgFlatResidualZeroProof>
    certify_zero_virtual_work(PgSparseChartInput, const PgReferenceLimits&, core::ResourcePlan&,
                              bool classify_tangent, PgFlatDirectionScratch&) const = 0;
};

struct PgFlatOriginalResidual {
    PgSparseChartIdentity chart;
    std::span<const PgShellCartesianEnclosure> values;
    const PgFlatResidualZeroCheck* zero_check = nullptr;
};

/// Read-only original tangent enclosure on the reduced system's symmetric CSC pattern.
struct PgFlatReducedTangentView {
    /// CSC traversal order with all strictly upper slots omitted.
    std::span<const ExactRational> lower_centers;
    const ExactRational& entry_radius; ///< Unprojected radius at every stored slot.
};

/// The fixed chart's reduced force enclosure and symmetric CSC tangent.
/// Binary64 radii are aligned with the projected center's pattern.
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

    /// Bind a newly owned projection to the same matrix and exact intervals.
    /// The source system is consumed only after both retained planes match.
    [[nodiscard]] core::Result<PgFlatReducedSystem>
    with_restored_rhs(numerics::PrecisionBuffer<double>&&, const std::stop_token&) && noexcept;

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
    [[nodiscard]] std::optional<PgFlatReducedTangentView> original_tangent() const& noexcept {
        if (!original_radius_ || lower_count_ > original_lower_.size())
            return std::nullopt;
        return PgFlatReducedTangentView{original_lower_.values().first(lower_count_),
                                        *original_radius_};
    }
    [[nodiscard]] std::optional<PgFlatReducedTangentView> original_tangent() const&& = delete;
    [[nodiscard]] PgReferenceCallInfo work() const noexcept {
        return work_;
    }

private:
    PgFlatReducedSystem(PgSparseChartIdentity id, numerics::SparseReal&& matrix,
                        core::PlannedBuffer<double>&& radii,
                        numerics::PrecisionBuffer<double>&& rhs,
                        core::PlannedBuffer<PgMaterialEnclosure>&& exact_rhs,
                        PgReferenceCallInfo accounting, core::PlannedBuffer<ExactRational>&& lower,
                        std::size_t lower_count, std::optional<ExactRational>&& radius) noexcept
        : chart_(id),
          center_(std::move(matrix)),
          projected_rhs_(std::move(rhs)),
          original_rhs_(std::move(exact_rhs)),
          work_(accounting),
          radii_(std::move(radii)),
          original_lower_(std::move(lower)),
          lower_count_(lower_count),
          original_radius_(std::move(radius)) {}

    static void lift_support(const PgSparseChart&, std::span<std::uint64_t>, std::size_t,
                             ReferenceArithmetic&);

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
    core::PlannedBuffer<ExactRational> original_lower_;
    std::size_t lower_count_;
    std::optional<ExactRational> original_radius_;
};

} // namespace uvlas::structure::detail
