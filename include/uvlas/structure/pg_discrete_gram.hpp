#pragma once

#include <array>
#include <uvlas/core/floating_point_environment.hpp>
#include <uvlas/structure/pg_conditioning.hpp>
#include <variant>

namespace uvlas::structure {
namespace detail {
struct PgChartGram;
}

/// Weight in the unit triangle and unit depth coordinates of the selected volume.
/// The exact physical Jacobian already includes the partition and layer map.
struct PgDiscreteVolumePoint {
    PgReferenceVolumePoint point;
    const ExactRational& weight;
};

/// One positive node of a normalized unit-interval rule.
struct PgLineQuadratureNode {
    const ExactRational& coordinate;
    const ExactRational& weight;
};

/// Tensor factors on [0,1]. The triangle map is (u,(1-u)*v).
struct PgVolumeProductRule {
    std::span<const PgLineQuadratureNode> radial, transverse, depth;
};

/// Exact immutable snapshot supporting the finite-rule qualification.
struct PgOwnedDiscreteVolumePoint {
    core::Index volume{};
    ExactRational u, v, depth, weight;
};

/// Source-rule point range and execution lane of one actual accumulation task.
struct PgDiscreteGramTask {
    core::Index first_point{}, after_last_point{};
    std::size_t lane{};
    core::FloatingPointEnvironment controls{};
};

/// Task order is the order of the finite reduction, independent of thread completion.
class PgDiscreteGramExecution {
public:
    static constexpr std::size_t capacity = 4;

    [[nodiscard]] std::span<const PgDiscreteGramTask> tasks() const& noexcept {
        return std::span{tasks_}.first(count_);
    }
    [[nodiscard]] std::span<const PgDiscreteGramTask> tasks() const&& = delete;
    [[nodiscard]] std::size_t lanes() const noexcept {
        return lanes_;
    }

private:
    friend class PgDiscreteGram;
    std::array<PgDiscreteGramTask, capacity> tasks_{};
    std::size_t count_{}, lanes_{};
};

/// Conditioning qualified against exactly the finite rule retained here.
class PgFixedDiscreteGramCertificate {
public:
    PgFixedDiscreteGramCertificate(PgFixedDiscreteGramCertificate&&) noexcept = default;
    PgFixedDiscreteGramCertificate& operator=(PgFixedDiscreteGramCertificate&&) noexcept = default;
    PgFixedDiscreteGramCertificate(const PgFixedDiscreteGramCertificate&) = delete;
    PgFixedDiscreteGramCertificate& operator=(const PgFixedDiscreteGramCertificate&) = delete;

    [[nodiscard]] const PgConditioningCertificate& conditioning() const& noexcept {
        return conditioning_;
    }
    [[nodiscard]] const PgConditioningCertificate& conditioning() const&& = delete;
    [[nodiscard]] std::span<const PgOwnedDiscreteVolumePoint> rule() const& noexcept {
        return rule_.values();
    }
    [[nodiscard]] std::span<const PgOwnedDiscreteVolumePoint> rule() const&& = delete;
    [[nodiscard]] PgDiscreteGramExecution execution() const noexcept {
        return rule_.size() == 0 ? PgDiscreteGramExecution{} : execution_;
    }
    [[nodiscard]] std::uint32_t worker_count() const noexcept {
        return static_cast<std::uint32_t>(execution().lanes());
    }

private:
    friend class PgDiscreteGram;
    PgFixedDiscreteGramCertificate(PgConditioningCertificate&&,
                                   core::PlannedBuffer<PgOwnedDiscreteVolumePoint>,
                                   PgDiscreteGramExecution) noexcept;

    PgConditioningCertificate conditioning_;
    core::PlannedBuffer<PgOwnedDiscreteVolumePoint> rule_;
    PgDiscreteGramExecution execution_;
};

struct PgDiscreteGramGrid {
    std::uint32_t working_fractional_bits;
    std::uint32_t output_fractional_bits;
};

struct PgDiscreteGramLimits {
    PgReferenceLimits arithmetic;
    std::uint64_t maximum_integer_steps = 0;
    std::uint64_t maximum_workers = 4; ///< Positive worker cap for the finite rule.
};

struct PgDiscreteGramInfo {
    PgReferenceCallInfo arithmetic;
    std::uint64_t integer_steps;
    std::size_t points;
    std::uint32_t worker_count = 1; ///< Actual workers. One denotes serial evaluation.
};

/// Encloses the density-one inner product for an explicit finite quadrature rule.
class PgDiscreteGram {
public:
    PgDiscreteGram(PgDiscreteGram&&) noexcept = default;
    PgDiscreteGram& operator=(PgDiscreteGram&&) noexcept = default;
    PgDiscreteGram(const PgDiscreteGram&) = delete;
    PgDiscreteGram& operator=(const PgDiscreteGram&) = delete;

    /// Point records are grouped in increasing volume order, cover every
    /// owned volume, and have strictly positive exact weights.
    /// Transfer the basis only after successful preparation.
    [[nodiscard]] static core::Result<PgDiscreteGram>
    prepare(PgReferenceBasis&&, std::span<const PgDiscreteVolumePoint>, PgDiscreteGramGrid,
            const PgDiscreteGramLimits&, core::Workspace&, core::ResourcePlan&) noexcept;

    /// Map positive interior tensor nodes into every owned volume in partition order.
    /// The factors each sum to one, with radial first moment one half.
    /// The resulting certificate applies to the mapped finite rule.
    [[nodiscard]] static core::Result<PgDiscreteGram>
    prepare_product(PgReferenceBasis&&, PgVolumeProductRule, PgDiscreteGramGrid,
                    const PgDiscreteGramLimits&, core::Workspace&, core::ResourcePlan&) noexcept;

    [[nodiscard]] core::Result<PgDiscreteGramEnclosure> enclosure() const& noexcept;
    [[nodiscard]] core::Result<PgDiscreteGramEnclosure> enclosure() const&& = delete;
    [[nodiscard]] std::span<const PgOwnedDiscreteVolumePoint> rule() const& noexcept {
        return rule_.values();
    }
    [[nodiscard]] std::span<const PgOwnedDiscreteVolumePoint> rule() const&& = delete;
    [[nodiscard]] PgDiscreteGramExecution execution() const noexcept {
        return rule_.size() == 0 ? PgDiscreteGramExecution{} : execution_;
    }
    [[nodiscard]] PgDiscreteGramInfo info() const noexcept {
        return info_;
    }

    /// Generate the transform and check its congruence and required fields against
    /// this enclosure. Leave the basis and enclosure available on failure.
    [[nodiscard]] core::Result<PgFixedDiscreteGramCertificate>
    generate_and_certify(PgConditioningGeneration, const PgConditioningLimits&, core::Workspace&,
                         core::ResourcePlan&) && noexcept;

private:
    friend struct detail::PgChartGram;
    using RuleInput = std::variant<std::span<const PgDiscreteVolumePoint>, PgVolumeProductRule>;
    template <class Output = PgDiscreteGram>
    [[nodiscard]] static core::Result<Output>
    prepare_rule(PgReferenceBasis&&, RuleInput, PgDiscreteGramGrid, const PgDiscreteGramLimits&,
                 core::Workspace&, core::ResourcePlan&,
                 const detail::PgChartGram* = nullptr) noexcept;

    PgDiscreteGram(PgReferenceBasis&&, core::PlannedBuffer<PgGramEntry>, std::uint32_t,
                   core::PlannedBuffer<PgOwnedDiscreteVolumePoint>, PgDiscreteGramExecution,
                   PgDiscreteGramInfo) noexcept;

    PgReferenceBasis basis_;
    core::PlannedBuffer<PgGramEntry> entries_;
    std::uint32_t fractional_bits_;
    core::PlannedBuffer<PgOwnedDiscreteVolumePoint> rule_;
    PgDiscreteGramExecution execution_;
    PgDiscreteGramInfo info_;
};

} // namespace uvlas::structure
