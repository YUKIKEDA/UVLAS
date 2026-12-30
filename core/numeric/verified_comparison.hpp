#pragma once
#include "numeric/eigenpair.hpp"
#include "numeric/execution.hpp"

#include <boost/multiprecision/cpp_int.hpp>

#include <memory>

namespace uvlas::numeric {
// Physical SI coefficients, in the original equation and unknown order.
// Both input words and all input and evaluation errors must be included
// before constructing these intervals.
struct ComparisonEntry {
    boost::multiprecision::cpp_rational center, radius;
};
struct ComparisonLimits {
    // Peak logical array payload, including the retained matrices.
    // Excludes caller-owned inputs, scalar temporaries and allocator headers.
    std::uint64_t order, bytes, actions, input_bits;
};
// Owned array payload only. The column and retained phases each
// use two matrices; preparation includes column storage and bound
// includes retained storage. Caller-owned columns are separate.
// Preparation actions include ingestion, with all elimination pivots
// assumed active. Bound actions count one right-hand side.
struct ComparisonPlan {
    std::uint64_t column_bytes, preparation_bytes, retained_bytes, bound_bytes;
    std::uint64_t preparation_actions, bound_actions;
};
[[nodiscard]] Result<ComparisonPlan> comparison_plan(std::size_t order) noexcept;
struct ComparisonBounds {
    std::vector<boost::multiprecision::cpp_rational> absolute;
    std::uint64_t bytes, actions;
};
// Dense comparison for a small original linear system. Reuse only for
// right-hand sides at the same frozen model, trial, layout and scales.
// The live stamp must advance whenever the underlying operator changes.
class VerifiedComparison final {
    friend class ComparisonColumns;
    struct State;
    std::shared_ptr<const State> state_;
    explicit VerifiedComparison(std::shared_ptr<const State>) noexcept;

public:
    VerifiedComparison(const VerifiedComparison&) noexcept = default;
    VerifiedComparison& operator=(const VerifiedComparison&) noexcept = default;
    // Row-major A +/- W. The approximation to the inverse is internal.
    [[nodiscard]] static Result<VerifiedComparison>
    prepare(EigenStamp, std::size_t order, std::span<const ComparisonEntry>, ComparisonLimits,
            const std::stop_token& = {}, const ExecutionBudget* = nullptr) noexcept;
    [[nodiscard]] Result<ComparisonBounds> bound(EigenStamp,
                                                 std::span<const ComparisonEntry> residual,
                                                 ComparisonLimits, const std::stop_token& = {},
                                                 const ExecutionBudget* = nullptr) const noexcept;
    [[nodiscard]] const boost::multiprecision::cpp_rational& contraction() const& noexcept;
    const boost::multiprecision::cpp_rational& contraction() const&& = delete;
    [[nodiscard]] std::uint64_t preparation_bytes() const noexcept;
    [[nodiscard]] std::uint64_t preparation_actions() const noexcept;
};
// Append one SI column in ascending zero-based order. Each entry
// is rounded outward before append returns. Failed append or finish
// invalidates the assembly. Keep one owner per active construction.
class ComparisonColumns final {
    struct State;
    std::unique_ptr<State> state_;
    explicit ComparisonColumns(std::unique_ptr<State>) noexcept;
    friend class VerifiedComparison;
    Result<void> ingest(std::size_t, std::span<const ComparisonEntry>, std::size_t,
                        const std::stop_token&, const ExecutionBudget*) noexcept;

public:
    ~ComparisonColumns();
    ComparisonColumns(ComparisonColumns&&) noexcept;
    ComparisonColumns& operator=(ComparisonColumns&&) noexcept;
    [[nodiscard]] static Result<ComparisonColumns> start(EigenStamp, std::size_t order,
                                                         ComparisonLimits,
                                                         const std::stop_token& = {},
                                                         const ExecutionBudget* = nullptr) noexcept;
    [[nodiscard]] Result<void> append(std::size_t index, std::span<const ComparisonEntry> rows,
                                      const std::stop_token& = {},
                                      const ExecutionBudget* = nullptr) noexcept;
    [[nodiscard]] Result<VerifiedComparison> finish(const std::stop_token& = {},
                                                    const ExecutionBudget* = nullptr) && noexcept;
};
} // namespace uvlas::numeric
