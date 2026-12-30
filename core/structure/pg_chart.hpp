#pragma once
#include "structure/pg_trace.hpp"

namespace uvlas::structure {
struct PgGlobalPatch {
    std::uint64_t physical{};
    const PgTransform& transform;
    const PgPartition& partition;
    const PgFrame& frame;
};
struct PgConstraintSource {
    std::uint64_t physical{};
    const PgTrace& trace;
    std::size_t left{};
    std::optional<std::size_t> right;
};
struct PgBlock {
    std::uint64_t physical{};
    PgTraceId basis{};
    unsigned offset{}, columns{};
};
struct PgOriginal {
    std::uint64_t physical{}, left{};
    std::optional<std::uint64_t> right;
    std::size_t ordinal{};
    PgTracePiece piece;
    PgTraceRow row;
};
struct PgGlobalData {
    PgTraceId id;
    unsigned columns{};
    std::vector<PgBlock> blocks;
    std::vector<PgOriginal> original;
    std::vector<std::size_t> offsets;
    PgMap terms;
    [[nodiscard]] std::span<const PgWeight> entries(std::size_t i) const& {
        return std::span(terms).subspan(offsets.at(i), offsets.at(i + 1) - offsets.at(i));
    }
    [[nodiscard]] std::span<const PgWeight> entries(std::size_t) const&& = delete;
};
struct PgChartLimits {
    PgTraceLimits trace{}; // all three components share rows and nonzero terms
    std::uint64_t patches{}, sources{}, pivots{}, row_terms{}, factor_terms{};
    bool measure_time{};
};
struct PgChartInput {
    PgTraceId id;
    std::span<const PgTriple> values;
};
using PgValues = std::vector<PgTriple>;
class PgGlobalConstraints {
public:
    [[nodiscard]] static numeric::Result<PgGlobalConstraints>
    prepare(std::span<const PgGlobalPatch>, std::span<const PgConstraintSource>, PgChartLimits,
            const std::stop_token& stop = {}) noexcept;
    [[nodiscard]] const PgGlobalData& data() const& noexcept {
        return data_;
    }
    [[nodiscard]] const PgGlobalData& data() const&& = delete;
    [[nodiscard]] numeric::Result<PgValues> apply(PgChartInput, PgTraceLimits,
                                                  const std::stop_token& stop = {}) const noexcept;
    [[nodiscard]] numeric::Result<PgValues>
    residual(PgChartInput, PgTraceLimits, const std::stop_token& stop = {}) const noexcept;
    [[nodiscard]] numeric::Result<PgValues>
    transpose(PgChartInput, PgTraceLimits, const std::stop_token& stop = {}) const noexcept;
    PgGlobalConstraints(PgGlobalConstraints&&) noexcept = default;
    PgGlobalConstraints& operator=(PgGlobalConstraints&&) noexcept = default;

private:
    friend class PgSparseChart;
    PgGlobalConstraints() = default;
    PgGlobalData data_{};
};
struct PgPivot {
    std::size_t original;
    unsigned column;
    std::size_t diagonal;
    PgMap lower, upper; // implicit unit diagonal in L
};
struct PgChartPreparation {
    std::uint64_t rank{}, nonzeros{}, factor_terms{}, pivot_capacity{}, row_capacity{},
        factor_capacity{}, bytes{}, actions{};
    std::optional<std::uint64_t> nanoseconds;
};
struct PgChartData {
    PgTraceId id;
    std::vector<unsigned> free_columns;
    std::vector<PgPivot> pivots;
    PgChartPreparation preparation;
};
struct PgDual {
    PgValues free_force, lambda;
};
struct PgReactions {
    PgDual dual;
    PgValues support;
};
class PgSparseChart {
public:
    // Preparation transfers the original equations only on success. Every
    // invocation has private scratch, so independent callers can reuse a chart.
    [[nodiscard]] static numeric::Result<PgSparseChart>
    prepare(PgGlobalConstraints&&, PgChartLimits, const std::stop_token& stop = {}) noexcept;
    [[nodiscard]] const PgGlobalConstraints& equations() const& noexcept {
        return equations_;
    }
    [[nodiscard]] const PgGlobalConstraints& equations() const&& = delete;
    [[nodiscard]] const PgChartData& data() const& noexcept {
        return data_;
    }
    [[nodiscard]] const PgChartData& data() const&& = delete;
    [[nodiscard]] numeric::Result<PgValues>
    position(PgChartInput, PgTraceLimits, const std::stop_token& stop = {}) const noexcept;
    [[nodiscard]] numeric::Result<PgValues>
    tangent(PgChartInput, PgTraceLimits, const std::stop_token& stop = {}) const noexcept;
    [[nodiscard]] numeric::Result<PgValues> lift(PgChartInput, PgChartInput rhs, PgTraceLimits,
                                                 const std::stop_token& stop = {}) const noexcept;
    [[nodiscard]] numeric::Result<PgDual>
    transpose(PgChartInput, PgTraceLimits, const std::stop_token& stop = {}) const noexcept;
    // Reconstruct C^T lambda from the original constraints, sharing
    // scratch with the dual reduction. Each transpose has its own cap.
    [[nodiscard]] numeric::Result<PgReactions>
    reactions(PgChartInput, PgTraceLimits, const std::stop_token& stop = {}) const noexcept;
    PgSparseChart(PgSparseChart&&) noexcept = default;
    PgSparseChart& operator=(PgSparseChart&&) noexcept = default;

private:
    PgSparseChart() = default;
    PgGlobalConstraints equations_;
    PgChartData data_{};
};
} // namespace uvlas::structure
