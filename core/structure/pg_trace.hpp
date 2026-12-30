#pragma once
#include "numeric/owned_array.hpp"
#include "structure/pg_partition.hpp"
#include "structure/pg_transform.hpp"

namespace uvlas::structure {
struct PgTraceSegment {
    std::size_t edge;
    Rational begin, end; // increasing common material parameter
    Rational from, to;   // fractions in the atomic edge's first -> second ordering
};
struct PgTraceSide {
    const PgTransform& transform;
    const PgPartition& partition;
    const PgFrame& frame;
    std::span<const PgTraceSegment> segments;
    std::optional<std::uint64_t> layer; // absent selects full thickness
};
// Logical storage of the trace, sparse assembly buffers and actions.
// Excludes allocator overhead and transient multiprecision scratch. The
// reference point check independently has to fit the remaining byte budget.
struct PgTraceLimits {
    std::uint64_t rows, nonzeros, bytes, actions, integer_bits;
};
struct PgInterval {
    Rational begin, end;
};
struct PgDepth {
    std::size_t edge;
    std::array<Rational, 2> lower, upper; // metres at common interval endpoints
};
struct PgTracePiece {
    PgInterval material;
    PgDepth left;
    std::optional<PgDepth> right;
    std::optional<PgInterval> overlap; // closure of strict positive overlap
};
struct PgTraceRow {
    std::size_t piece;
    PgField field;
    unsigned degree;
    std::size_t normalized;
    Rational scale;
    PgTriple rhs;
};
struct PgSharedRow {
    PgMap terms; // scalar columns, left then right, all three Cartesian axes
    std::size_t first;
};
using PgTraceId = std::array<unsigned char, 32>;
struct PgTraceState {
    PgTraceId left;
    std::optional<PgTraceId> right;
    numeric::Array<PgTriple> values;
};
struct PgTraceAction {
    numeric::Array<PgTriple> product, residual;
};
struct PgTraceData {
    PgTraceState reference; // physical q0
    numeric::Array<Rational> translation;
    unsigned left_columns{};
    numeric::Array<PgTracePiece> pieces;
    numeric::Array<PgSharedRow> normalized;
    numeric::Array<PgTraceRow> original;
    std::uint64_t nonzeros{}, bytes{}, actions{};
};
class PgTrace {
public:
    // Null right means support. A null prescription fixes the reference
    // configuration. A joint always has zero prescribed difference.
    [[nodiscard]] static numeric::Result<PgTrace>
    make(const PgTraceSide& left, const PgTraceSide* right, const PgTraceState* prescribed,
         PgTraceLimits, const std::stop_token& stop = {}) noexcept;
    [[nodiscard]] const PgTraceData& data() const& noexcept {
        return data_;
    }
    [[nodiscard]] const PgTraceData& data() const&& = delete;
    [[nodiscard]] numeric::Result<PgTraceAction>
    apply(const PgTraceState&, PgTraceLimits, const std::stop_token& stop = {}) const noexcept;
    [[nodiscard]] numeric::Result<PgTraceState>
    transpose(std::span<const PgTriple> original_duals, PgTraceLimits,
              const std::stop_token& stop = {}) const noexcept;
    [[nodiscard]] numeric::Result<numeric::Array<PgTriple>>
    restore(std::span<const PgTriple> normalized_duals, PgTraceLimits,
            const std::stop_token& stop = {}) const noexcept;
    PgTrace(PgTrace&&) noexcept = default;
    PgTrace& operator=(PgTrace&&) noexcept = default;

private:
    PgTrace() = default;
    PgTraceData data_{};
};
} // namespace uvlas::structure
