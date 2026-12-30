#pragma once
#include "numeric/verified_comparison.hpp"

namespace uvlas::numeric {
// Only first-derivative information. A fold also needs a separate
// second-order test. Multiple directions refers to ker [F_z F_U].
enum class BranchKind { Regular, FoldCandidate, MultipleDirections, Unresolved };
struct RankRange {
    std::size_t lower, upper;
};
struct BranchRank {
    BranchKind kind;
    RankRange state, augmented;
    std::optional<boost::multiprecision::cpp_rational> contraction;
};
// n original equations, row-major n x n F_z and a separate n-vector
// F_U. Bounds must include the entire map and linearization uncertainty.
// The comparison and interval elimination are sequential stages;
// limits apply separately to each. input_bits also bounds reduced
// rational entries retained by elimination. No numerical rank threshold.
[[nodiscard]] Result<BranchRank> branch_rank(EigenStamp, std::span<const ComparisonEntry> state,
                                             std::span<const ComparisonEntry> speed,
                                             ComparisonLimits, const std::stop_token& = {},
                                             const ExecutionBudget* = nullptr) noexcept;
} // namespace uvlas::numeric
