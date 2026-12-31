#pragma once
#include "io/flutter_extraction.hpp"
#include "structure/pg_trace_detail.hpp"

namespace uvlas::io {
// Indices refer only to one checked real-operator spectrum. Positive and
// negative refer to the imaginary part. A repeated value is never paired
// by order. No numerical tolerance, isolation or physical mode count follows.
enum class DirectionEvidence { Unresolved, ExactConjugate };
struct ConjugateFamily {
    std::vector<std::size_t> positive, negative;
    DirectionEvidence direction{DirectionEvidence::Unresolved};
    bool balanced() const noexcept {
        return positive.size() == negative.size();
    }
};
struct ConjugateInventory {
    std::vector<std::size_t> real;
    std::vector<ConjugateFamily> nonreal;
};
// Compare the actual two-word values. Only a unique pair can establish
// exact conjugate directions up to a nonzero complex scalar. Anything
// weaker remains unresolved, including a rounding discrepancy.
[[nodiscard]] numeric::Result<ConjugateInventory>
inspect_conjugates(std::span<const CheckedMode>, structure::trace_detail::Work&) noexcept;
} // namespace uvlas::io
