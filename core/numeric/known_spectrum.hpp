#pragma once

#include "numeric/precision.hpp"

#include <stop_token>

namespace uvlas::numeric {
// A multiplier of a real one-step operator. Binary64 uses zero low words.
struct Multiplier {
    WordPair real, imag;
};
struct Growth {
    double rate, uncertainty; // supplied in inverse seconds
};
struct SearchRoot {
    Multiplier value;
    std::optional<Growth> growth; // no finite log for the zero multiplier
};
struct Association {
    double eigenvalue_scale, absolute, relative;
};
struct SearchLimits {
    std::uint64_t roots, actions;
};
enum class RootKind : std::uint8_t { Zero, PositiveReal, NegativeReal, Oscillatory };
enum class GrowthSign : std::uint8_t { Decaying, Unresolved, Growing };
struct RootGroup {
    // Index sets only. A non-singleton has no unique internal pairing.
    std::vector<std::size_t> reference, observed;
};
struct RootDiagnostic {
    RootKind kind;
    GrowthSign growth;
    bool at_static_boundary; // exactly +1, not a physical divergence certificate
};
struct SpectrumComparison {
    Association policy;
    std::vector<Multiplier> reference;
    std::vector<SearchRoot> observed;
    std::vector<RootGroup> groups;
    std::vector<RootDiagnostic> diagnostics; // observed order
    std::uint64_t actions;
};
// Compare with an independently known complete spectrum of the same
// real step map. This is neither an eigensolver residual certificate
// nor a physical mode identification, coverage or stability decision.
[[nodiscard]] Result<SpectrumComparison>
compare_known_spectrum(std::span<const Multiplier> reference, std::span<const SearchRoot> observed,
                       Association policy, SearchLimits limits,
                       const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::numeric
