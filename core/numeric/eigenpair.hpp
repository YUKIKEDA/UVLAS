#pragma once
#include "numeric/known_spectrum.hpp"

namespace uvlas::numeric {
// A single, already phase-fixed physical vector of a real operator.
// Right uses A; left requests the transpose of the very same operator.
enum class PairSide { Right, Left };
struct EigenStamp {
    std::uint64_t model, trial, generation, layout, scales, precision, transform, backend;
    bool operator==(const EigenStamp&) const = default;
};
struct BoundedWord {
    WordPair value;
    double error; // absolute component error in physical row units
};
class PhysicalAction {
public:
    virtual ~PhysicalAction() = default;
    [[nodiscard]] virtual EigenStamp stamp() const noexcept = 0;
    [[nodiscard]] virtual std::size_t order() const noexcept = 0;
    [[nodiscard]] virtual bool supports_two_word(PairSide) const noexcept = 0;
    // Consume both words and write every output word and error. A missing
    // precision or adjoint capability returns PrecisionUnsupported.
    [[nodiscard]] virtual Result<void> apply(PairSide, std::span<const WordPair>,
                                             std::span<BoundedWord>,
                                             const std::stop_token&) const noexcept = 0;
};
struct EigenTolerance {
    double budget;
    std::uint64_t observation, scope;
};
struct PairAccuracy {
    EigenTolerance residual, normalization;
    std::optional<EigenTolerance> backward;
};
struct PhysicalPair {
    EigenStamp stamp;
    PairSide side;
    Multiplier eigenvalue;
    std::span<const Multiplier> vector;
    std::span<const double> diagonal;
    double multiplier;
};
// Physical residual at the row attaining the largest scaled envelope.
// Center and action radius are separate Euclidean norms at that same row.
struct ResidualCheck {
    std::size_t row;
    double center, radius, envelope, budget;
};
struct PairLimits {
    // Owned array payload only. The callback supplies its own workspace.
    std::uint64_t order, bytes, norm_bits;
    // Optional caller-owned diagnostic. Never a substitute for PairCheck.
    std::optional<ResidualCheck>* residual = nullptr;
};
struct ActionQuota {
    // Shared across candidates, including failed attempts.
    std::uint64_t allowed, used;
};
struct PairCheck {
    EigenStamp stamp;
    PairSide side;
    Multiplier eigenvalue;
    std::vector<Multiplier> vector;
    std::vector<double> diagonal;
    double multiplier;
    PairAccuracy requested;
    std::size_t pivot;
    double residual_upper, normalization_upper;
    std::optional<double> backward_upper;
    std::uint64_t actions;
};
// EIG-03/04. Recheck one side; no extraction, association, isolation
// or physical coverage claim. Inputs are immutable throughout the call.
[[nodiscard]] Result<PairCheck> check_eigenpair(const PhysicalAction&, const PhysicalPair&,
                                                PairAccuracy, PairLimits, ActionQuota&,
                                                const std::stop_token& = {}) noexcept;
} // namespace uvlas::numeric
