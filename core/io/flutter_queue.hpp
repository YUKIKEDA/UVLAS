#pragma once

#include "io/flutter_search.hpp"

namespace uvlas::io {
// Host bounds on exact keys, input rows, branch/component pairs and the
// trial journal. These never enlarge the Case's point and retry limits.
struct FlutterQueueLimits {
    std::uint64_t bits, rows, trials;
};
struct FlutterTrial {
    SourceDigest source, requirements;
    Rational step;
    std::uint64_t branch, attempt, parent;
    std::optional<Rational> from;
    Rational speed;
    bool operator==(const FlutterTrial&) const = default;
};
// Reports belong to the equilibrium solver. A correction means a prediction
// from the specified parent tangent followed by coupled Newton and original
// residual checks. An independently solved equilibrium can only be a seed.
enum class FlutterReport { Seed, Corrected, Reduce, LimitPoint, AmbiguousBranch, Rejected };
struct FlutterAttempt {
    FlutterTrial trial;
    FlutterReport report;
};
enum class FlutterState {
    Pending,
    ReachedUpper, // mechanical continuation only; no spectral or coverage claim
    NoIncrement,
    PointLimit,
    RetryLimit,
    NeedsArclength,
    LimitPoint,
    AmbiguousBranch,
    Rejected
};
struct FlutterRange {
    std::uint64_t branch;
    FlutterInterval interval;
    std::uint64_t parent{};
    std::optional<Rational> accepted;
    FlutterState state{FlutterState::Pending};
    // The untraversed interval starts at the last confirmed point, or
    // at the lower endpoint when no initial equilibrium was accepted.
    [[nodiscard]] const Rational& lower() const& noexcept {
        return accepted ? *accepted : interval.lower;
    }
    const Rational& lower() const&& = delete;
};
class FlutterQueue final {
    struct Branch {
        std::uint64_t id;
        FlutterContinuation policy;
        std::uint64_t points{}, retries{};
    };
    SourceDigest source_, requirements_;
    Rational step_;
    FlutterQueueLimits limits_;
    std::uint64_t points_, retries_;
    std::vector<Branch> branches_;
    std::vector<FlutterRange> ranges_;
    std::vector<Rational> targets_;
    std::vector<FlutterAttempt> journal_;
    FlutterQueue(const FlutterSearch&, FlutterQueueLimits);
    [[nodiscard]] std::size_t first() const;
    [[nodiscard]] FlutterTrial trial(std::size_t) const;

public:
    [[nodiscard]] static numeric::Result<FlutterQueue>
    make(const FlutterSearch&, FlutterQueueLimits, const std::stop_token& = {}) noexcept;
    // Replay only scheduling decisions. Cross-check every accepted point
    // against the independent keys of the retained spectra and the saved
    // next trial. Never call the equilibrium or eigensolver in replay.
    [[nodiscard]] static numeric::Result<FlutterQueue>
    restore(const FlutterSearch&, FlutterQueueLimits, std::span<const FlutterAttempt> journal,
            std::span<const FlutterRange> saved, std::span<const FlutterTrial> spectra,
            const std::optional<FlutterTrial>& pending, const std::stop_token& = {}) noexcept;
    // An empty queue can still contain stopped ranges. Inspect ranges()
    // before reporting any covered domain. Neither method runs a solver.
    [[nodiscard]] numeric::Result<std::optional<FlutterTrial>>
    next(const std::stop_token& = {}) const noexcept;
    [[nodiscard]] numeric::Result<void> submit(const FlutterTrial&, FlutterReport,
                                               const std::stop_token& = {}) noexcept;
    [[nodiscard]] std::span<const FlutterRange> ranges() const& noexcept {
        return ranges_;
    }
    std::span<const FlutterRange> ranges() const&& = delete;
    [[nodiscard]] std::vector<FlutterRange> release_ranges() && noexcept {
        return std::move(ranges_);
    }
    [[nodiscard]] std::span<const FlutterAttempt> journal() const& noexcept {
        return journal_;
    }
    std::span<const FlutterAttempt> journal() const&& = delete;
};
} // namespace uvlas::io
