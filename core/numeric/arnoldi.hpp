#pragma once
#include "numeric/eigenpair.hpp"

#include <array>
#include <complex>
#include <limits>

namespace uvlas::numeric {
// Candidate generation only. The fixed operator is D^-1 A D / s_lambda.
// This binary64 interface carries no claim about physical action error.
class ScaledAction {
public:
    virtual ~ScaledAction() = default;
    [[nodiscard]] virtual EigenStamp stamp() const noexcept = 0;
    [[nodiscard]] virtual std::size_t order() const noexcept = 0;
    [[nodiscard]] virtual Result<void> apply(std::span<const double> input,
                                             std::span<double> output,
                                             const std::stop_token&) const noexcept = 0;
};
struct ArnoldiRequest {
    EigenStamp stamp;
    std::size_t nev, ncv;
    std::uint64_t iterations;
    double tolerance;
    std::span<const double> initial;
};
struct ArnoldiLimits {
    // Candidate capacity includes one possible conjugate at the boundary.
    // The backend estimate is not an RSS bound. Operator scratch is separate.
    std::uint64_t order, candidates, ncv, iterations, bytes, backend_estimate_bytes;
    // Combined estimate for a live candidate batch and backend scratch.
    std::uint64_t combined_bytes = std::numeric_limits<std::uint64_t>::max();
};
struct ArnoldiDiagnostics {
    std::size_t requested, subspace;
    std::optional<std::size_t> converged;
    std::optional<std::uint64_t> backend_iterations, backend_actions;
    std::uint64_t attempts, actions, bytes, backend_estimate_bytes;
};
struct ArnoldiFailure {
    Failure cause;
    ArnoldiDiagnostics diagnostics;
};
struct RitzCandidate {
    // In scaled coordinates. Never use the backend error as a certificate.
    std::complex<double> value;
    std::vector<std::complex<double>> vector;
    bool added_conjugate;
};
struct ArnoldiCandidates {
    EigenStamp stamp;
    ArnoldiDiagnostics diagnostics;
    std::size_t effective_nev, effective_ncv;
    std::uint64_t iteration_limit;
    double tolerance, initial_norm;
    std::array<unsigned char, 32> initial_sha256; // little-endian binary64 words
    std::vector<double> initial;
    std::vector<RitzCandidate> candidates;
};
// One Spectra 1.2.0 real LargestMagn attempt. Every output pair, including
// an added conjugate, needs an independent physical check before use.
[[nodiscard]] std::expected<ArnoldiCandidates, ArnoldiFailure>
largest_magnitude(const ScaledAction&, const ArnoldiRequest&, ArnoldiLimits, ActionQuota&,
                  const std::stop_token& = {}) noexcept;
// Restore phi = D z and lambda = s_lambda mu without dropping product tails.
// Includes temporary physical coordinates in the pair storage limit.
// Each candidate (including a completed conjugate) needs its own check.
[[nodiscard]] Result<PairCheck>
check_right_ritz(const PhysicalAction& op, const ArnoldiCandidates& batch, std::size_t index,
                 std::span<const double> diagonal, double multiplier, PairAccuracy accuracy,
                 PairLimits limits, ActionQuota& quota, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::numeric
