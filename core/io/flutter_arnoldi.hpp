#pragma once
#include "io/static_input.hpp"
#include "numeric/arnoldi.hpp"

namespace uvlas::io {
struct FlutterTolerance {
    Rational budget;
    std::uint64_t observation;
};
// Exact requests for later physical checks. Candidate generation never
// discharges any of these, including a request for an adjoint or cluster.
struct FlutterRequirements {
    FlutterTolerance residual, normalization, orthogonality;
    std::optional<FlutterTolerance> backward;
    Rational association_absolute, association_relative;
    bool left, physical_coverage;
    std::vector<std::vector<std::uint64_t>> clusters;
};
struct FlutterArnoldi {
    InputDocument::Identity source, requirements;
    double multiplier, tolerance;
    std::size_t nev, ncv;
    std::vector<double> initial;
    numeric::ArnoldiLimits limits;
    std::uint64_t attempts, forward, adjoint, inverse;
    bool subspace;
    FlutterRequirements checks;
    [[nodiscard]] numeric::ArnoldiRequest request(numeric::EigenStamp stamp) const& noexcept {
        return {stamp, nev, ncv, limits.iterations, tolerance, initial};
    }
    numeric::ArnoldiRequest request(numeric::EigenStamp) const&& = delete;
};
struct FlutterAdmission {
    ExactLimits each;
    std::uint64_t actions, bytes;
    // Supplied by the prepared layout, never derived from the seed itself.
    std::optional<SourceDigest> layout;
};
// Only real largest-magnitude candidates. Pass the actual full-history order.
// No implicit choice of nev, ncv, seed, physical budgets or backend tolerance.
[[nodiscard]] numeric::Result<FlutterArnoldi>
read_flutter_arnoldi(const StaticInput&, std::size_t order, FlutterAdmission,
                     const std::stop_token& = {}) noexcept;
} // namespace uvlas::io
