#pragma once

#include <array>
#include <uvlas/structure/pg_shell_material.hpp>

namespace uvlas::structure::detail {

struct PgFlatLineCandidate {
    ExactRational step;            ///< Exact dyadic Newton step fraction.
    PgMaterialEnclosure potential; ///< Total potential in joules from the retained quartic.
    bool sufficient_decrease;      ///< The entire enclosure satisfies the Armijo bound.
    PgReferenceCallInfo work;
};

/// Owns the flat shell's total potential along one already computed Newton direction.
/// The caller binds the coefficient enclosures and the force/direction pairing to
/// the same read-only parent trial. Checking orientation and committing an accepted
/// state are the caller's responsibility.
class PgFlatLineSearch {
public:
    PgFlatLineSearch(PgFlatLineSearch&&) noexcept = default;
    PgFlatLineSearch& operator=(PgFlatLineSearch&&) noexcept = default;

    /// Coefficients are in ascending power of alpha; coefficient zero encloses
    /// the actual parent potential. A slope whose upper bound reaches zero
    /// fails before any candidate can be produced. The N4-05 maximum of 12
    /// candidates also applies when the caller requests more.
    [[nodiscard]] static core::Result<PgFlatLineSearch>
    prepare(const std::array<PgMaterialEnclosure, 5>& coefficients,
            const PgMaterialEnclosure& force_direction_dual, const ExactRational& minimum_step,
            std::uint64_t maximum_candidates, const PgReferenceLimits&,
            core::ResourcePlan&) noexcept;

    /// Iterate alpha=1,1/2,1/4,..., including the declared minimum if reached.
    /// Exhaustion returns NonlinearUnconverged. A failed call leaves the cursor
    /// unchanged and can be retried with an adequate budget.
    [[nodiscard]] core::Result<PgFlatLineCandidate> next(const PgReferenceLimits&,
                                                         core::ResourcePlan&) noexcept;

    [[nodiscard]] PgReferenceCallInfo preparation_work() const noexcept {
        return work_;
    }

private:
    PgFlatLineSearch(std::array<PgMaterialEnclosure, 5>&& coefficients, ExactRational&& slope,
                     ExactRational&& minimum, std::uint64_t maximum,
                     PgReferenceCallInfo work) noexcept
        : coefficients_(std::move(coefficients)),
          slope_floor_(std::move(slope)),
          minimum_(std::move(minimum)),
          maximum_(maximum),
          work_(work) {}

    std::array<PgMaterialEnclosure, 5> coefficients_;
    ExactRational slope_floor_;
    ExactRational minimum_;
    ExactRational previous_;
    std::uint64_t maximum_;
    std::uint64_t consumed_ = 0;
    PgReferenceCallInfo work_;
};

} // namespace uvlas::structure::detail
