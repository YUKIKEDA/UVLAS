#pragma once
#include "structure/pg_material.hpp"
#include "structure/pg_quadrature.hpp"
#include "structure/pg_transform.hpp"
#include "structure/pg_volume_gram.hpp"

#include <utility>

namespace uvlas::structure::shell {
struct OrientationLimits {
    std::uint64_t bytes, visits, integer_bits, splits;
};
struct LaminateLimits {
    PgReferenceLimits reference;
    std::uint64_t sample_bytes; // one transformed sample, as in pg_samples
    Limits material;            // retained action plus point scratch, total material visits
    OrientationLimits orientation;
};
// Evaluate a fixed volume rule, preserving its order and layer sides in stress.
// The transform and Cartesian state must belong to this reference. det F
// is checked over all closed prisms. This does not certify quadrature error.
[[nodiscard]] numeric::Result<Action> integrate_laminate(const PgTransform&, const PgFrame&,
                                                         const PgPartition&, const PgQuadrature&,
                                                         std::span<const Layer>, State,
                                                         LaminateLimits,
                                                         const std::stop_token& = {}) noexcept;

// The physical reference and the positive rule that defined its discrete
// inner product move with the basis. Material actions may use finer rules
// on this same partition; the Gram certificate never extends to those rules.
class ConditionedLaminate {
public:
    [[nodiscard]] const PgTransform& transform() const& noexcept {
        return transform_;
    }
    const PgTransform& transform() const&& = delete;
    [[nodiscard]] const PgPartition& partition() const& noexcept {
        return partition_;
    }
    const PgPartition& partition() const&& = delete;
    [[nodiscard]] const PgQuadrature& gram_rule() const& noexcept {
        return rule_;
    }
    const PgQuadrature& gram_rule() const&& = delete;

    [[nodiscard]] numeric::Result<Action>
    integrate(const PgQuadrature& rule, std::span<const Layer> layers, State state,
              LaminateLimits limits, const std::stop_token& stop = {}) const noexcept {
        return integrate_laminate(transform_, frame_, partition_, rule, layers, state, limits,
                                  stop);
    }

private:
    friend class LaminateGram;
    ConditionedLaminate(PgTransform&& t, PgFrame&& frame, PgPartition&& p,
                        PgQuadrature&& q) noexcept
        : transform_(std::move(t)),
          frame_(std::move(frame)),
          partition_(std::move(p)),
          rule_(std::move(q)) {}
    PgTransform transform_;
    PgFrame frame_;
    PgPartition partition_;
    PgQuadrature rule_;
};

class LaminateGram {
public:
    // Each stage transfers its inputs only on success. Precision or budget
    // failures during conditioning can be retried without repeating integration.
    [[nodiscard]] static numeric::Result<LaminateGram>
    prepare(PgRank&&, PgFrame&&, PgPartition&&, PgQuadrature&&, PgGramLimits,
            const std::stop_token& = {}) noexcept;
    [[nodiscard]] numeric::Result<ConditionedLaminate>
    condition(unsigned factor_bits, unsigned transform_bits, PgTransformLimits,
              const std::stop_token& = {}) && noexcept;

private:
    LaminateGram(PgVolumeGram&& g, PgFrame&& frame, PgPartition&& p, PgQuadrature&& q) noexcept
        : gram_(std::move(g)),
          frame_(std::move(frame)),
          partition_(std::move(p)),
          rule_(std::move(q)) {}
    PgVolumeGram gram_;
    PgFrame frame_;
    PgPartition partition_;
    PgQuadrature rule_;
};
} // namespace uvlas::structure::shell
