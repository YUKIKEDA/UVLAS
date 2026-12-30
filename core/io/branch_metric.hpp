#pragma once
#include "coupled/free_age.hpp"
#include "io/static_input.hpp"

namespace uvlas::io {
// In the reduced static order of predict_free: shell triples, age-major
// wake triples, then the exact signed speed difference in m/s.
struct BranchDirection {
    std::span<const double> high, low;
    Rational speed;
};
struct BranchPoint {
    const StaticInput& input;
    structure::PgChartInput free;
    std::span<const coupled::j1::AgePoint> wake;
};
class BranchMetric final {
    structure::PgTriple shell_, wake_;
    Rational speed_;
    std::size_t shell_entries_, order_;
    ExactLimits limits_;
    SourceDigest source_, requirements_;
    std::uint64_t branch_;
    BranchMetric(const PlateFields&, const StaticScales&, Rational, std::size_t, std::size_t,
                 ExactLimits);

    template <class Component>
    Rational project(const BranchDirection&, const Rational&, Component,
                     const std::stop_token&) const;

public:
    [[nodiscard]] static numeric::Result<BranchMetric>
    prepare(const StaticInput&, ExactLimits, const std::stop_token& = {}) noexcept;
    [[nodiscard]] numeric::Result<void> check_domain(const StaticInput&, const Rational& lower,
                                                     const Rational& upper,
                                                     const std::stop_token& = {}) const noexcept;
    [[nodiscard]] std::size_t order() const noexcept {
        return order_;
    }
    [[nodiscard]] const Rational& speed_scale() const& noexcept {
        return speed_;
    }
    const Rational& speed_scale() const&& = delete;
    // A positive product with the previous tangent preserves orientation.
    // The speed component itself need not keep its sign through a fold.
    [[nodiscard]] numeric::Result<Rational> product(const BranchDirection&, const BranchDirection&,
                                                    const std::stop_token& = {}) const noexcept;
    [[nodiscard]] numeric::Result<Rational>
    offset(const BranchDirection&, const BranchPoint& point, const BranchPoint& prediction,
           const std::stop_token& = {}, const Rational* trial_speed = nullptr) const noexcept;
};
} // namespace uvlas::io
