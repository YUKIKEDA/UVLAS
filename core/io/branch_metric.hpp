#pragma once
#include "io/static_input.hpp"

namespace uvlas::io {
// In the reduced static order of predict_free: shell triples, age-major
// wake triples, then the exact signed speed difference in m/s.
struct BranchDirection {
    std::span<const double> high, low;
    Rational speed;
};
class BranchMetric final {
    structure::PgTriple shell_, wake_;
    Rational speed_;
    std::size_t shell_entries_, order_;
    ExactLimits limits_;
    BranchMetric(const StaticScales&, Rational, std::size_t, std::size_t, ExactLimits);

public:
    [[nodiscard]] static numeric::Result<BranchMetric>
    prepare(const StaticInput&, ExactLimits, const std::stop_token& = {}) noexcept;
    [[nodiscard]] std::size_t order() const noexcept {
        return order_;
    }
    // A positive product with the previous tangent preserves orientation.
    // The speed component itself need not keep its sign through a fold.
    [[nodiscard]] numeric::Result<Rational> product(const BranchDirection&, const BranchDirection&,
                                                    const std::stop_token& = {}) const noexcept;
};
} // namespace uvlas::io
