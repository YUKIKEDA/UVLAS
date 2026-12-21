#pragma once
#include "io/static_plate.hpp"
#include "structure/pg_plate.hpp"

namespace uvlas::io {
// Per-call limits retain the PG operators' units. The adapter separately
// bounds its edge/column scans and the logical segment and seed arrays.
struct PlatePreparationLimits {
    structure::PgLimits dictionary;
    structure::PgRankLimits rank;
    structure::PgPartitionLimits partition;
    structure::PgTransformLimits integration, conditioning;
    unsigned gram_bits, factor_bits, transform_bits;
    structure::PgTraceLimits trace;
    structure::PgChartLimits chart;
    std::uint64_t adapter_bytes, adapter_actions;
};
class PreparedStaticPlate {
    StaticPlate input_;
    structure::PgTransform transform_;
    structure::PgPartition partition_;
    structure::PgTrace support_;
    structure::PgSparseChart chart_;
    structure::PgValues free_;
    PreparedStaticPlate(StaticPlate&&, structure::PgTransform&&, structure::PgPartition&&,
                        structure::PgTrace&&, structure::PgSparseChart&&,
                        structure::PgValues&&) noexcept;
    friend numeric::Result<PreparedStaticPlate>
    prepare_static_plate(StaticPlate&&, const PlatePreparationLimits&,
                         const std::stop_token&) noexcept;

public:
    PreparedStaticPlate(PreparedStaticPlate&&) noexcept = default;
    PreparedStaticPlate& operator=(PreparedStaticPlate&&) noexcept = default;
    [[nodiscard]] const StaticPlate& input() const& noexcept {
        return input_;
    }
    const StaticPlate& input() const&& = delete;
    [[nodiscard]] const structure::PgValues& reference() const& noexcept {
        return support_.data().reference.values;
    }
    const structure::PgValues& reference() const&& = delete;
    [[nodiscard]] std::span<const Rational> translation() const& noexcept {
        return support_.data().translation;
    }
    std::span<const Rational> translation() const&& = delete;
    // These views borrow this owner. Reconstruct them after moving it.
    [[nodiscard]] structure::shell::PlateTrial trial() const& noexcept {
        const auto& plate = input_.data();
        return {chart_, {plate.shell, transform_, partition_, plate.frame}, plate.law};
    }
    structure::shell::PlateTrial trial() const&& = delete;
    [[nodiscard]] structure::PgChartInput seed() const& noexcept {
        return {chart_.data().id, free_};
    }
    structure::PgChartInput seed() const&& = delete;
};
// On failure the caller still owns the unchanged input. The seed is a
// constrained reference configuration, not a converged coupled equilibrium.
[[nodiscard]] numeric::Result<PreparedStaticPlate>
prepare_static_plate(StaticPlate&&, const PlatePreparationLimits&,
                     const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
