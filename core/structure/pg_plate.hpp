#pragma once
#include "numeric/owned_array.hpp"
#include "structure/pg_transform.hpp"

namespace uvlas::structure {
// Complete background, constant thickness and density one, integrated
// over the whole thickness. Frame and origin cancel from this measure.
struct PgPlateScale {
    Rational length, thickness;
};
class PgPlate {
public:
    static numeric::Result<PgPlate> integrate(PgRank&&, const PgPlateScale&, unsigned fraction,
                                              PgTransformLimits,
                                              const std::stop_token& stop = {}) noexcept;
    numeric::Result<PgTransform> condition(unsigned factor_bits, unsigned transform_bits,
                                           PgTransformLimits,
                                           const std::stop_token& stop = {}) && noexcept;
    std::span<const PgBound> bounds() const& noexcept {
        return gram_;
    }
    std::span<const PgBound> bounds() const&& = delete;
    const PgRankData& basis() const& noexcept {
        return rank_.data();
    }
    const PgRankData& basis() const&& = delete;
    unsigned bits() const noexcept {
        return bits_;
    }

private:
    PgPlate(PgRank&& rank, numeric::Array<PgBound>&& data, unsigned bits) noexcept
        : rank_(std::move(rank)), gram_(std::move(data)), bits_(bits) {}
    PgRank rank_;
    numeric::Array<PgBound> gram_;
    unsigned bits_;
};
} // namespace uvlas::structure
