#pragma once
#include "numeric/owned_array.hpp"
#include "structure/pg_partition.hpp"
#include "structure/pg_transform.hpp"
namespace uvlas::structure {
class PgQuadrature;
struct PgGramLimits {
    unsigned working_bits, output_bits;
    PgReferenceLimits reference;
    PgTransformLimits accumulation;
};
// Enclosure of the supplied finite rule, not an estimate of quadrature error.
class PgVolumeGram {
public:
    static numeric::Result<PgVolumeGram> integrate(PgRank&&, const PgFrame&, const PgPartition&,
                                                   const PgQuadrature&, PgGramLimits,
                                                   const std::stop_token& stop = {}) noexcept;
    numeric::Result<PgTransform> condition(unsigned factor_bits, unsigned t_bits, PgTransformLimits,
                                           const std::stop_token& stop = {}) && noexcept;
    std::span<const PgBound> bounds() const& noexcept {
        return data_;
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
    PgVolumeGram(PgRank&& rank, numeric::Array<PgBound>&& data, unsigned bits) noexcept
        : rank_(std::move(rank)), data_(std::move(data)), bits_(bits) {}
    PgRank rank_;
    numeric::Array<PgBound> data_;
    unsigned bits_;
};
} // namespace uvlas::structure
