#pragma once
#include "numeric/owned_array.hpp"
#include "structure/pg_rank.hpp"
namespace uvlas::structure {
using PgUnit = boost::multiprecision::number<
    boost::multiprecision::cpp_int_backend<1536, 1536, boost::multiprecision::signed_magnitude,
                                           boost::multiprecision::checked, void>,
    boost::multiprecision::et_off>;
struct PgBound {
    PgUnit lo, hi;
};
struct PgTransformLimits {
    std::uint64_t bytes, actions;
};
// Input and output use packed upper columns (j*(j+1)/2+i), in units of
// 2^-bits. The supplied Gram enclosure must follow the selected basis.
class PgTransform {
public:
    // Move the basis only after certification succeeds.
    static numeric::Result<PgTransform> generate(PgRank&& rank, std::span<const PgBound> gram,
                                                 unsigned gram_bits, unsigned factor_bits,
                                                 unsigned transform_bits, PgTransformLimits,
                                                 const std::stop_token& stop = {}) noexcept;
    static numeric::Result<PgTransform> certify(PgRank&& rank, std::span<const PgBound> gram,
                                                unsigned gram_bits,
                                                std::span<const PgUnit> candidate,
                                                unsigned transform_bits, PgTransformLimits,
                                                const std::stop_token& stop = {}) noexcept;
    const PgRankData& basis() const& noexcept {
        return rank_.data();
    }
    const PgRankData& basis() const&& = delete;
    std::span<const PgUnit> units() const& noexcept {
        return t_;
    }
    std::span<const PgUnit> units() const&& = delete;
    unsigned bits() const noexcept {
        return bits_;
    }
    // B T for selected column j, indexed by row. T^-1 W for required
    // field k=0..32, indexed by transformed column.
    numeric::Result<PgMap> column(unsigned j) const noexcept;
    numeric::Result<PgMap> required(unsigned k) const noexcept;

private:
    PgTransform(PgRank&& rank, numeric::Array<PgUnit>&& t, unsigned bits) noexcept
        : rank_(std::move(rank)), t_(std::move(t)), bits_(bits) {}
    PgRank rank_;
    numeric::Array<PgUnit> t_;
    unsigned bits_;
};
} // namespace uvlas::structure
