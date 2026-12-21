#pragma once
#include "structure/pg_partition.hpp"

namespace uvlas::structure {
struct PgRuleNode {
    Rational x, weight;
};
using PgRule = std::span<const PgRuleNode>;
struct PgQuadratureLimits {
    std::uint64_t points, bytes, actions, integer_bits;
};
struct PgVolumeSample {
    std::size_t volume;
    PgVolumeLocation location;
    Rational weight;        // unit triangle x unit depth
    Rational mapped_weight; // includes triangle determinant and layer width
};
struct PgFaceSample {
    std::size_t face, volume;
    PgVolumeLocation location;
    Rational weight; // unit triangle or unit square
};
struct PgQuadratureData {
    std::array<unsigned char, 32> identity; // partition identity
    std::vector<PgVolumeSample> volumes;
    std::vector<PgFaceSample> horizontal, lateral;
    std::uint64_t bytes{}, actions{};
};
enum class PgFaceKind : std::uint8_t { Horizontal, Lateral };
struct PgWeightedVolume {
    PgReferencePoint point;
    PgRadical measure; // mapped_weight * det J, m^3
};
struct PgWeightedFace {
    PgReferencePoint point;
    PgVector area;          // outward Jacobian including face mapping, m^2
    PgRadical squared_norm; // unweighted m^4
    Rational weight;        // multiply area or its positive norm exactly once
};
class PgQuadrature {
public:
    // Fixed positive product rule. a,z also serve as edge,depth for
    // lateral traces. Supply separate lateral rules to include endpoints.
    [[nodiscard]] static numeric::Result<PgQuadrature>
    make(const PgPartition&, PgRule a, PgRule b, PgRule z, PgQuadratureLimits,
         const std::stop_token& stop = {}) noexcept;
    [[nodiscard]] static numeric::Result<PgQuadrature>
    make(const PgPartition&, PgRule a, PgRule b, PgRule z, PgRule edge, PgRule depth,
         PgQuadratureLimits, const std::stop_token& stop = {}) noexcept;
    [[nodiscard]] const PgQuadratureData& data() const& noexcept {
        return data_;
    }
    [[nodiscard]] const PgQuadratureData& data() const&& = delete;
    [[nodiscard]] numeric::Result<PgWeightedVolume>
    volume(const PgPartition&, const PgRank&, PgBasisIndex, const PgFrame&, std::size_t sample,
           PgReferenceLimits, const std::stop_token& stop = {}) const noexcept;
    [[nodiscard]] numeric::Result<PgWeightedFace>
    face(const PgPartition&, const PgRank&, PgBasisIndex, const PgFrame&, PgFaceKind,
         std::size_t sample, PgReferenceLimits, const std::stop_token& stop = {}) const noexcept;
    PgQuadrature(PgQuadrature&&) noexcept = default;
    PgQuadrature& operator=(PgQuadrature&&) noexcept = default;

private:
    PgQuadrature() = default;
    PgQuadratureData data_{};
};
} // namespace uvlas::structure
