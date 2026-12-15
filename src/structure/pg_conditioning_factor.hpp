#pragma once

#include "pg_rank_storage.hpp"

namespace uvlas::structure::detail {

using PgConditioningFactor = RankInteger<3072>;

[[nodiscard]] inline std::size_t packed(std::size_t i, std::size_t j) noexcept {
    return j * (j + 1) / 2 + i;
}

template <class Work>
[[nodiscard]] RankWide conditioning_divide(Work& work, const RankWide& a, const RankWide& b) {
    work.charge(partition_mul(a.backend().size(), b.backend().size()));
    return RankWide{a / b};
}

template <class Work>
[[nodiscard]] RankWide conditioning_nearest(Work& work, const RankWide& a, const RankWide& b) {
    work.charge();
    if (a == 0)
        return {};
    const auto absolute = rank_abs(a);
    auto quotient = conditioning_divide(work, absolute, b);
    const auto twice_remainder = (absolute - rank_product(work, quotient, b)) << 1U;
    if (twice_remainder > b ||
        (twice_remainder == b && boost::multiprecision::bit_test(quotient, 0)))
        ++quotient;
    return a < 0 ? -quotient : quotient;
}

template <class Work>
[[nodiscard]] RankWide conditioning_rescale(Work& work, const RankWide& units, std::uint32_t from,
                                            std::uint32_t to) {
    work.charge();
    if (from > to)
        return conditioning_nearest(work, units, RankWide{1} << (from - to));
    auto shifted = rank_abs(units) << (to - from);
    return units < 0 ? -shifted : shifted;
}

/// Integer Newton iteration, started above the root. Charge each exact divide,
/// then use the exact integer halfway test to round a square root.
template <class Work>
[[nodiscard]] RankWide conditioning_root(Work& work, const RankWide& positive) {
    auto root = RankWide{1} << ((rank_bits(positive) + 1) / 2);
    for (;;) {
        work.charge();
        auto next = (root + conditioning_divide(work, positive, root)) >> 1U;
        if (next >= root)
            break;
        root = std::move(next);
    }
    if (positive > rank_product(work, root, root) + root)
        ++root;
    return root;
}

template <class Work, class Cell, class Bounds>
void conditioning_factor(Work& work, std::uint32_t gram_bits, std::uint32_t factor_bits,
                         std::size_t count, std::span<Cell> cells, Bounds bounds) {
    for (std::size_t j = 0; j < count; ++j)
        for (std::size_t i = 0; i <= j; ++i) {
            work.charge();
            const auto index = packed(i, j);
            const auto interval = bounds(index);
            auto residual = conditioning_rescale(work, RankWide{interval.lower} + interval.upper,
                                                 gram_bits + 1, 2 * factor_bits);
            for (std::size_t k = 0; k < i; ++k) {
                work.charge();
                const auto& left = cells[packed(k, i)];
                const auto& right = cells[packed(k, j)];
                if (left != 0 && right != 0)
                    residual -= rank_product(work, RankWide{left}, RankWide{right});
            }
            if (i == j) {
                if (residual <= 0)
                    throw PartitionAbort{
                        {core::FailureCode::PrecisionUnresolved, core::Operation::CertifyError}};
                cells[index] = Cell{conditioning_root(work, residual)};
            } else {
                const auto diagonal = RankWide{cells[packed(i, i)]};
                const auto value = conditioning_nearest(work, residual, diagonal);
                // A factor too large for the compact storage would contribute
                // at least 2^3072 to this column's diagonal sum of squares.
                if constexpr (std::is_same_v<Cell, RankCell>) {
                    if (rank_bits(value) > 1536)
                        throw PartitionAbort{{core::FailureCode::PrecisionUnresolved,
                                              core::Operation::CertifyError}};
                }
                cells[index] = Cell{value};
            }
        }
}

template <class Work, class Cell>
void conditioning_inverse(Work& work, std::span<const Cell> cells, std::uint32_t factor_bits,
                          std::uint32_t candidate_bits, std::span<PgConditioningFactor> column,
                          std::span<RankCell> candidate) {
    const auto one = RankWide{1} << (2 * factor_bits);
    // Columns to the left never read a factor to their right. Within
    // column j, row i reads only row i of the factor and the separate
    // full-precision solution column. Thus candidate may alias cells.
    for (std::size_t remaining = column.size(); remaining != 0; --remaining) {
        const auto j = remaining - 1;
        for (std::size_t rows = j + 1; rows > 0; --rows) {
            work.charge();
            const auto i = rows - 1;
            auto residual = i == j ? one : RankWide{};
            for (std::size_t k = i + 1; k <= j; ++k) {
                work.charge();
                const auto& coefficient = cells[packed(i, k)];
                if (coefficient != 0 && column[k] != 0)
                    residual -= rank_product(work, RankWide{coefficient}, RankWide{column[k]});
            }
            column[i] = PgConditioningFactor{
                conditioning_nearest(work, residual, RankWide{cells[packed(i, i)]})};
            candidate[packed(i, j)] = RankCell{
                conditioning_rescale(work, RankWide{column[i]}, factor_bits, candidate_bits)};
        }
    }
}

} // namespace uvlas::structure::detail
