#pragma once

#include "numeric/failure.hpp"
#include "numeric/owned_array.hpp"
#include "structure/pg_coefficients.hpp"

#include <array>
#include <stop_token>

namespace uvlas::structure {
struct PgWeight {
    unsigned column;
    Rational weight;
};
using PgMap = numeric::Array<PgWeight>;

struct PgDictionaryData {
    PgGraph graph;
    numeric::Array<PgCell> cells; // cs*(2*n)+ct, same column ordering in every cell
    unsigned original_columns;
    // R and P lifts appended in source order. The column index of each
    // anchor names its source in S. C stays inside the existing hat space.
    // extension[i] expresses L_a T_a of original column i in full V.
    numeric::Array<PgMap> extension;
    // X, Y, f, 8 global s-curvatures per component, normal X,Y,Z.
    std::array<PgMap, 30> required;
    // Scalar constant, repeated for each Cartesian translation.
    std::array<PgMap, 3> translation;
};

class PgDictionary {
public:
    // Bounds refer to all cells together. They cover the logical coefficient
    // payload and maps, not allocator metadata, Boost scratch or RSS.
    [[nodiscard]] static numeric::Result<PgDictionary>
    make(const PgGraph&, PgLimits, const std::stop_token& stop = {}) noexcept;
    [[nodiscard]] const PgDictionaryData& data() const& noexcept {
        return data_;
    }
    [[nodiscard]] const PgDictionaryData& data() const&& = delete;
    PgDictionary(PgDictionary&&) noexcept = default;
    PgDictionary& operator=(PgDictionary&&) noexcept = default;

private:
    PgDictionary() = default;
    PgDictionaryData data_{};
};
} // namespace uvlas::structure
