#pragma once
#include "numeric/owned_array.hpp"
#include "structure/pg_dictionary.hpp"

#include <span>

namespace uvlas::structure {
struct PgPoint {
    Rational s, t;
    bool operator==(const PgPoint&) const = default;
};
struct PgRankLimits {
    unsigned vertices;
    std::uint64_t pieces, actions;
    unsigned digits, primes;
};
enum class PgField : std::uint8_t { R, P, C };
struct PgRow {
    PgField field;
    unsigned s, t;
    Power power;
    auto operator<=>(const PgRow&) const = default;
};
struct PgOrigin {
    PgKind kind;
    unsigned index;
    PgAxis axis;
    unsigned origin, degree;
    bool operator==(const PgOrigin&) const = default;
};
struct PgRankData {
    // Chart witness and positive area per half-cell, in dictionary order.
    PgGraph graph;
    numeric::Array<PgPoint> domain;
    numeric::Array<Rational> area;
    numeric::Array<PgOrigin> source;
    numeric::Array<PgRow> rows;
    // Candidate order: required fields, Cartesian translations X/Y/Z,
    // full V, then the kernel of the full background anchor.
    numeric::Array<PgMap> maps; // L=[G,I,J]. T[k] = maps[selected[k]].
    numeric::Array<unsigned> selected;
    numeric::Array<unsigned> pivot_rows; // Independent row minor certified in selected order.
    numeric::Array<PgMap> basis;         // B, indexed by row ordinal
    numeric::Array<PgMap> coordinates;   // [W,S,Z], indexed by basis ordinal
    unsigned required_rank{}, quadratic_rank{}, digits{}, prime{};
    std::uint64_t actions{};
};
class PgRank {
public:
    // Unconditioned local coefficient space only. Actions bound the major
    // scans and arithmetic work, not allocator bytes or wall clock time.
    [[nodiscard]] static numeric::Result<PgRank> make(const PgDictionary&, std::span<const PgPoint>,
                                                      PgRankLimits,
                                                      const std::stop_token& stop = {}) noexcept;
    [[nodiscard]] const PgRankData& data() const& noexcept {
        return data_;
    }
    [[nodiscard]] const PgRankData& data() const&& = delete;
    PgRank(PgRank&&) noexcept = default;
    PgRank& operator=(PgRank&&) noexcept = default;

private:
    PgRank() = default;
    PgRankData data_{};
};
} // namespace uvlas::structure
