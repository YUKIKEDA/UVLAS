#pragma once

#include <boost/multiprecision/cpp_int.hpp>

#include <cstddef>
#include <cstdint>
#include <expected>
#include <map>
#include <vector>

namespace uvlas::structure {
using Rational = boost::multiprecision::cpp_rational;
struct Power {
    unsigned first, second;
    auto operator<=>(const Power&) const = default;
};
// Graph input uses s,t. Output cells always use u,v in [-1,1]^2.
using Coefficients = std::map<Power, Rational>;
struct PgGraph {
    unsigned n;
    Rational x0, width, sweep;
    Coefficients height;
};
enum class PgAxis : std::uint8_t { S, T };
enum class PgKind : std::uint8_t {
    Position,
    Reference,
    Director,
    Normal,
    Pair,
    Quadratic,
    AnchorR,
    AnchorP
};
struct PgColumn {
    PgKind kind;
    unsigned index; // tensor index, pair component or original anchor source
    PgAxis axis;    // curvature family, origin and degree for pairs only
    unsigned origin, degree;
    Coefficients r, p, c; // Phi = r + z*p/g^(3/2) + z^2*c/2
};
struct PgCell {
    unsigned s, t;
    Coefficients g;
    std::vector<PgColumn> columns; // pg_cell gives S. Full dictionaries append anchors.
};
struct PgLimits {
    std::uint64_t degree, columns, terms, integer_bits, payload_bytes;
};
enum class PgError : std::uint8_t { InvalidInput, ResourceExceeded, InternalError };
// Construct a single owned cell of the original coefficient dictionary.
// No claim of rank, conditioning or geometric qualification is made here.
// Payload excludes allocator overhead and multiprecision scratch space.
[[nodiscard]] std::expected<PgCell, PgError> pg_cell(const PgGraph&, unsigned s, unsigned t,
                                                     PgLimits limits) noexcept;
} // namespace uvlas::structure
