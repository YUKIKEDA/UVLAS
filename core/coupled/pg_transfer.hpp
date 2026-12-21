#pragma once
#include "structure/pg_material.hpp"

namespace uvlas::coupled::transfer {
using structure::shell::Scalar;
using structure::shell::Vec;
struct Key {
    std::uint64_t model, generation, patch, basis, trial;
    bool operator==(const Key&) const = default;
};
enum class Kind { Vertex, Collocation };
struct Site {
    Kind kind;
    std::uint64_t id;
    // Chart derivatives (s,t) with respect to chord and span at fixed zeta.
    std::array<Scalar, 2> chord, span;
};
struct State {
    Key key;
    std::span<const Vec> q, v, dq, dv;
};
struct Value {
    Vec position, velocity, chord, span, normal;
};
struct Output {
    Site site;
    Value current, delta;
};
struct Load {
    std::uint64_t vertex;
    Vec force, delta;
};
struct Result {
    Key key;
    std::vector<Output> sites;
    std::vector<Vec> generalized, delta;
};
// The supplied PG rows use the same ordered Cartesian columns (metres)
// as the state. Loads are assembled vertex forces, one per vertex in
// site order, after the edge and triangle distributions.
struct Patch {
    Key key;
    const structure::PgSamples& rows;
    std::span<const Site> sites;
};
[[nodiscard]] numeric::Result<Result> apply(Patch, State, std::span<const Load>,
                                            structure::shell::Limits,
                                            const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::transfer
