#pragma once
#include "coupled/pg_motion.hpp"

namespace uvlas::coupled::j1::grid {
struct Work {
    std::uint64_t remaining;
    const std::stop_token& stop;
    void tick() {
        if (stop.stop_requested())
            throw numeric::Failure(numeric::Code::Cancelled, "j1.cancel");
        if (!remaining)
            throw numeric::Failure(numeric::Code::ResourceExceeded, "j1.actions");
        --remaining;
    }
};
struct Mesh {
    std::vector<aero::Point> points;
    std::vector<aero::Face> faces;
    std::vector<aero::Edge> edges;
    std::vector<aero::DirectedEdge> trailing;
    std::vector<transfer::Site> sites;
    structure::PgSamples rows;
    aero::TopologyInput input() const& {
        return {points, edges, faces, trailing};
    }
    aero::TopologyInput input() const&& = delete;
};
Mesh build(const structure::PgGlobalPatch&, PlateGrid, unsigned intervals, const MappingLimits&,
           Work&);
numeric::WordPair pack(const structure::Rational&, structure::Rational&,
                       const structure::Rational&);
std::pair<structure::Rational, structure::Rational> read(const aero::detail::P1Enclosure&);
struct Variations {
    std::span<const structure::PgTriple> direction;
    std::vector<aero::detail::PointVariation> points;
    std::vector<aero::detail::Station> stations;
    transfer::Widths error;
    std::vector<structure::PgTriple> vertex_speed{};
};
void propagate(Variations&, const Mesh&, const transfer::Widths&, Work&,
               std::span<const structure::PgTriple> velocity = {});
} // namespace uvlas::coupled::j1::grid
