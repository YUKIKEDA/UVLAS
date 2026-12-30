#pragma once

#include "aero/topology.hpp"

#include <map>

namespace uvlas::aero::detail {
// Follow canonical induction edges. A raw edge may alias an owner
// with the opposite orientation. Neither face nor facet order is physical.
template <class Visit>
void steady_strips(const Topology& top, std::stop_token stop, Visit visit) {
    using numeric::Code;
    std::map<EdgeId, const Facet*> pending;
    std::map<FaceId, DirectedEdge> downstream;
    for (const auto& facet : top.facets()) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (!std::holds_alternative<Wake>(facet.role))
            continue;
        if (facet.child == Child::Single)
            throw Code::Unsupported;
        if (facet.child == Child::First) {
            if (!pending.emplace(facet.induction[2].id, &facet).second)
                throw Code::GeometryInvalid;
        } else {
            const auto rear = facet.induction[1];
            downstream.emplace(facet.face, DirectedEdge{rear.id, -rear.sign});
        }
    }
    for (const auto& te : top.trailing()) {
        auto front = te.wake_source;
        do {
            if (stop.stop_requested())
                throw Code::Cancelled;
            auto next = pending.find(front.id);
            if (next == pending.end() || next->second->induction[2] != front)
                throw Code::GeometryInvalid;
            const auto face = next->second->face;
            visit(face, te);
            pending.erase(next);
            front = downstream.at(face);
        } while (pending.contains(front.id));
    }
    if (!pending.empty())
        throw Code::GeometryInvalid;
}
} // namespace uvlas::aero::detail
