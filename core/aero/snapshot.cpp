#include "aero/exact.hpp"
#include "aero/packet.hpp"

#include <boost/hash2/sha2.hpp>

#include <algorithm>
#include <bit>
#include <cmath>
#include <new>

namespace uvlas::aero::detail {
namespace {
using numeric::Code;
struct Encoder {
    boost::hash2::sha2_256 hash;
    std::stop_token stop;
    void add(std::uint64_t number) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        std::array<unsigned char, 8> bytes;
        for (auto& b : bytes) {
            b = static_cast<unsigned char>(number & 255);
            number >>= 8;
        }
        hash.update(bytes.data(), bytes.size());
    }
    void add(numeric::WordPair value) {
        add(std::bit_cast<std::uint64_t>(value.hi));
        add(std::bit_cast<std::uint64_t>(value.lo));
    }
    template <class T>
    void optional(std::optional<T> id) {
        add(id.has_value());
        if (id)
            add(id->value);
    }
    void edge(DirectedEdge e) {
        add(e.id.value);
        add(e.sign > 0);
    }
    void topology(TopologyInput in) {
        add(in.points.size());
        for (const auto& p : in.points) {
            add(p.id.value);
            add(p.map.value);
            add(p.map_version);
            optional(p.alias_of);
            for (const auto& v : p.reference)
                add(v);
            for (const auto& v : p.current)
                add(v);
        }
        add(in.edges.size());
        for (const auto& e : in.edges) {
            add(e.id.value);
            add(e.from.value);
            add(e.to.value);
            optional(e.alias_of);
        }
        add(in.faces.size());
        for (const auto& f : in.faces) {
            add(f.id.value);
            add(f.role.index());
            if (auto* w = std::get_if<Wake>(&f.role))
                add(w->band.value);
            add(f.shape.index());
            if (auto* t = std::get_if<Triangle>(&f.shape)) {
                add(t->id.value);
                for (auto p : t->vertices)
                    add(p.value);
                for (auto e : t->boundary)
                    edge(e);
            } else {
                const auto& q = std::get<Quad>(f.shape);
                for (auto child : q.children)
                    add(child.value);
                for (auto p : q.vertices)
                    add(p.value);
                for (auto e : q.boundary)
                    edge(e);
                edge(q.diagonal);
            }
        }
        add(in.trailing.size());
        for (auto e : in.trailing)
            edge(e);
    }
};
} // namespace
numeric::Result<GeometryKey> identify(const Contact::Owner& owner, numeric::WordPair radius,
                                      GeometryContext ctx, std::stop_token stop) noexcept {
    try {
        if (!owner)
            throw Code::InvalidInput;
        if (!std::isfinite(radius.hi) || !std::isfinite(radius.lo) || !std::isfinite(ctx.time))
            throw Code::Nonfinite;
        if (exact(radius) < 0)
            throw Code::InvalidInput;
        Encoder encoder{{}, stop};
        encoder.add(1); // canonical little-endian encoding version
        encoder.add(ctx.model.value);
        encoder.add(ctx.reference.value);
        encoder.add(ctx.current.value);
        encoder.add(ctx.connectivity.value);
        encoder.add(ctx.mapping.value);
        encoder.add(ctx.kernel.value);
        encoder.add(ctx.radius.value);
        encoder.add(ctx.precision.value);
        encoder.add(ctx.numerical.value);
        encoder.add(std::bit_cast<std::uint64_t>(ctx.time));
        encoder.add(radius);
        encoder.topology(owner->topology().input());
        auto hash = encoder.hash.result();
        GeometryKey result{ctx, {}};
        std::copy(hash.begin(), hash.end(), result.digest.begin());
        return result;
    } catch (Code code) {
        return std::unexpected(numeric::Failure(code, "geometry identity"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure(Code::ResourceExceeded, "geometry identity"));
    } catch (...) {
        return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "geometry identity"));
    }
}
} // namespace uvlas::aero::detail
