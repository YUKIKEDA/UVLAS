#include "structure/pg_partition_detail.hpp"

#include <boost/hash2/sha2.hpp>

#include <algorithm>

namespace uvlas::structure::partition_detail {
namespace {
struct Stream {
    Work& work;
    boost::hash2::sha2_256 hash;
    void octet(unsigned char value) {
        work.visit();
        hash.update(&value, 1);
    }
    void word(std::uint64_t value) {
        for (unsigned i = 8; i > 0; --i)
            octet(static_cast<unsigned char>(value >> (8 * (i - 1))));
    }
    void text(std::string_view value) {
        word(value.size());
        work.visit(value.size());
        hash.update(value.data(), value.size());
    }
    void magnitude(const Z& positive) {
        if (positive == 0) {
            word(0);
            return;
        }
        const auto size = boost::multiprecision::msb(positive) / 8 + 1;
        word(size);
        const auto* limbs = positive.backend().limbs();
        constexpr unsigned bytes = sizeof(boost::multiprecision::limb_type);
        for (auto i = size; i > 0; --i) {
            const auto offset = i - 1;
            octet(static_cast<unsigned char>(limbs[offset / bytes] >> (8 * (offset % bytes))));
        }
    }
    void rational(const Q& x) {
        octet(x < 0 ? 1 : 0);
        magnitude(abs(numerator(x)));
        magnitude(denominator(x));
    }
    void point(const Point& p) {
        rational(p.s);
        rational(p.t);
    }
    void graph(const PgGraph& g) {
        text("uvlas.pg.graph.v1");
        word(1);
        rational(g.x0);
        rational(g.width);
        rational(g.sweep);
        word(g.height.size());
        for (const auto& [power, x] : g.height) {
            word(power.first);
            word(power.second);
            rational(x);
        }
        const auto side = 2 * g.n;
        word(g.n);
        word(std::uint64_t{side} * side);
        for (unsigned s = 0; s < side; ++s)
            for (unsigned t = 0; t < side; ++t) {
                word(s);
                word(t);
                word(s * side + t);
                word(s);
                word(s + 1);
                word(t);
                word(t + 1);
                word(side);
                word(4ULL * g.n);
            }
        word(0);
        rational(-1);
        word(1); // anchor cell, local abscissa, version
        word(1);
        word(0);
        word(1); // unit square
    }
};
} // namespace
void identity(Work& work) {
    auto& d = work.out;
    Stream stream{work, {}};
    stream.graph(d.graph);
    stream.text("uvlas.pg.partition.v1");
    stream.word(1);
    stream.word(1); // line and partition recipes
    stream.word(d.domain.size());
    for (const auto& v : d.domain)
        stream.point(v);
    const auto& m = d.mesh;
    stream.word(m.nodes.size());
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
        stream.point(m.nodes[i]);
        stream.rational(m.thickness[i]);
    }
    stream.word(m.triangles.size());
    for (const auto& tri : m.triangles)
        for (const auto id : tri)
            stream.word(id);
    stream.word(m.layers.size());
    for (const auto& l : m.layers) {
        stream.word(l.id);
        stream.rational(l.lower);
        stream.rational(l.upper);
    }
    stream.word(m.boundaries.size());
    for (const auto& x : m.boundaries) {
        stream.text(x.name);
        stream.point(x.start);
        stream.point(x.end);
    }
    stream.word(m.cuts.size());
    for (const auto& x : m.cuts) {
        stream.word(x.id);
        stream.word(x.version);
        stream.point(x.start);
        stream.point(x.end);
    }
    const auto digest = stream.hash.result();
    std::copy(digest.begin(), digest.end(), d.identity.begin());
}
} // namespace uvlas::structure::partition_detail
