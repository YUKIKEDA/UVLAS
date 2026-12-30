#include "numeric/owned_array.hpp"
#include "structure/pg_trace_detail.hpp"

#include <algorithm>
#include <utility>

namespace uvlas::structure::trace_detail {
namespace {
// P has degree at most 21. Cubing the Cartesian normal numerator
// contributes at most 9 more powers of the local material coordinate.
using Poly = numeric::Array<Q>;
using Triple = std::array<Poly, 3>;
void trim(Poly& v) {
    while (!v.empty() && v.back() == 0)
        v.pop_back();
}
void add(Poly& p, const Poly& x, const Q& w) {
    if (w == 0)
        return;
    if (p.size() < x.size())
        p.resize(x.size());
    for (std::size_t i = 0; i < x.size(); ++i)
        p[i] += x[i] * w;
    trim(p);
}
Poly multiply(const Poly& a, const Poly& b, Work& work) {
    if (a.empty() || b.empty())
        return {};
    work.charge(a.size() * b.size());
    Poly c(a.size() + b.size() - 1);
    for (std::size_t i = 0; i < a.size(); ++i)
        for (std::size_t j = 0; j < b.size(); ++j)
            c[i + j] += a[i] * b[j];
    trim(c);
    return c;
}
Poly mono(const Poly& u, const Poly& v, unsigned i, unsigned j, Work& work) {
    Poly x{1};
    for (unsigned k = 0; k < i; ++k)
        x = multiply(x, u, work);
    for (unsigned k = 0; k < j; ++k)
        x = multiply(x, v, work);
    return x;
}
Q at(const Poly& p) {
    return p.empty() ? Q(0) : p.front();
}
Q fraction(const PgTraceSegment& s, const Q& u) {
    return s.from + (s.to - s.from) * (u - s.begin) / (s.end - s.begin);
}
PgPoint point(const PgPartitionData& d, const PgTraceSegment& s, const Q& f) {
    const auto& e = d.edges[s.edge];
    const auto& a = d.vertices[e.first];
    const auto& b = d.vertices[e.second];
    return {a.s + f * (b.s - a.s), a.t + f * (b.t - a.t)};
}
bool direction(const PgTraceSegment& s, const PgAtomicEdge& edge) {
    return (s.to > s.from) == edge.left.has_value();
}
void validate(const PgTraceSide& side, Work& work) {
    const auto& d = side.partition.data();
    const auto chain = side.segments;
    if (chain.empty())
        throw Code::InvalidInput;
    for (std::size_t i = 0; i < chain.size(); ++i) {
        const auto& seg = chain[i];
        work.check(seg.begin);
        work.check(seg.end);
        work.check(seg.from);
        work.check(seg.to);
        if (seg.edge >= d.edges.size() || seg.begin >= seg.end || seg.from < 0 || seg.from > 1 ||
            seg.to < 0 || seg.to > 1 || seg.from == seg.to)
            throw Code::InvalidInput;
        const auto& e = d.edges[seg.edge];
        if (!e.domain || e.left.has_value() == e.right.has_value())
            throw Code::GeometryInvalid;
        if (i > 0) {
            const auto& last = chain[i - 1];
            if (last.end != seg.begin || point(d, last, last.to) != point(d, seg, seg.from) ||
                direction(last, d.edges[last.edge]) != direction(seg, e))
                throw Code::GeometryInvalid;
        }
        for (std::size_t j = 0; j < i; ++j) {
            work.charge();
            const auto& old = chain[j];
            if (old.edge == seg.edge &&
                std::max(std::min(old.from, old.to), std::min(seg.from, seg.to)) <
                    std::min(std::max(old.from, old.to), std::max(seg.from, seg.to)))
                throw Code::GeometryInvalid;
        }
    }
}
struct Restriction {
    PgDepth depth{};
    Triple middle, normal;
    Poly s, t;
    std::size_t piece{};
    bool forward{};
};
Restriction restrict_side(const PgTraceSide& side, const PgTraceSegment& seg,
                          const PgInterval& span, Work& work) {
    const auto& d = side.partition.data();
    const auto& edge = d.edges[seg.edge];
    const auto& g = d.graph;
    const auto& frame = side.frame;
    Restriction r;
    r.depth.edge = seg.edge;
    r.forward = direction(seg, edge);
    // The full-thickness case uses the same affine H on every layer.
    const auto face = std::ranges::find_if(d.lateral, [&](const PgLateralFace& f) {
        work.charge();
        return f.edge == seg.edge &&
               (!side.layer || d.mesh.layers.at(f.layer_index).id == *side.layer);
    });
    if (face == d.lateral.end())
        throw Code::InvalidInput;
    const auto& layer = d.mesh.layers[face->layer_index];
    r.piece = face->piece;
    const std::array<PgSample, 1> test{{{d.volumes.at(face->volume), {0, 0, 0}}}};
    const auto geometry = pg_samples(side.transform, side.frame, test,
                                     {work.cap.actions - work.actions, work.cap.integer_bits},
                                     work.cap.bytes - work.bytes, work.stop);
    if (!geometry)
        throw geometry.error();
    work.charge(geometry->visits);
    const std::array<Q, 2> fractions{fraction(seg, span.begin), fraction(seg, span.end)};
    for (unsigned i = 0; i < 2; ++i) {
        const Q u = edge.left ? fractions[i] : 1 - fractions[i];
        const Q h = (1 - u) * face->start_thickness + u * face->end_thickness;
        r.depth.lower[i] = h * (side.layer ? layer.lower : Q(-1)) / 2;
        r.depth.upper[i] = h * (side.layer ? layer.upper : Q(1)) / 2;
        work.check(r.depth.lower[i]);
        work.check(r.depth.upper[i]);
    }
    const auto a = point(d, seg, fractions[0]), b = point(d, seg, fractions[1]);
    r.s = {a.s, b.s - a.s};
    r.t = {a.t, b.t - a.t};
    Poly x{g.x0}, height, fs, ft;
    add(x, r.s, g.width);
    add(x, r.t, g.sweep);
    for (const auto& [k, v] : g.height) {
        const auto [i, j] = k;
        add(height, mono(r.s, r.t, i, j, work), v);
        if (i > 0)
            add(fs, mono(r.s, r.t, i - 1, j, work), v * i);
        if (j > 0)
            add(ft, mono(r.s, r.t, i, j - 1, work), v * j);
    }
    for (unsigned i = 0; i < 3; ++i) {
        const auto& q = frame.rotation[i];
        auto& o = r.middle[i];
        o = {frame.origin[i]};
        add(o, x, frame.length * q[0]);
        add(o, r.t, frame.length * q[1]);
        add(o, height, frame.length * q[2]);
        trim(o);
        auto& n = r.normal[i];
        n = {q[2]};
        add(n, fs, (g.sweep * q[1] - q[0]) / g.width);
        add(n, ft, -q[1]);
        trim(n);
    }
    const auto& piece = d.pieces[r.piece];
    for (auto& y : r.s)
        y *= 4 * g.n;
    for (auto& y : r.t)
        y *= 4 * g.n;
    r.s[0] -= 2 * piece.cell_s + 1;
    r.t[0] -= 2 * piece.cell_t + 1;
    return r;
}
std::pair<Poly, Poly> normals(const Restriction& a, const Restriction& b, Work& work) {
    if (a.forward == b.forward || a.middle != b.middle)
        throw Code::GeometryInvalid;
    Q dot = 0;
    unsigned axis = 3;
    for (unsigned i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3;
        if (multiply(a.normal[i], b.normal[j], work) != multiply(a.normal[j], b.normal[i], work))
            throw Code::GeometryInvalid;
        dot += at(a.normal[i]) * at(b.normal[i]);
        if (axis == 3 && !a.normal[i].empty())
            axis = i;
    }
    if (dot <= 0 || axis == 3)
        throw Code::GeometryInvalid;
    const auto cube = [&](const Poly& p) { return multiply(multiply(p, p, work), p, work); };
    return {cube(b.normal[axis]), cube(a.normal[axis])};
}
std::optional<PgInterval> overlap(const PgInterval& span, const PgDepth& l, const PgDepth& r) {
    Q begin = 0, end = 1;
    const auto positive = [&](const Q& a, const Q& b) {
        if (a <= 0 && b <= 0)
            return false;
        if (a <= 0)
            begin = std::max(begin, Q(-a / (b - a)));
        if (b <= 0)
            end = std::min(end, Q(a / (a - b)));
        return begin < end;
    };
    if (!positive(l.upper[0] - r.lower[0], l.upper[1] - r.lower[1]) ||
        !positive(r.upper[0] - l.lower[0], r.upper[1] - l.lower[1]))
        return {};
    const Q length = span.end - span.begin;
    return PgInterval{span.begin + length * begin, span.begin + length * end};
}
using Rows = std::array<std::array<PgMap, 31>, 3>;
void append(Rows& rows, const PgTraceSide& side, const Restriction& restriction, const Poly& factor,
            unsigned offset, int sign, Work& work) {
    const auto& b = side.transform.basis();
    const auto& p = side.partition.data().pieces[restriction.piece];
    const auto& l = side.frame.length;
    const std::array<Q, 3> scale{Q(sign), sign / l, sign / (2 * l * l)};
    // Restrict before changing basis. No temporary column over all volume cells
    // is needed, and a cancellation can interrupt the sparse row traversal.
    work.reserve<Triple>(b.basis.size());
    numeric::Array<Triple> local(b.basis.size());
    for (unsigned j = 0; j < b.basis.size(); ++j) {
        auto& terms = local[j];
        for (const auto& term : b.basis[j]) {
            work.charge();
            const auto& key = b.rows.at(term.column);
            if (key.s != p.cell_s || key.t != p.cell_t)
                continue;
            const auto power = key.power;
            const auto poly = mono(restriction.s, restriction.t, power.first, power.second, work);
            auto& field = terms.at(static_cast<unsigned>(key.field));
            if (poly.size() > field.size())
                work.reserve<Q>(poly.size() - field.size());
            add(field, poly, term.weight);
        }
        if (!terms[1].empty())
            work.reserve<Q>(terms[1].size() + factor.size() - 1);
        terms[1] = multiply(terms[1], factor, work);
    }
    const auto units = side.transform.units();
    const auto denominator = numeric::ExactInteger(1) << side.transform.bits();
    for (unsigned j = 0; j < local.size(); ++j) {
        Triple terms;
        for (unsigned k = 0; k <= j; ++k) {
            work.charge();
            const auto& unit = units[j * (j + 1) / 2 + k];
            if (unit == 0)
                continue;
            const Q weight(numeric::ExactInteger(unit), denominator);
            work.check(weight);
            for (unsigned f = 0; f < 3; ++f) {
                work.charge(local[k][f].size());
                add(terms[f], local[k][f], weight);
            }
        }
        for (unsigned f = 0; f < 3; ++f)
            for (unsigned i = 0; i < terms[f].size(); ++i) {
                if (terms[f][i] == 0)
                    continue;
                const Q v = terms[f][i] * scale[f];
                work.check(v);
                work.reserve<PgWeight>(1);
                rows[f].at(i).push_back({offset + j, v});
            }
    }
}
void save(PgTraceData& out, Rows& rows, Work& work) {
    for (unsigned f = 0; f < 3; ++f)
        for (unsigned i = 0; i < rows[f].size(); ++i) {
            auto& row = rows[f][i];
            if (row.empty())
                continue;
            if (out.original.size() >= work.cap.rows)
                throw Code::ResourceExceeded;
            const Q scale = row.front().weight;
            for (auto& w : row) {
                w.weight /= scale;
                work.check(w.weight);
            }
            std::size_t match = 0;
            for (; match < out.normalized.size(); ++match) {
                const auto& other = out.normalized[match].terms;
                work.charge();
                if (row.size() == other.size() &&
                    std::ranges::equal(row, other, [&](const PgWeight& x, const PgWeight& y) {
                        work.charge();
                        return x.column == y.column && x.weight == y.weight;
                    }))
                    break;
            }
            if (match == out.normalized.size()) {
                if (row.size() > work.cap.nonzeros - out.nonzeros)
                    throw Code::ResourceExceeded;
                out.nonzeros += row.size();
                work.reserve<PgSharedRow>(1);
                out.normalized.push_back({std::move(row), out.original.size()});
            }
            work.reserve<PgTraceRow>(1);
            out.original.push_back(
                {out.pieces.size() - 1, static_cast<PgField>(f), i, match, scale, {}});
        }
}
} // namespace
void assemble(PgTraceData& out, const PgTraceSide& left, const PgTraceSide* right, Work& work) {
    validate(left, work);
    if (right) {
        validate(*right, work);
        if (left.segments.front().begin != right->segments.front().begin ||
            left.segments.back().end != right->segments.back().end)
            throw Code::InvalidInput;
    }
    std::size_t j = 0;
    for (const auto& segment : left.segments) {
        Q start = segment.begin;
        while (start < segment.end) {
            work.reserve<PgTracePiece>(1);
            const Q end = right ? std::min(segment.end, right->segments[j].end) : segment.end;
            const PgInterval span{start, end};
            const auto a = restrict_side(left, segment, span, work);
            PgTracePiece piece{span, a.depth, std::nullopt, span};
            Rows rows;
            if (right) {
                const auto b = restrict_side(*right, right->segments[j], span, work);
                const auto [u, v] = normals(a, b, work);
                piece.right = b.depth;
                piece.overlap = overlap(span, a.depth, b.depth);
                if (piece.overlap) {
                    work.check(piece.overlap->begin);
                    work.check(piece.overlap->end);
                    append(rows, left, a, u, 0, 1, work);
                    append(rows, *right, b, v, out.left_columns, -1, work);
                }
                if (end == right->segments[j].end)
                    ++j;
            } else
                append(rows, left, a, {1}, 0, 1, work);
            out.pieces.push_back(std::move(piece));
            save(out, rows, work);
            start = end;
        }
    }
    if (out.original.empty())
        throw Code::GeometryInvalid;
}
} // namespace uvlas::structure::trace_detail
