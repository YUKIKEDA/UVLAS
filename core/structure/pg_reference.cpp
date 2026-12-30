#include "structure/pg_reference.hpp"

#include "structure/pg_transform.hpp"
#include "structure/pg_web.hpp"
#include "structure/pg_web_trim.hpp"

#include <algorithm>
#include <limits>
#include <new>

namespace uvlas::structure {
namespace {
using Q = Rational;
using R = PgRadical;
using V = PgVector;
using numeric::Code;
struct Work {
    PgReferenceLimits limits{};
    const std::stop_token& stop;
    std::uint64_t count{};
    void visit() {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (count >= limits.visits)
            throw Code::ResourceExceeded;
        ++count;
    }
    void inspect(const Q& x) {
        visit();
        if (boost::multiprecision::msb(denominator(x)) >= limits.integer_bits ||
            (x != 0 && boost::multiprecision::msb(abs(numerator(x))) >= limits.integer_bits))
            throw Code::ResourceExceeded;
    }
    void inspect(const R& x) {
        inspect(x.a);
        inspect(x.b);
    }
};
Q cross(const PgPoint& a, const PgPoint& b, const PgPoint& c) {
    return (b.s - a.s) * (c.t - a.t) - (b.t - a.t) * (c.s - a.s);
}
// A connected triangle interior is inside D if one interior point is
// inside and no edge of the simple polygon enters that open interior.
void contained(const std::vector<PgPoint>& domain, const std::array<PgPoint, 3>& v, Work& work) {
    const PgPoint p{(v[0].s + v[1].s + v[2].s) / 3, (v[0].t + v[1].t + v[2].t) / 3};
    std::int64_t winding = 0;
    for (std::size_t k = 0; k < domain.size(); ++k) {
        const auto& a = domain[k];
        const auto& b = domain[(k + 1) % domain.size()];
        work.inspect(a.s);
        work.inspect(a.t);
        Q lo = 0, hi = 1;
        for (unsigned i = 0; i < 3; ++i) {
            const auto& u = v[i];
            const auto& w = v[(i + 1) % 3];
            const Q start = cross(u, w, a), end = cross(u, w, b);
            if (start <= 0 && end <= 0) {
                hi = lo;
                break;
            }
            const Q slope = end - start;
            if (start <= 0 && -start > lo * slope)
                lo = -start / slope;
            if (end <= 0 && -start > hi * slope)
                hi = -start / slope;
        }
        if (lo < hi)
            throw Code::InvalidInput;
        if (a.t <= p.t && p.t < b.t && cross(a, b, p) > 0)
            ++winding;
        if (b.t <= p.t && p.t < a.t && cross(a, b, p) < 0)
            --winding;
    }
    if (winding == 0)
        throw Code::InvalidInput;
}
void validate(const PgFrame& f, Work& work) {
    work.inspect(f.length);
    if (f.length <= 0)
        throw Code::InvalidInput;
    const auto& q = f.rotation;
    for (unsigned i = 0; i < 3; ++i) {
        work.inspect(f.origin[i]);
        for (const auto& x : q[i])
            work.inspect(x);
    }
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j <= i; ++j) {
            Q dot = 0;
            for (unsigned k = 0; k < 3; ++k)
                dot += q[k][i] * q[k][j];
            if (dot != (i == j ? 1 : 0))
                throw Code::GeometryInvalid;
        }
    Q det = 0;
    for (unsigned i = 0; i < 3; ++i) {
        const unsigned j = (i + 1) % 3, k = (i + 2) % 3;
        det += q[0][i] * (q[1][j] * q[2][k] - q[1][k] * q[2][j]);
    }
    if (det <= 0)
        throw Code::GeometryInvalid;
}
void locate(const PgRankData& b, const PgVolumeTriangle& t, const PgVolumeLocation& p,
            PgReferencePoint& result, Work& work) {
    const unsigned side = 2 * b.graph.n;
    work.inspect(p.u);
    work.inspect(p.v);
    work.inspect(p.depth);
    work.inspect(t.lower);
    work.inspect(t.upper);
    if (t.cell_s >= side || t.cell_t >= side || b.area.at(t.cell_s * side + t.cell_t) <= 0 ||
        t.lower < -1 || t.upper > 1 || t.lower >= t.upper || p.u < 0 || p.v < 0 || p.u + p.v > 1 ||
        p.depth < 0 || p.depth > 1)
        throw Code::InvalidInput;
    const auto& v = t.vertices;
    const auto& h = t.thickness;
    const PgTriple weights{1 - p.u - p.v, p.u, p.v};
    for (unsigned i = 0; i < 3; ++i) {
        work.inspect(v[i].s);
        work.inspect(v[i].t);
        work.inspect(h[i]);
        if (h[i] <= 0 || v[i].s * side < t.cell_s || v[i].s * side > t.cell_s + 1 ||
            v[i].t * side < t.cell_t || v[i].t * side > t.cell_t + 1)
            throw Code::InvalidInput;
        result.chart.s += weights[i] * v[i].s;
        result.chart.t += weights[i] * v[i].t;
        result.thickness += weights[i] * h[i];
    }
    const Q det = cross(v[0], v[1], v[2]);
    if (det <= 0)
        throw Code::GeometryInvalid;
    contained(b.domain, v, work);
    result.zeta = t.lower + p.depth * (t.upper - t.lower);
    result.thickness_s =
        ((h[1] - h[0]) * (v[2].t - v[0].t) - (h[2] - h[0]) * (v[1].t - v[0].t)) / det;
    result.thickness_t =
        ((h[2] - h[0]) * (v[1].s - v[0].s) - (h[1] - h[0]) * (v[2].s - v[0].s)) / det;
    work.inspect(result.chart.s);
    work.inspect(result.chart.t);
    work.inspect(result.zeta);
    work.inspect(result.thickness);
    work.inspect(result.thickness_s);
    work.inspect(result.thickness_t);
}
Q power(const Q& x, unsigned n) {
    Q y = 1;
    for (unsigned i = 0; i < n; ++i)
        y *= x;
    return y;
}
struct Surface {
    Q f, fs, ft, fss, fst, ftt;
    Q ss, st, tt; // absolute Hessian bounds over the entire triangle
};
Surface surface(const PgGraph& graph, const PgPoint& p, const PgVolumeTriangle& t, Work& work) {
    Surface h;
    const Q smax = std::ranges::max(t.vertices, {}, &PgPoint::s).s;
    const Q tmax = std::ranges::max(t.vertices, {}, &PgPoint::t).t;
    for (const auto& [k, x] : graph.height) {
        work.inspect(x);
        const auto i = k.first, j = k.second;
        h.f += x * power(p.s, i) * power(p.t, j);
        if (i > 0)
            h.fs += i * x * power(p.s, i - 1) * power(p.t, j);
        if (j > 0)
            h.ft += j * x * power(p.s, i) * power(p.t, j - 1);
        if (i >= 2) {
            const Q c = i * (i - 1) * x;
            h.fss += c * power(p.s, i - 2) * power(p.t, j);
            h.ss += abs(c) * power(smax, i - 2) * power(tmax, j);
        }
        if (j >= 2) {
            const Q c = j * (j - 1) * x;
            h.ftt += c * power(p.s, i) * power(p.t, j - 2);
            h.tt += abs(c) * power(smax, i) * power(tmax, j - 2);
        }
        if (i * j != 0) {
            const Q c = i * j * x;
            h.fst += c * power(p.s, i - 1) * power(p.t, j - 1);
            h.st += abs(c) * power(smax, i - 1) * power(tmax, j - 1);
        }
    }
    return h;
}
Q lower_bound(const Surface& h, const PgGraph& graph, const PgVolumeTriangle& t, const Q& l) {
    const auto& w = graph.width;
    const Q a = abs(graph.sweep);
    const Q xx = h.ss / (w * w), xy = h.st / w + a * xx, yy = h.tt + 2 * a * h.st / w + a * a * xx;
    const auto [small, large] = std::ranges::minmax(t.thickness);
    const Q q = large * large * (xx * xx + 2 * xy * xy + yy * yy) / (4 * l * l);
    if (q >= 1)
        throw Code::PrecisionUnresolved;
    return l * l * w * small * (1 - q) * (1 - q) / 8;
}
R add(const R& x, const R& y) {
    return {x.a + y.a, x.b + y.b};
}
R scale(const R& x, const Q& a) {
    return {x.a * a, x.b * a};
}
struct Field {
    const Q& g;
    [[nodiscard]] R product(const R& x, const R& y) const {
        return {x.a * y.a + x.b * y.b * g, x.a * y.b + x.b * y.a};
    }
    [[nodiscard]] V cofactor(const V& a, const V& b) const {
        V v;
        for (unsigned i = 0; i < 3; ++i) {
            const auto j = (i + 1) % 3, k = (i + 2) % 3;
            v[i] = add(product(a[j], b[k]), scale(product(a[k], b[j]), -1));
        }
        return v;
    }
    [[nodiscard]] R positive_inverse(const R& x) const {
        const Q norm = x.a * x.a - x.b * x.b * g;
        if ((x.a <= 0 && x.b <= 0) || (x.a <= 0 && norm >= 0) || (x.b <= 0 && norm <= 0))
            throw Code::GeometryInvalid;
        if (norm == 0)
            return {1 / (2 * x.a), 0};
        return {x.a / norm, -x.b / norm};
    }
};
PgTriple geometry(const PgGraph& graph, const PgFrame& f, const Surface& h, PgReferencePoint& out) {
    const auto& w = graph.width;
    const auto& a = graph.sweep;
    const auto& l = f.length;
    const auto& p = out.chart;
    const PgTriple k{-h.fs / w, a * h.fs / w - h.ft, 1};
    const std::array<PgTriple, 2> dk{
        {{-h.fss / w, a * h.fss / w - h.fst, 0}, {-h.fst / w, a * h.fst / w - h.ftt, 0}}};
    PgTriple dg{};
    for (unsigned i = 0; i < 3; ++i) {
        out.g += k[i] * k[i];
        for (unsigned j = 0; j < 2; ++j)
            dg[j] += 2 * k[i] * dk[j][i];
    }
    const auto& g = out.g;
    const PgTriple middle{graph.x0 + w * p.s + a * p.t, p.t, h.f};
    const std::array<PgTriple, 2> derivative{{{w, 0, h.fs}, {a, 1, h.ft}}};
    const std::array<Q, 2> dh{out.thickness_s, out.thickness_t};
    const Q z = out.zeta / 2;
    for (unsigned i = 0; i < 3; ++i) {
        out.position[i].a = f.origin[i];
        for (unsigned j = 0; j < 3; ++j) {
            const auto& q = f.rotation[i][j];
            const Q normal = q * k[j] / g;
            out.normal[i].b += normal;
            out.position[i].a += l * q * middle[j];
            out.position[i].b += z * out.thickness * normal;
            out.jacobian[i][2].b += out.thickness * normal / 2;
            for (unsigned u = 0; u < 2; ++u) {
                const Q dn = q * dk[u][j] / g - normal * dg[u] / (2 * g);
                out.jacobian[i][u].a += l * q * derivative[u][j];
                out.jacobian[i][u].b += z * (dh[u] * normal + out.thickness * dn);
            }
        }
    }
    return dg;
}
struct Polynomial {
    Q value, ds, dt;
};
Polynomial evaluate(const PgRankData& b, const PgMap& column, PgField field,
                    const PgVolumeTriangle& t, const PgPoint& p, Work& work) {
    const PgRow first{field, t.cell_s, t.cell_t, {0, 0}};
    const auto begin = std::lower_bound(column.begin(), column.end(), first,
                                        [&](const PgWeight& term, const PgRow& key) {
                                            work.visit();
                                            return b.rows.at(term.column) < key;
                                        });
    const unsigned m = 4 * b.graph.n;
    const Q u = m * p.s - (2 * t.cell_s + 1), v = m * p.t - (2 * t.cell_t + 1);
    Polynomial out;
    for (auto it = begin; it != column.end(); ++it) {
        work.visit();
        const auto& row = b.rows.at(it->column);
        if (row.field != field || row.s != t.cell_s || row.t != t.cell_t)
            break;
        const auto [i, j] = row.power;
        const auto& x = it->weight;
        work.inspect(x);
        out.value += x * power(u, i) * power(v, j);
        if (i > 0)
            out.ds += m * i * x * power(u, i - 1) * power(v, j);
        if (j > 0)
            out.dt += m * j * x * power(u, i) * power(v, j - 1);
        work.inspect(out.value);
        work.inspect(out.ds);
        work.inspect(out.dt);
    }
    return out;
}
void basis(const PgRankData& b, const PgMap& column, const PgVolumeTriangle& t, const Q& length,
           const PgTriple& dg, PgReferencePoint& out, Work& work) {
    const auto r = evaluate(b, column, PgField::R, t, out.chart, work);
    const auto p = evaluate(b, column, PgField::P, t, out.chart, work);
    const auto c = evaluate(b, column, PgField::C, t, out.chart, work);
    const Q g2 = out.g * out.g, h = out.thickness * out.zeta / (2 * length);
    const Q d = p.value / g2; // coefficient of sqrt(g) in P / g^(3/2)
    out.value = {r.value + h * h * c.value / 2, h * d};
    const auto partial = [&](unsigned i, const Q& dr, const Q& dp, const Q& dc, const Q& thick) {
        const Q dh = out.zeta * thick / (2 * length);
        const Q dd = dp / g2 - 3 * d * dg[i] / (2 * out.g);
        return R{dr + h * h * dc / 2 + dh * h * c.value, h * dd + dh * d};
    };
    out.derivative[0] = partial(0, r.ds, p.ds, c.ds, out.thickness_s);
    out.derivative[1] = partial(1, r.dt, p.dt, c.dt, out.thickness_t);
    const Q dz = out.thickness / (2 * length);
    out.derivative[2] = {dz * h * c.value, dz * d};
}
using Inverse = std::array<V, 3>;
Inverse inverse_geometry(PgReferencePoint& out) {
    const Field field{out.g};
    const auto& j = out.jacobian;
    const auto column = [&](unsigned i) { return V{j[0][i], j[1][i], j[2][i]}; };
    const auto s = column(0), t = column(1), z = column(2);
    const std::array cofactors{field.cofactor(t, z), field.cofactor(z, s), field.cofactor(s, t)};
    for (unsigned i = 0; i < 3; ++i)
        out.determinant = add(out.determinant, field.product(s[i], cofactors[0][i]));
    const auto inverse = field.positive_inverse(out.determinant);
    auto result = cofactors;
    for (auto& row : result)
        for (auto& value : row)
            value = field.product(value, inverse);
    return result;
}
void physical(PgReferencePoint& out, const Inverse& inverse, Work& work) {
    const Field field{out.g};
    for (unsigned i = 0; i < 3; ++i) {
        R sum{};
        for (unsigned k = 0; k < 3; ++k)
            sum = add(sum, field.product(out.derivative[k], inverse[k][i]));
        out.gradient[i] = std::move(sum);
        work.inspect(out.gradient[i]);
        work.inspect(out.derivative[i]);
    }
}
struct Local {
    PgTriple dg;
    Inverse inverse;
};
Local prepare(const PgRankData& b, const PgFrame& frame, const PgVolumeTriangle& triangle,
              const PgVolumeLocation& point, PgReferencePoint& out, Work& work) {
    validate(frame, work);

    locate(b, triangle, point, out, work);
    const auto& graph = b.graph;
    work.inspect(graph.width);
    work.inspect(graph.sweep);
    work.inspect(graph.x0);
    const auto h = surface(graph, out.chart, triangle, work);
    const auto dg = geometry(graph, frame, h, out);
    work.inspect(out.g);
    const auto inverse = inverse_geometry(out);
    out.lower_bound = lower_bound(h, graph, triangle, frame.length);
    work.inspect(out.lower_bound);
    work.inspect(out.determinant);

    for (unsigned i = 0; i < 3; ++i) {
        work.inspect(out.position[i]);
        work.inspect(out.normal[i]);

        for (const auto& x : out.jacobian[i])
            work.inspect(x);
    }

    out.frame = frame;
    out.triangle = triangle;
    return {dg, inverse};
}
void evaluate_column(const PgRankData& b, std::size_t column, const Local& local,
                     PgReferencePoint& out, Work& work) {
    work.visit();
    basis(b, b.basis[column], out.triangle, out.frame.length, local.dg, out, work);
    work.inspect(out.value);
    physical(out, local.inverse, work);
}
void accumulate(R& sum, const R& term, const Q& weight, Work& work) {
    work.visit();
    sum.a += term.a * weight;
    sum.b += term.b * weight;
    work.inspect(sum);
}
void change_basis(std::span<PgShape> row, const PgTransform& transform, Work& work) {
    const auto t = transform.units();
    const auto denominator = boost::multiprecision::cpp_int(1) << transform.bits();
    // Traverse backwards so each product still reads the original prefix.
    for (std::size_t j = row.size(); j-- > 0;) {
        PgShape sum{};
        for (std::size_t i = 0; i <= j; ++i) {
            work.visit();
            const auto& unit = t[j * (j + 1) / 2 + i];
            if (unit == 0)
                continue;
            const Q weight(boost::multiprecision::cpp_int(unit), denominator);
            work.inspect(weight);
            accumulate(sum.value, row[i].value, weight, work);
            for (unsigned k = 0; k < 3; ++k)
                accumulate(sum.gradient[k], row[i].gradient[k], weight, work);
        }
        row[j] = std::move(sum);
    }
}
void storage(std::size_t count, std::size_t n, std::uint64_t bits, std::uint64_t bytes) {
    constexpr auto max = static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max());
    if (n == 0 || n > 933 || count > max / n || bits == 0 || bits > max - 63)
        throw Code::ResourceExceeded;
    // Two integers per rational, with room for limb rounding and growth.
    const std::uint64_t words = (bits + 63) / 64, values = 74 + 8 * n;
    const auto fixed = sizeof(PgGeometry) + n * sizeof(PgShape);
    const auto per = std::min(bytes, max) / count;
    if (per < fixed || words > (per - fixed) / (64 * values))
        throw Code::ResourceExceeded;
}
} // namespace

numeric::Result<PgReferencePoint>
pg_reference(const PgRank& rank, PgBasisIndex column, const PgFrame& frame,
             const PgVolumeTriangle& triangle, const PgVolumeLocation& point,
             PgReferenceLimits limits, const std::stop_token& stop) noexcept try {
    Work work{limits, stop};
    work.visit();
    const auto& b = rank.data();
    if (column.value >= b.basis.size())
        throw Code::InvalidInput;
    PgReferencePoint out{};
    const auto local = prepare(b, frame, triangle, point, out, work);
    evaluate_column(b, column.value, local, out, work);
    out.column = column;
    work.visit();
    out.visits = work.count;
    return out;
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "pg.reference"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "pg.reference"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "pg.reference"));
}
numeric::Result<PgSamples> pg_samples(const PgTransform& transform, const PgFrame& frame,
                                      std::span<const PgSample> points, PgReferenceLimits limits,
                                      std::uint64_t bytes, const std::stop_token& stop) noexcept
    try {
    const auto& b = transform.basis();
    const auto n = b.basis.size();
    PgSamples result{n, {}, {}, 0};
    if (points.empty())
        return result;
    Work work{limits, stop};
    work.visit();
    storage(points.size(), n, limits.integer_bits, bytes);
    if (points.size() > limits.visits / (n + 1))
        throw Code::ResourceExceeded;
    result.geometry.reserve(points.size());
    work.visit();
    result.shapes.reserve(n * points.size());
    for (const auto& p : points) {
        const auto begin = work.count;
        work.visit();
        PgReferencePoint out{};
        const auto local = prepare(b, frame, p.triangle, p.location, out, work);
        for (std::size_t j = 0; j < n; ++j) {
            evaluate_column(b, j, local, out, work);
            result.shapes.push_back({std::move(out.value), std::move(out.gradient)});
        }
        change_basis(std::span(result.shapes).last(n), transform, work);
        out.visits = work.count - begin;
        result.geometry.push_back(std::move(static_cast<PgGeometry&>(out)));
    }
    work.visit();
    result.visits = work.count;
    return result;
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "pg.samples"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "pg.samples"));
} catch (const std::length_error&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "pg.samples"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "pg.samples"));
}
numeric::Result<PgGeometry>
detail::pg_value_row(const PgRank& rank, const PgFrame& frame, const PgVolumeTriangle& triangle,
                     const PgVolumeLocation& point, std::span<PgRadical> values,
                     PgReferenceLimits limits, const std::stop_token& stop) noexcept try {
    Work work{limits, stop};
    work.visit();
    const auto& b = rank.data();
    if (values.size() != b.basis.size())
        throw Code::InvalidInput;
    PgReferencePoint out{};
    const auto local = prepare(b, frame, triangle, point, out, work);
    for (std::size_t i = 0; i < values.size(); ++i) {
        work.visit();
        basis(b, b.basis[i], triangle, frame.length, local.dg, out, work);
        work.inspect(out.value);
        values[i] = std::move(out.value);
    }
    out.visits = work.count;
    return std::move(static_cast<PgGeometry&>(out));
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "pg.value_row"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "pg.value_row"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "pg.value_row"));
}
namespace {
int sign(const R& x, const Q& g, Work& work) {
    work.inspect(x);
    if (x.a == 0 && x.b == 0)
        return 0;
    if (x.a >= 0 && x.b >= 0)
        return 1;
    if (x.a <= 0 && x.b <= 0)
        return -1;
    const Q norm = x.a * x.a - g * x.b * x.b;
    work.inspect(norm);
    if (norm == 0)
        return 0;
    return (norm > 0) == (x.a > 0) ? 1 : -1;
}
void restrict_edge(const PgRankData& rank, const PgWebSegment& line, PgWebPosition& out,
                   Work& work) {
    const auto& g = rank.graph;
    const auto& p = line.first;
    const auto& q = line.last;
    for (const auto* v : {&p.s, &p.t, &q.s, &q.t, &line.thickness})
        work.inspect(*v);
    if (line.thickness <= 0 || p == q)
        throw Code::InvalidInput;
    // This restriction handles a convex domain. Check the supporting
    // half-planes, including on reversed polygons, for the entire segment.
    int orientation = 0;
    for (std::size_t i = 0; i < rank.domain.size(); ++i) {
        const auto& a = rank.domain[i];
        const auto& b = rank.domain[(i + 1) % rank.domain.size()];
        const auto& c = rank.domain[(i + 2) % rank.domain.size()];
        const Q turn = cross(a, b, c);
        work.inspect(turn);
        if (turn == 0)
            continue;
        const int direction = turn > 0 ? 1 : -1;
        if (orientation && orientation != direction)
            throw Code::Unsupported;
        orientation = direction;
    }
    if (!orientation)
        throw Code::GeometryInvalid;
    for (std::size_t i = 0; i < rank.domain.size(); ++i) {
        const auto& a = rank.domain[i];
        const auto& b = rank.domain[(i + 1) % rank.domain.size()];
        for (const auto& x : {p, q}) {
            const Q side = orientation * cross(a, b, x);
            work.inspect(side);
            if (side < 0)
                throw Code::InvalidInput;
        }
    }
    for (const auto& [power, value] : g.height) {
        work.visit();
        if (power.first + power.second > 2 && value != 0)
            throw Code::Unsupported;
    }
    const auto& geo = out.underside;
    const auto& l = geo.frame.length;
    // For a quadratic graph the physical gradient is affine. Its
    // one-norm achieves a maximum at a vertex of the convex domain.
    // The nominal line projection differs from the midsurface point by
    // at most the sum of the two half thicknesses in either axis.
    Q bound = 0;
    for (const auto& vertex : rank.domain) {
        const auto jet = surface(g, vertex, geo.triangle, work);
        const Q gx = jet.fs / g.width;
        const Q slope = abs(gx) + abs(jet.ft - g.sweep * gx);
        work.inspect(slope);
        bound = std::max(bound, slope);
    }
    const auto [lo, hi] = std::ranges::minmax(geo.triangle.thickness);
    const Q rise = bound * (hi + line.thickness) / 2;
    out.minimum_depth = lo / (2 * (1 + bound * bound)) - rise;
    out.maximum_depth = hi / 2 + rise;
    work.inspect(out.minimum_depth);
    work.inspect(out.maximum_depth);
    const auto h = surface(g, p, geo.triangle, work);
    const Q s = q.s - p.s, t = q.t - p.t;
    out.origin = {l * (g.x0 + g.width * p.s + g.sweep * p.t), l * p.t};
    out.tangent = {l * (g.width * s + g.sweep * t), l * t};
    out.z = {l * h.f, l * (s * h.fs + t * h.ft),
             l * (s * s * h.fss + 2 * s * t * h.fst + t * t * h.ftt) / 2};
    for (const auto& x : out.origin)
        work.inspect(x);
    for (const auto& x : out.tangent)
        work.inspect(x);
    for (const auto& x : out.z)
        work.inspect(x);
}
void project(PgWebPosition& out, const Q& thickness, Work& work) {
    const auto& geo = out.underside;
    const auto& f = geo.frame;
    const Field field{geo.g};
    const auto& j = geo.jacobian;
    const auto area = field.cofactor({j[0][0], j[1][0], j[2][0]}, {j[0][1], j[1][1], j[2][1]});
    V local{};
    for (unsigned i = 0; i < 3; ++i) {
        const auto offset = add(geo.position[i], {-f.origin[i], 0});
        for (unsigned k = 0; k < 3; ++k)
            local[k] = add(local[k], scale(offset, f.rotation[i][k]));
        out.projected_jacobian = add(out.projected_jacobian, scale(area[i], f.rotation[i][2]));
        out.squared_area = add(out.squared_area, field.product(area[i], area[i]));
    }
    work.inspect(out.squared_area);
    if (sign(out.projected_jacobian, geo.g, work) <= 0)
        throw Code::GeometryInvalid;
    const auto& [dx, dy] = out.tangent;
    const Q d2 = dx * dx + dy * dy;
    work.inspect(d2);
    const R x = add(local[0], {-out.origin[0], 0});
    const R y = add(local[1], {-out.origin[1], 0});
    out.along = scale(add(scale(x, dx), scale(y, dy)), 1 / d2);
    out.across = scale(add(scale(y, dx), scale(x, -dy)), 1 / d2);
    work.inspect(out.across);
    const auto& [z0, z1, z2] = out.z;
    const auto z = add({z0, 0}, field.product(out.along, add({z1, 0}, scale(out.along, z2))));
    out.depth = add(z, scale(local[2], -1));
    work.inspect(out.depth);
    // Squaring the transverse distance avoids a second unrelated root.
    const auto margin =
        add({thickness * thickness, 0}, scale(field.product(out.across, out.across), -4 * d2));
    const auto side =
        std::min({sign(out.along, geo.g, work),
                  sign(add({1, 0}, scale(out.along, -1)), geo.g, work), sign(margin, geo.g, work)});
    out.location = side < 0    ? PgWebLocation::Outside
                   : side == 0 ? PgWebLocation::Boundary
                               : PgWebLocation::Interior;
}
} // namespace
numeric::Result<PgWebPosition>
pg_web_position(const PgRank& rank, const PgFrame& frame, const PgVolumeTriangle& triangle,
                const PgVolumeLocation& point, const PgWebSegment& segment,
                PgReferenceLimits limits, const std::stop_token& stop) noexcept try {
    Work work{limits, stop};
    work.visit();
    if (triangle.lower != -1 || point.depth != 0)
        throw Code::InvalidInput;
    PgReferencePoint geometry{};
    prepare(rank.data(), frame, triangle, point, geometry, work);
    PgWebPosition out{};
    out.underside = std::move(static_cast<PgGeometry&>(geometry));
    restrict_edge(rank.data(), segment, out, work);
    project(out, segment.thickness, work);
    work.visit();
    out.underside.visits = work.count;
    return out;
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "pg.web"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "pg.web"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "pg.web"));
}
numeric::Result<PgWebTrim>
pg_trim_web(const PgRank& rank, const PgFrame& frame, const PgVolumeTriangle& triangle,
            const PgVolumeLocation& point, std::span<const PgVerticalMember> members,
            const Rational& depth, std::optional<std::uint64_t> continuous,
            PgReferenceLimits limits, const std::stop_token& stop) noexcept try {
    Work work{limits, stop};
    work.inspect(depth);
    if (depth <= 0 || members.empty() || members.size() > 2 || members[0].id == 0 ||
        (members.size() == 2 && (members[1].id == 0 || members[0].id == members[1].id)) ||
        (continuous &&
         (members.size() != 2 || (*continuous != members[0].id && *continuous != members[1].id))))
        throw Code::InvalidInput;
    PgWebTrim result{};
    // Both projections use the same reference sample, including the
    // one-sided derivative of skin thickness. Never pair unrelated roots.
    for (std::size_t i = 0; i < members.size(); ++i) {
        const auto& m = members[i];
        const auto remaining = PgReferenceLimits{limits.visits - work.count, limits.integer_bits};
        auto face = pg_web_position(rank, frame, triangle, point, m.segment, remaining, stop);
        if (!face)
            return std::unexpected(face.error());
        work.count += face->underside.visits;
        auto& c = i == 0 ? result.first : result.second.emplace();
        c.id = m.id;
        c.location = face->location;
        if (i == 0) {
            result.underside = std::move(face->underside);
            result.projected_jacobian = std::move(face->projected_jacobian);
        }
    }
    for (unsigned i = 0; i < 3; ++i) {
        result.bottom[i] = add(result.underside.position[i], {-depth * frame.rotation[i][2], 0});
        work.inspect(result.bottom[i]);
    }
    const bool first = result.first.location != PgWebLocation::Outside;
    const bool second = result.second && result.second->location != PgWebLocation::Outside;
    if (first || second) {
        if (first && second && !continuous)
            throw Code::InvalidInput;
        const bool cut_first = first && second && *continuous != result.first.id;
        auto& owner = first && !cut_first ? result.first : *result.second;
        auto& moments = owner.moments.emplace();
        Q power = depth;
        for (unsigned i = 0; i < 3; ++i) {
            if (i > 0)
                power *= depth;
            work.inspect(power);
            moments[i] = scale(result.projected_jacobian, power / (i + 1));
            work.inspect(moments[i]);
        }
        if (first && second)
            result.shared_volume = moments[0];
    }
    work.visit();
    result.underside.visits = work.count;
    return result;
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "pg.web.trim"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "pg.web.trim"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "pg.web.trim"));
}
} // namespace uvlas::structure
