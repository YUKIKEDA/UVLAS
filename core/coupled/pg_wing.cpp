#include "coupled/pg_wing.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <optional>
#include <set>
#include <utility>

namespace uvlas::coupled::transfer {
namespace {
using Q = Rational;
using numeric::Code;
using numeric::Failure;
using numeric::WordPair;
using namespace aero;
Q exact(WordPair pair) {
    return Q(pair.hi) + Q(pair.lo);
}
void admit(const Q& error, const Q& max, Q& peak) {
    if (error > max)
        throw Failure(Code::PrecisionUnresolved, "pg.wing.conversion");
    peak = std::max(peak, error);
}
WordPair rounded(const Q& x, Q& gap) {
    const auto hi = x.convert_to<double>();
    if (!std::isfinite(hi))
        throw Failure(Code::PrecisionUnresolved, "pg.wing.high");
    const Q rem = x - Q(hi);
    const auto lo = rem.convert_to<double>();
    if (!std::isfinite(lo))
        throw Failure(Code::PrecisionUnresolved, "pg.wing.low");
    gap = abs(rem - Q(lo));
    return {hi, lo};
}
WordPair pack(const Q& x, const Q& limit, Q& peak) {
    Q gap;
    const auto result = rounded(x, gap);
    admit(gap, limit, peak);
    return result;
}
Q scalar(const Scalar& x) {
    if (!isfinite(x))
        throw Failure(Code::Nonfinite, "pg.wing.chart");
    return x.convert_to<Q>();
}
using R = structure::PgRadical;
using Z = boost::multiprecision::cpp_int;
void axpy(R& y, const Q& w, const R& x) {
    y.a += x.a * w;
    y.b += x.b * w;
}
R product(const R& x, const R& y, const Q& g) {
    return {x.a * y.a + g * x.b * y.b, x.a * y.b + x.b * y.a};
}
// Preserve the shared radical until the complete row is contracted. In
// particular, cancellation of an irrational coefficient can be exact.
class Root {
    Q g, lo, hi;
    unsigned bits = 0;
    void refine() {
        if (bits >= 4096)
            throw Failure(Code::PrecisionUnresolved, "pg.wing.radical");
        bits = bits ? std::min(2U * bits, 4096U) : 192U;
        const Z scale = Z(1) << bits;
        const Z integer = (numerator(g) << (2 * bits)) / denominator(g);
        const Z r = sqrt(integer);
        lo = Q(r) / scale;
        hi = Q(r + 1) / scale;
    }

public:
    explicit Root(const Q& metric) : g(metric) {
        if (g <= 0)
            throw Failure(Code::GeometryInvalid, "pg.wing.metric");
        lo = Q(sqrt(numerator(g))) / sqrt(denominator(g));
        if (lo * lo == g)
            hi = lo;
        else
            refine();
    }
    WordPair convert(const R& x, const Q& limit, Q& peak, const std::optional<Q>& fixed = {}) {
        for (;;) {
            const Q mid = x.a + x.b * (lo + hi) / 2;
            const Q radius = abs(x.b) * (hi - lo) / 2;
            Q gap{};
            WordPair pair{};
            if (fixed)
                gap = abs(mid - *fixed);
            else
                pair = rounded(mid, gap);
            if (gap + radius <= limit) {
                admit(gap + radius, limit, peak);
                return pair;
            }
            if (radius == 0 || limit == 0 || (fixed && gap - radius > limit))
                throw Failure(Code::PrecisionUnresolved, "pg.wing.enclosure");
            refine();
        }
    }
};
} // namespace
numeric::Result<Prepared> prepare(Patch patch, Motion state, TopologyInput mesh, Widths width,
                                  ContactLimits limits, std::uint64_t actions,
                                  const std::stop_token& stop) noexcept try {
    auto tick = [&]() {
        if (stop.stop_requested())
            throw Failure(Code::Cancelled, "pg.wing.cancel");
        if (!actions)
            throw Failure(Code::ResourceExceeded, "pg.wing.actions");
        --actions;
    };
    tick();
    if (state.key != patch.key)
        throw Failure(Code::StaleGeneration, "pg.wing.key");
    const auto& rows = patch.rows;
    const auto n = rows.columns, count = patch.sites.size();
    if (!n || n > 933 || !count || state.q.size() != n || state.v.size() != n ||
        rows.geometry.size() != count || rows.shapes.size() / n != count ||
        rows.shapes.size() % n || width.metres < 0 || width.speed < 0 || width.tangent < 0 ||
        width.coefficient < 0)
        throw Failure(Code::InvalidInput, "pg.wing.shape");
    std::map<std::uint64_t, std::size_t> vertices, stations;
    for (std::size_t i = 0; i < count; ++i) {
        tick();
        const auto& site = patch.sites[i];
        if ((site.kind != Kind::Vertex && site.kind != Kind::Collocation) ||
            !(site.kind == Kind::Vertex ? vertices : stations).emplace(site.id, i).second)
            throw Failure(Code::InvalidInput, "pg.wing.site");
    }
    std::set<std::uint64_t> bound;
    for (const auto& face : mesh.faces) {
        tick();
        if (!std::holds_alternative<Bound>(face.role))
            continue;
        if (!stations.contains(face.id.value))
            throw Failure(Code::InvalidInput, "pg.wing.face");
        std::visit(
            [&](const auto& shape) {
                for (auto id : shape.vertices)
                    bound.insert(id.value);
            },
            face.shape);
    }
    if (bound.size() != vertices.size())
        throw Failure(Code::InvalidInput, "pg.wing.vertex_count");
    Prepared out{patch.key, {}, {}, {}, {}};
    auto& error = out.error;
    std::vector<Dof> dofs;
    std::vector<Derivative> terms;
    std::vector<numeric::Index> offsets{0};
    std::vector<Point> points;
    std::vector<Position> explicit_rate;
    for (std::size_t i = 0; i < n; ++i) {
        tick();
        for (unsigned k = 0; k < 3; ++k)
            dofs.push_back({{3 * i + k},
                            state.unit,
                            {state.key.basis},
                            state.key.generation,
                            pack(state.v[i][k], width.speed, error.speed)});
    }
    auto sample = [&](std::size_t p, Point* point) {
        const auto& site = patch.sites[p];
        const auto& geo = rows.geometry[p];
        Root root(geo.g);
        structure::PgVector x{}, v{}, c{}, s{};
        std::vector<WordPair> coefficients;
        for (std::size_t i = 0; i < n; ++i) {
            tick();
            const auto& a = rows.shapes[p * n + i];
            const auto& w = a.value;
            R dc{}, ds{};
            if (point)
                coefficients.push_back(root.convert(w, width.coefficient, error.coefficient));
            else
                for (unsigned j = 0; j < 3; ++j)
                    for (unsigned k = 0; k < 2; ++k) {
                        const auto d = product(a.gradient[j], geo.jacobian[j][k], geo.g);
                        axpy(dc, scalar(site.chord[k]), d);
                        axpy(ds, scalar(site.span[k]), d);
                    }
            for (unsigned j = 0; j < 3; ++j) {
                axpy(x[j], state.q[i][j], w);
                axpy(v[j], state.v[i][j], w);
                axpy(c[j], state.q[i][j], dc);
                axpy(s[j], state.q[i][j], ds);
            }
        }
        aero::detail::Station st{{site.id}, {}, {}, {}, {}};
        for (unsigned j = 0; j < 3; ++j) {
            st.location[j] = root.convert(x[j], width.metres, error.metres);
            if (point) {
                point->reference[j] = root.convert(geo.position[j], width.metres, error.metres);
                point->current[j] = st.location[j];
                Q speed = 0;
                for (std::size_t i = 0; i < n; ++i) {
                    tick();
                    const auto w = coefficients[i];
                    if (w.hi == 0 && w.lo == 0)
                        continue;
                    const auto& dof = dofs[3 * i + j];
                    terms.push_back({dof.id, w});
                    speed += exact(w) * exact(dof.velocity);
                }
                root.convert(v[j], width.speed, error.speed, speed);
                offsets.push_back(static_cast<numeric::Index>(terms.size()));
            } else {
                st.surface_velocity[j] = root.convert(v[j], width.speed, error.speed);
                st.chord_tangent[j] = root.convert(c[j], width.tangent, error.tangent);
                st.span_tangent[j] = root.convert(s[j], width.tangent, error.tangent);
            }
        }
        if (!point)
            out.stations.push_back(st);
    };
    for (auto point : mesh.points) {
        tick();
        if (point.alias_of)
            throw Failure(Code::Unsupported, "pg.wing.alias");
        if (bound.contains(point.id.value)) {
            auto found = vertices.find(point.id.value);
            if (found == vertices.end())
                throw Failure(Code::InvalidInput, "pg.wing.vertex");
            if (point.map.value != state.key.patch || point.map_version != state.key.generation)
                throw Failure(Code::StaleGeneration, "pg.wing.version");
            sample(found->second, &point);
            vertices.erase(found);
        } else
            offsets.insert(offsets.end(), 3, static_cast<numeric::Index>(terms.size()));
        points.push_back(point);
        explicit_rate.emplace_back();
    }
    for (const auto& face : mesh.faces)
        if (std::holds_alternative<Bound>(face.role)) {
            tick();
            auto it = stations.find(face.id.value);
            if (it == stations.end())
                throw Failure(Code::InvalidInput, "pg.wing.duplicate");
            sample(it->second, nullptr);
            stations.erase(it);
        }
    if (!stations.empty() || !vertices.empty())
        throw Failure(Code::InvalidInput, "pg.wing.unused");
    mesh.points = points;
    auto top = Topology::build(mesh, stop);
    if (!top)
        return std::unexpected(top.error());
    auto contact = Contact::check(*top, limits, stop);
    if (!contact)
        return std::unexpected(contact.error().failure);
    auto kin = Kinematics::check(*top, {dofs, offsets, terms, explicit_rate}, stop);
    if (!kin)
        return std::unexpected(kin.error());
    out.contact = *contact;
    out.kinematics = *kin;
    return out;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "pg.wing.storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "pg.wing.arithmetic"));
}
} // namespace uvlas::coupled::transfer
