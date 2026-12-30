#include "aero/wake.hpp"

#include "aero/p1_meter.hpp"
#include "aero/p1_vector.hpp"

#include <algorithm>
#include <map>
#include <new>
#include <stdexcept>

namespace uvlas::aero::detail {
namespace {
using namespace p1vector;
using Ord = std::size_t;
using Count = std::uint64_t;

template <class T>
T take(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}

TransportVector save(const V& value, double width) {
    TransportVector result{};
    for (Ord k = 0; k < 3; ++k)
        result[k] = p1::enclose(value[k], Interval(1), P1Precision::TwoWord, width);
    return result;
}
V unpack(const TransportVector& v) {
    return {recover(v[0]), recover(v[1]), recover(v[2])};
}
bool within(const V& v, const GrowthLimits& limits, Stencil stencil) {
    for (unsigned k = 0; k < 3; ++k)
        if (scalar(limits.tolerance(stencil, k)).low < absolute(v[k]).high)
            return false;
    return true;
}

void same_model(const Topology& a, const Topology& b, std::stop_token stop) {
    constexpr auto stale = Code::StaleGeneration;
    require(std::ranges::equal(a.attached(), b.attached()) &&
                a.trailing().size() == b.trailing().size() &&
                a.facets().size() == b.facets().size(),
            stale);
    for (Ord i = 0; i < a.trailing().size(); ++i) {
        const auto& x = a.trailing()[i];
        const auto& y = b.trailing()[i];
        require(x.wake_source == y.wake_source && x.bound_face == y.bound_face &&
                    x.transfer == y.transfer && x.owners == y.owners,
                stale);
    }
    for (Ord i = 0; i < a.facets().size(); ++i) {
        p1::check(stop);
        const auto& x = a.facets()[i];
        const auto& y = b.facets()[i];
        require(x.id == y.id && x.face == y.face && x.child == y.child &&
                    x.vertices == y.vertices && x.geometry == y.geometry,
                stale);
    }
    std::map<PointId, const Point*> points;
    for (const auto& p : a.input().points)
        points.emplace(p.id, &p);
    require(points.size() == b.input().points.size(), stale);
    for (const auto& p : b.input().points) {
        p1::check(stop);
        auto found = points.find(p.id);
        require(found != points.end(), stale);
        const auto& old = *found->second;
        require(old.map == p.map && old.map_version == p.map_version && old.alias_of == p.alias_of,
                stale);
        for (Ord k = 0; k < 3; ++k)
            require(exact(p.reference[k]) == exact(old.reference[k]), stale);
    }
}

template <class T>
T next(T& maximum) {
    maximum.value = p1::checked_add(maximum.value, 1);
    return maximum;
}
// The bound provider already checked its own reference geometry. This
// combined contact check is instantaneous: a new material strip has no
// pre-birth reference sheet to pair with the undeformed bound reference.
struct Mesh {
    std::vector<Point> points;
    std::vector<Edge> edges;
    std::vector<Face> faces;
    std::map<std::pair<PointId, PointId>, std::pair<EdgeId, int>> orientations;
    PointId point{};
    EdgeId edge{};
    FaceId face{};
    FacetId facet{};
    explicit Mesh(const Topology& bound) {
        const auto raw = bound.input();
        points.assign(raw.points.begin(), raw.points.end());
        edges.assign(raw.edges.begin(), raw.edges.end());
        faces.assign(raw.faces.begin(), raw.faces.end());
        for (auto& p : points) {
            point = std::max(point, p.id);
            p.reference = p.current;
        }
        for (const auto& e : edges)
            edge = std::max(edge, e.id);
        for (const auto& f : faces)
            face = std::max(face, f.id);
        for (const auto& f : bound.facets())
            facet = std::max(facet, f.id);
        // Aliases may precede their canonical edge with the opposite orientation.
        for (Ord i = 0; i < edges.size(); ++i) {
            const auto& e = bound.edge_owners()[i];
            if (edges[i].id == e.id)
                require(
                    orientations.emplace(std::pair{e.first, e.last}, std::pair{e.id, e.local_sign})
                        .second);
        }
    }
    DirectedEdge connect(PointId a, PointId b) {
        const auto key = std::minmax(a, b);
        auto it = orientations.find(key);
        if (it == orientations.end()) {
            edges.push_back({next(edge), key.first, key.second});
            it = orientations.emplace(key, std::pair{edge, 1}).first;
        }
        return {it->second.first, (a < b ? 1 : -1) * it->second.second};
    }
    FaceId strip(EdgeId band, PointId a, PointId b, PointId c, PointId d) {
        Quad q{{next(facet), next(facet)},
               {a, b, c, d},
               {connect(a, b), connect(b, c), connect(c, d), connect(d, a)},
               connect(a, c)};
        faces.push_back({next(face), Wake{BandId{band.value}}, q});
        return face;
    }
};
} // namespace

numeric::Result<WakeGrowth::Owner> WakeGrowth::start(GrowthModel model, BoundFrame frame,
                                                     GrowthLimits limits,
                                                     std::stop_token stop) noexcept {
    return evaluate(nullptr, model, frame, {}, limits, stop);
}
numeric::Result<WakeGrowth::Owner>
WakeGrowth::start_prescribed(GrowthModel model, BoundFrame frame, PrescribedSheet sheet,
                             std::span<const MaterialPosition> positions, GrowthLimits limits,
                             std::stop_token stop) noexcept {
    return evaluate(nullptr, model, frame, positions, limits, stop, sheet);
}
numeric::Result<WakeGrowth::Owner>
WakeGrowth::start_free(GrowthModel model, BoundFrame frame, std::uint64_t intervals,
                       std::span<const MaterialPosition> positions, GrowthLimits limits,
                       std::stop_token stop) noexcept {
    if (!intervals)
        return std::unexpected(numeric::Failure(Code::InvalidInput, "wake.free.intervals"));
    return evaluate(nullptr, model, frame, positions, limits, stop, {}, {}, intervals);
}
numeric::Result<WakeGrowth::Owner>
WakeGrowth::steady_free(GrowthModel model, BoundFrame frame, FixedAge window,
                        std::span<const MaterialPosition> positions, GrowthLimits limits,
                        std::stop_token stop) noexcept {
    if (!window.intervals)
        return std::unexpected(numeric::Failure(Code::InvalidInput, "wake.steady.intervals"));
    return evaluate(nullptr, model, frame, positions, limits, stop, {}, {}, window.intervals, true);
}
numeric::Result<WakeGrowth::Owner>
WakeGrowth::trial(BoundFrame frame, std::span<const MaterialPosition> positions,
                  GrowthLimits limits, std::stop_token stop,
                  std::optional<FixedAge> window) const noexcept {
    if (shifted_ || (steady_ && !window))
        return std::unexpected(numeric::Failure(Code::InvalidInput, "wake.shifted_parent"));
    const Prior prior{epoch_, bound_, front_, rows_, bands_, gamma_, converged_};
    return evaluate(&prior, model_, frame, positions, limits, stop, sheet_, window,
                    free_intervals_);
}
numeric::Result<WakeGrowth::Owner>
WakeGrowth::evaluate(const Prior* parent, GrowthModel model, BoundFrame frame,
                     std::span<const MaterialPosition> positions, GrowthLimits limits,
                     std::stop_token stop, std::optional<PrescribedSheet> sheet,
                     std::optional<FixedAge> window, std::uint64_t free_intervals,
                     bool steady) noexcept try {
    p1::check(stop);
    require(frame.bound && scalar(model.step).low.m > 0 && scalar(model.radius).low.m > 0 &&
            (model.transport == Transport::Free || model.transport == Transport::Prescribed));
    require(frame.model.value == model.id.value && frame.input_revision == model.input_revision &&
                frame.epoch.value == (parent ? p1::checked_add(parent->epoch_.value, 1) : 0),
            Code::StaleGeneration);
    for (double x : {limits.velocity_width, limits.birth_width, limits.history_width,
                     limits.birth_tolerance, limits.history_tolerance})
        require(std::isfinite(x) && x >= 0);
    if (limits.transport)
        for (const auto* axis : {&limits.transport->trapezoid, &limits.transport->bdf2})
            for (double x : *axis)
                require(std::isfinite(x) && x >= 0);
    const auto& top = frame.bound->topology();
    const auto raw = top.input();
    const auto n = top.attached().size(), m = top.trailing().size();
    require(m && raw.faces.size() == frame.strengths.size());
    if (parent) {
        require(parent->converged_, Code::NonlinearUnconverged);
        same_model(parent->bound_->topology(), top, stop);
    }
    if (sheet)
        require(model.transport == Transport::Prescribed && sheet->intervals > 0);
    if (free_intervals)
        require(!sheet && model.transport == Transport::Free);
    const auto inherited = sheet ? sheet->intervals : free_intervals;
    const auto released = p1::checked_add(frame.epoch.value, inherited);
    if (window)
        require(parent && window->intervals && window->intervals == released - 1);
    // Keep real release IDs but remove the oldest strip before induction.
    const Count first = window ? 1 : 0;
    const Count intervals = released - first;
    const Count count = p1::checked_product(n, intervals);
    require(count <= limits.material_points, Code::ResourceExceeded);
    require(count == positions.size());
    const Count strips = p1::checked_product(m, intervals);
    const auto wind = vector(frame.wind);
    std::shared_ptr<WakeGrowth> state(new WakeGrowth);
    auto& out = *state;
    out.model_ = model;
    out.wind_ = frame.wind;
    out.bound_ = frame.bound;
    out.gamma_.assign(frame.strengths.begin(), frame.strengths.end());
    if (parent)
        out.prior_ = parent->gamma_;
    out.epoch_ = frame.epoch;
    out.shifted_ = window.has_value();
    out.material_epoch_ = {released};
    out.sheet_ = sheet;
    out.free_intervals_ = free_intervals;
    if (model.transport == Transport::Free) {
        out.usage_.reservation = take(plan_p1(top.facets().size(), p1::checked_product(2, strips),
                                              p1::checked_add(n, count)));
        p1::admit(out.usage_.reservation, limits.scatter.local.budget);
    }
    std::map<FaceId, WordPair> gamma;
    for (const auto& f : frame.strengths) {
        (void)scalar(f.gamma);
        require(gamma.emplace(f.face, f.gamma).second);
    }
    std::map<FaceId, SignedStrength> bound;
    auto column = [&](WordPair value) {
        StrengthId id{out.strengths_.size()};
        out.strengths_.push_back({id, {value, {}}, {}});
        return SignedStrength{id, 1};
    };
    for (const auto& face : raw.faces) {
        require(std::holds_alternative<Bound>(face.role));
        const auto c = column(gamma.at(face.id));
        bound.emplace(face.id, c);
        out.traces_.push_back({face.id, BoundColumn{c}});
    }
    Mesh mesh(top);
    std::map<PointId, const Point*> points;
    for (const auto& p : raw.points)
        points.emplace(p.id, &p);
    for (auto a : top.attached())
        out.front_.push_back({a, points.at(a.point)->current, {}});
    std::map<Material, Position> proposed;
    for (const auto& p : positions) {
        p1::check(stop);
        require(proposed.emplace(p.id, p.position).second);
    }
    std::vector<SignedStrength> columns;
    if (parent) {
        out.birth_velocities_.reserve(n);
        if (free_intervals && !parent->epoch_.value)
            out.initial_velocities_.reserve(count - n);

        const auto kept = std::span(parent->bands_).subspan(first * m);
        out.bands_.assign(kept.begin(), kept.end());
    } else if (inherited) {
        out.bands_.reserve(p1::checked_add(strips, m));
        for (Count i = 0; i < released; ++i) {
            p1::check(stop);
            for (const auto& edge : top.trailing()) {
                auto mu = gamma.at(edge.bound_face);
                if (edge.transfer < 0)
                    mu = {-mu.hi, -mu.lo};
                out.bands_.push_back({edge.wake_source.id, {i}, mu, {}});
            }
        }
    }
    if (released) {
        require(out.bands_.size() == strips, Code::StaleGeneration);
        for (auto& old : out.bands_) {
            old.column = column(old.mu);
            columns.push_back(old.column);
        }
        for (Ord i = 0; i < count; ++i) {
            p1::check(stop);
            const auto id = take(top.release(static_cast<numeric::Index>(i % n), {first + i / n}));
            const auto x = proposed.at(id);
            const auto& p = *points.at(id.point);
            mesh.points.push_back({next(mesh.point), p.map, p.map_version, x, x});
            if (!parent) {
                // Initial positions are the base of the first interval.
                // No backward sample is available for these particles.
                out.rows_.push_back({id, mesh.point, x, x, std::nullopt, {}, Stencil::Initial, {}});
                continue;
            }
            const auto source = first * n + i;
            const bool birth = source >= parent->rows_.size();
            const bool restart = !birth && inherited && !parent->epoch_.value;
            if (!birth)
                require(id == parent->rows_[source].id, Code::StaleGeneration);
            if (restart && free_intervals)
                out.initial_velocities_.push_back(parent->rows_[source].velocity);
            const Position& old =
                birth ? parent->front_[i % n].position : parent->rows_[source].position;
            out.rows_.push_back(
                {id,
                 mesh.point,
                 x,
                 old,
                 birth || restart ? std::nullopt : std::optional{parent->rows_[source].parent},
                 {},
                 birth     ? Stencil::Birth
                 : restart ? Stencil::Trapezoid
                           : Stencil::Bdf2,
                 {}});
        }
    }
    for (const auto& t : top.trailing()) {
        auto c = bound.at(t.bound_face);
        c.sign = t.transfer;
        columns.push_back(c);
        auto mu = gamma.at(t.bound_face);
        if (t.transfer < 0)
            mu = {-mu.hi, -mu.lo};
        out.bands_.push_back({t.wake_source.id, {released}, mu, c});
    }
    // Each front references the NEW bound column. Adjacent strips share
    // the same signed trace, independent of neighbouring spanwise bands.
    for (Ord row = 0; row < intervals; ++row) {
        auto vertex = [&](Ord k, numeric::Index index) {
            const auto j = static_cast<Ord>(index);
            return k == intervals ? out.front_[j].id.point : out.rows_[k * n + j].vertex;
        };
        for (Ord j = 0; j < m; ++j) {
            p1::check(stop);
            const auto& t = top.trailing()[j];
            const auto [a, b] = t.owners;
            const auto f = mesh.strip(t.wake_source.id, vertex(row + 1, a), vertex(row + 1, b),
                                      vertex(row, b), vertex(row, a));
            out.traces_.push_back(
                {f, WakeColumns{columns[(row + 1) * m + j], columns[row * m + j]}});
        }
    }
    out.geometry_ = frame.bound;
    if (released) {
        auto all = take(Topology::build({mesh.points, mesh.edges, mesh.faces, raw.trailing}, stop));
        auto checked = Contact::check(std::move(all), limits.geometry, stop);
        if (!checked)
            throw checked.error().failure;
        out.geometry_ = *checked;
    }
    std::vector<Motion> motions;
    for (const auto& p : mesh.points)
        if (!p.alias_of)
            motions.push_back({p.id, {}});
    auto velocity = [&](PointId id) {
        p1::check(stop);
        auto v = sheet ? vector(sheet->velocity) : wind;
        if (model.transport == Transport::Free) {
            ScatterInput query{out.geometry_,    {id.value},
                               SourceVertex{id}, model.radius,
                               out.traces_,      out.strengths_,
                               motions,          {},
                               FixedRadius{},    {}};
            const auto u = take(scatter_p1(query, limits.scatter, stop));
            p1::combine(out.usage_, u.usage);
            for (Ord k = 0; k < 3; ++k)
                v[k] = v[k] + recover(u.velocity[k].real);
        }
        return save(v, limits.velocity_width);
    };
    for (auto& p : out.front_)
        p.velocity = velocity(p.id.point);
    if (parent) {
        // On replay regenerate both ends of the constant prescribed
        // velocity so the byte verifier also checks the saved TE speed.
        for (Ord i = 0; i < n; ++i)
            out.birth_velocities_.push_back(sheet ? out.front_[i].velocity
                                                  : parent->front_[i].velocity);
    }
    if (steady) {
        // No physical time integration took place. At age r the same particle
        // was at age r-1 one step ago, and age r-2 two steps ago. The birth
        // row uses the actual fluid velocity at the prior TE.
        out.steady_ = true;
        out.epoch_ = out.material_epoch_;
        out.free_intervals_ = 0;
        out.prior_ = out.gamma_;
        out.birth_velocities_.reserve(n);
        for (const auto& node : out.front_)
            out.birth_velocities_.push_back(node.velocity);
        for (Ord i = 0; i < count; ++i) {
            p1::check(stop);
            auto& row = out.rows_[i];
            const auto& te = out.front_[i % n].position;
            if (i >= count - n) {
                row.parent = te;
                row.stencil = Stencil::Birth;
            } else {
                row.parent = out.rows_[i + n].position;
                row.previous = i + n >= count - n ? te : out.rows_[i + 2 * n].position;
                row.stencil = Stencil::Bdf2;
            }
        }
    }
    const auto h = scalar(model.step);
    for (Ord i = 0; i < out.rows_.size(); ++i) {
        auto& row = out.rows_[i];
        row.velocity = velocity(row.vertex);
        if (row.stencil == Stencil::Initial)
            continue;
        const auto v = unpack(row.velocity);
        const auto increment = vector(row.position) - vector(row.parent);
        if (row.previous) {
            const auto prior = vector(row.parent) - vector(*row.previous);
            const auto r =
                (increment * Interval(3) - prior) * (Interval(1) / (Interval(2) * h)) - v;
            row.residual = save(r, limits.history_width);
            out.converged_ &= within(r, limits, row.stencil);
        } else {
            const auto prior = row.stencil == Stencil::Trapezoid
                                   ? (sheet ? v : unpack(out.initial_velocities_.at(i)))
                                   : unpack(out.birth_velocities_[i % n]);
            const auto r = increment - (v + prior) * (h / Interval(2));
            row.residual = save(r, limits.birth_width);
            out.converged_ &= within(r, limits, row.stencil);
        }
    }
    p1::check(stop);
    return Owner(std::move(state));
} catch (const numeric::Failure& failure) {
    return std::unexpected(failure);
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "wake.growth"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "wake.growth.storage"));
} catch (const std::length_error&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "wake.growth.size"));
} catch (const std::out_of_range&) {
    return std::unexpected(numeric::Failure(Code::InvalidInput, "wake.growth.owner"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "wake.growth.arithmetic"));
}
} // namespace uvlas::aero::detail
