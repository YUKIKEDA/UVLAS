#include "aero/scatter.hpp"

#include "aero/p1_interval.hpp"
#include "aero/p1_meter.hpp"
#include "aero/query.hpp"
#include "aero/scatter_replay.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <new>
#include <stdexcept>

namespace uvlas::aero::detail {
namespace {
using namespace p1;
using numeric::Code;
using Triple = std::array<Interval, 3>;
struct Complex {
    Interval real, imag;
};
void require(bool valid) {
    if (!valid)
        throw Code::InvalidInput;
}
Interval scalar(numeric::WordPair w) {
    if (!std::isfinite(w.hi) || !std::isfinite(w.lo))
        throw Code::Nonfinite;
    return from_grid(exact(w), -2148);
}
Complex words(ComplexWords w) {
    return {scalar(w.real), scalar(w.imag)};
}
Triple vector(const Position& p) {
    return {scalar(p[0]), scalar(p[1]), scalar(p[2])};
}
Complex operator+(const Complex& a, const Complex& b) {
    return {a.real + b.real, a.imag + b.imag};
}
Complex operator*(const Complex& a, const Interval& b) {
    return {a.real * b, a.imag * b};
}
Interval inner(const Complex& a, const Complex& b) {
    return a.real * b.real + a.imag * b.imag;
}
struct Column {
    Complex value, direction, gradient;
};
struct Vertex {
    Triple direction, gradient;
};
struct State {
    std::map<PointId, Vertex> vertices;
    std::map<StrengthId, Column> columns;
    Vertex query;
    Interval radius_direction, radius_gradient;
    std::array<Complex, 3> dual, value, jvp;
    bool forward_real{};
};
void initialize(State& s, const ScatterInput& input, ScatterAccuracy accuracy,
                std::stop_token stop) {
    require(input.snapshot != nullptr);
    for (double w :
         {accuracy.local.basis_width, accuracy.local.derivative_width, accuracy.velocity,
          accuracy.jvp, accuracy.point_dual, accuracy.strength_dual, accuracy.radius_dual})
        require(std::isfinite(w) && w >= 0);
    if (accuracy.local.precision != P1Precision::Binary64 &&
        accuracy.local.precision != P1Precision::TwoWord)
        throw Code::PrecisionUnsupported;
    require(scalar(input.radius).low.m >= 0);
    for (std::size_t j = 0; j < 3; ++j)
        s.dual[j] = words(input.dual[j]);
    if (const auto* direction = std::get_if<numeric::WordPair>(&input.radius_direction))
        s.radius_direction = scalar(*direction);
    require(input.free_direction.has_value() == std::holds_alternative<FreePoint>(input.source));
    if (input.free_direction)
        s.query.direction = vector(*input.free_direction);
    const auto& top = input.snapshot->topology();
    for (const auto& motion : input.motions) {
        check(stop);
        require(s.vertices.emplace(motion.point, Vertex{vector(motion.direction), {}}).second);
    }
    const auto points = top.input().points;
    std::size_t count = 0;
    for (std::size_t i = 0; i < points.size(); ++i) {
        check(stop);
        if (points[i].id == top.point_owners()[i]) {
            require(s.vertices.contains(points[i].id));
            ++count;
        }
    }
    require(count == input.motions.size());
    for (const auto& strength : input.strengths) {
        check(stop);
        require(
            s.columns
                .emplace(strength.id, Column{words(strength.value), words(strength.direction), {}})
                .second);
    }
    auto zero = [](const Interval& v) { return v.low.m == 0 && v.high.m == 0; };
    s.forward_real = std::ranges::all_of(
                         s.dual, [&](const Complex& v) { return zero(v.real) && zero(v.imag); }) &&
                     std::ranges::all_of(s.columns, [&](const auto& item) {
                         return zero(item.second.value.imag) && zero(item.second.direction.imag);
                     });
    if (top.facets().empty()) {
        require(input.free_direction.has_value());
        (void)vector(std::get<FreePoint>(input.source).coordinates);
    }
}
using Trace = std::array<SignedStrength, 3>;
Trace expand(const Facet& facet, const FaceTrace& face) {
    if (const auto* bound = std::get_if<BoundColumn>(&face.columns)) {
        require(std::holds_alternative<Bound>(facet.role));
        return {bound->column, bound->column, bound->column};
    }
    require(std::holds_alternative<Wake>(facet.role));
    if (const auto* constant = std::get_if<ConstantWakeColumn>(&face.columns)) {
        require(facet.child != Child::Single);
        return {constant->column, constant->column, constant->column};
    }
    if (facet.child == Child::Single) {
        const auto* t = std::get_if<Trace>(&face.columns);
        require(t != nullptr);
        return *t;
    }
    const auto* t = std::get_if<WakeColumns>(&face.columns);
    require(t != nullptr);
    // (0,2,1) and (0,3,2) applied to (L,L,R,R).
    return {t->left, t->right, facet.child == Child::First ? t->left : t->right};
}
struct Piece {
    Trace trace;
    Exclusions exclude{}, midpoint{};
    bool constant{};
    std::array<std::vector<SignedStrength>, 3> edge_columns;
};
struct Key {
    EdgeId edge;
    SignedStrength first, last;
    int orientation;
    auto operator<=>(const Key&) const = default;
};
struct Occurrence {
    std::size_t facet, edge;
};
P1Query query(const ScatterInput& input, FacetId target) {
    return {input.snapshot, input.id, input.source, target, input.radius};
}
std::vector<Piece> plan(const ScatterInput& input, const State& state, std::stop_token stop) {
    const auto& top = input.snapshot->topology();
    require(input.faces.size() == top.input().faces.size());
    std::map<FaceId, const FaceTrace*> faces;
    for (const auto& face : input.faces) {
        check(stop);
        require(faces.emplace(face.face, &face).second);
    }
    const auto facets = top.facets();
    std::vector<Piece> pieces(facets.size());
    std::map<Key, std::vector<Occurrence>> unmatched;
    bool excluded = false;
    if (input.load_midpoint) {
        const auto* p = std::get_if<SourceEdge>(&input.source);
        require(p && p->id == *input.load_midpoint && exact(p->t) == decode(.5));
        for (const auto& te : top.trailing())
            require(te.wake_source.id != p->id);
    }
    for (std::size_t i = 0; i < facets.size(); ++i) {
        check(stop);
        const auto& f = facets[i];
        const auto it = faces.find(f.face);
        require(it != faces.end());
        const auto& columns = it->second->columns;
        pieces[i].constant = std::holds_alternative<BoundColumn>(columns) ||
                             std::holds_alternative<ConstantWakeColumn>(columns);
        const auto& trace = pieces[i].trace = expand(f, *it->second);
        for (const auto& c : trace)
            require((c.sign == 1 || c.sign == -1) && state.columns.contains(c.id));
        // Far rules integrate the entire triangle; a neighboring analytic
        // line must remain intact when there is no explicit opposite line.
        if (!pieces[i].constant && classify(resolve(query(input, f.id), stop)) == P1Branch::Gauss12)
            continue;
        for (std::size_t j = 0; j < 3; ++j) {
            const auto [edge, sign] = f.geometry[j];
            if (input.load_midpoint == edge && std::holds_alternative<Bound>(f.role)) {
                // A quad diagonal is not a physical load edge.
                require(
                    !((f.child == Child::First && j == 0) || (f.child == Child::Second && j == 2)));
                pieces[i].midpoint[j] = true;
                excluded = true;
                continue;
            }
            Key key{edge, trace[j], trace[(j + 1) % 3], sign};
            if (sign < 0)
                std::swap(key.first, key.last);
            auto opposite = key;
            opposite.orientation = -sign;
            auto found = unmatched.find(opposite);
            if (found == unmatched.end()) {
                unmatched[key].push_back({i, j});
            } else {
                auto& list = found->second;
                const auto mate = list.back();
                list.pop_back();
                if (list.empty())
                    unmatched.erase(found);
                pieces[mate.facet].exclude[mate.edge] = true;
                pieces[i].exclude[j] = true;
            }
        }
    }
    require(!input.load_midpoint || excluded);
    // Distinct columns on a common straight edge share its unit kernel.
    // Scatter every surviving strength in the orientation of its first
    // occurrence. Both endpoints are canonical material variables.
    std::map<EdgeId, Occurrence> owners;
    for (std::size_t i = 0; i < facets.size(); ++i) {
        check(stop);
        const auto& piece = pieces[i];
        if (!piece.constant)
            continue;
        for (std::size_t j = 0; j < 3; ++j) {
            if (piece.midpoint[j] || piece.exclude[j])
                continue;
            const auto [edge, sign] = facets[i].geometry[j];
            const auto owner = owners.try_emplace(edge, Occurrence{i, j}).first->second;
            auto column = piece.trace[j];
            column.sign *= sign * facets[owner.facet].geometry[owner.edge].sign;
            pieces[owner.facet].edge_columns[owner.edge].push_back(column);
        }
    }
    return pieces;
}
void connect_query(State& state, const MaterialMap& map, bool transpose) {
    for (std::size_t i = 0; i < map.count; ++i) {
        const auto& term = map.terms[i];
        auto& v = state.vertices.at(term.point);
        const auto beta = from_grid(term.weight, -1074);
        for (std::size_t a = 0; a < 3; ++a) {
            if (transpose)
                v.gradient[a] = v.gradient[a] + beta * state.query.gradient[a];
            else
                state.query.direction[a] = state.query.direction[a] + beta * v.direction[a];
        }
    }
}
void accumulate(State& state, const Facet& facet, SignedStrength trace, std::size_t k,
                const P1Result& local) {
    std::array<Vertex*, 4> variables{&state.query, &state.vertices.at(facet.vertices[0]),
                                     &state.vertices.at(facet.vertices[1]),
                                     &state.vertices.at(facet.vertices[2])};
    auto& column = state.columns.at(trace.id);
    // With real strengths and a zero dual, all imaginary components and
    // adjoint contributions vanish. Keep every conversion, the signed
    // products and their accumulation order unchanged.
    if (state.forward_real) {
        const auto mu = trace.sign > 0 ? column.value.real : -column.value.real;
        for (std::size_t a = 0; a < 3; ++a) {
            const auto b = from_enclosure(local.basis[k][a]);
            state.value[a].real = state.value[a].real + mu * b;
            const auto& row = local.jacobian[k][a];
            auto db = multiply_enclosure(row[12], state.radius_direction);
            for (std::size_t j = 0; j < 12; ++j)
                db = db + multiply_enclosure(row[j], variables[j / 3]->direction[j % 3]);
            state.jvp[a].real =
                state.jvp[a].real + column.direction.real * (trace.sign > 0 ? b : -b) + mu * db;
        }
        return;
    }
    const Interval sign(trace.sign);
    const auto mu = column.value * sign;
    for (std::size_t a = 0; a < 3; ++a) {
        const auto b = from_enclosure(local.basis[k][a]);
        const auto& dual = state.dual[a];
        state.value[a] = state.value[a] + mu * b;
        const auto signed_basis = b * sign;
        column.gradient = column.gradient + dual * signed_basis;
        const auto geometry_dual = inner(dual, mu);
        const auto& row = local.jacobian[k][a];
        const auto dr = from_enclosure(row[12]);
        auto db = dr * state.radius_direction;
        state.radius_gradient = state.radius_gradient + geometry_dual * dr;
        for (std::size_t j = 0; j < 12; ++j) {
            auto& v = *variables[j / 3];
            const auto derivative = from_enclosure(row[j]);
            db = db + derivative * v.direction[j % 3];
            v.gradient[j % 3] = v.gradient[j % 3] + geometry_dual * derivative;
        }
        state.jvp[a] = state.jvp[a] + column.direction * signed_basis + mu * db;
    }
}
void project(ScatterResult& out, const State& s, ScatterAccuracy accuracy, bool free_query) {
    auto real = [&](const Interval& x, double width) {
        return enclose(x, Interval(1), accuracy.local.precision, width);
    };
    auto complex = [&](const Complex& z, double width) {
        return ComplexEnclosure{real(z.real, width), real(z.imag, width)};
    };
    auto gradient = [&](const Vertex& v) {
        std::array<P1Enclosure, 3> result;
        for (std::size_t a = 0; a < 3; ++a)
            result[a] = real(v.gradient[a], accuracy.point_dual);
        return result;
    };
    for (std::size_t a = 0; a < 3; ++a) {
        out.velocity[a] = complex(s.value[a], accuracy.velocity);
        out.jvp[a] = complex(s.jvp[a], accuracy.jvp);
    }
    out.radius_gradient = real(s.radius_gradient, accuracy.radius_dual);
    if (free_query)
        out.free_gradient = gradient(s.query);
    for (const auto& [id, v] : s.vertices)
        out.points.push_back({id, gradient(v)});
    for (const auto& [id, c] : s.columns)
        out.strengths.push_back({id, complex(c.gradient, accuracy.strength_dual)});
}
} // namespace
numeric::Result<P1Cost> plan_scatter_induction(const ScatterInput& input,
                                               std::stop_token stop) noexcept {
    try {
        check(stop);
        require(input.snapshot != nullptr);
        const auto& top = input.snapshot->topology();
        require(input.faces.size() == top.input().faces.size());
        // Each explicit constant wake trace is a quadrilateral. Bound
        // triangles and the two children of bound quads are both legal.
        Counter contours = 0;
        for (const auto& facet : top.facets()) {
            check(stop);
            if (std::holds_alternative<Bound>(facet.role))
                ++contours;
        }
        for (const auto& face : input.faces) {
            check(stop);
            if (std::holds_alternative<ConstantWakeColumn>(face.columns))
                contours = checked_add(contours, 2);
        }
        require(contours <= top.facets().size());
        return plan_p1(contours, top.facets().size() - contours);
    } catch (Code c) {
        return std::unexpected(numeric::Failure(c, "P1 scatter plan"));
    }
}
numeric::Result<ScatterResult> scatter_p1(const ScatterInput& input, ScatterAccuracy accuracy,
                                          std::stop_token stop) noexcept {
    return FixedScatterTerms::Cursor{}.scatter(input, accuracy, stop);
}
void FixedScatterTerms::prepare(P1Cost cost, std::size_t facets, std::size_t vertices,
                                std::size_t midpoints, std::size_t stations,
                                std::optional<std::uint64_t> owner_bytes) noexcept {
    stations_ = false;
    rows_.reset();
    size_ = used_ = tail_ = 0;
    if (!facets || cost.result_bytes <= sizeof(P1Result))
        return;
    // The implicit fixed operator and the explicit comparison columns
    // can coexist. Each has an independent owner allowance and may take
    // at most half the result space left by the current local evaluation.
    const auto available = cost.result_bytes - sizeof(P1Result);
    const auto capacity = std::min<std::uint64_t>({owner_bytes ? available / 2 : available,
                                                   owner_bytes.value_or(cost.workspace_bytes),
                                                   std::numeric_limits<std::size_t>::max()});
    const auto slots = static_cast<std::size_t>(capacity / sizeof(Entry));
    const auto queries = slots / facets;
    auto count = slots;
    if (vertices <= queries) {
        auto kept = vertices;
        if (midpoints <= queries - kept) {
            kept += midpoints;
            if (stations && stations <= queries - kept) {
                kept += stations;
                stations_ = true;
            }
        }
        count = kept * facets;
    } else {
        stations_ = stations != 0;
    }
    allocate(count);
}
void FixedScatterTerms::prepare_static(P1Cost cost, std::uint64_t owner_bytes) noexcept {
    stations_ = true;
    rows_.reset();
    size_ = used_ = tail_ = 0;
    if (cost.result_bytes <= sizeof(P1Result))
        return;
    const auto bytes = std::min<std::uint64_t>({owner_bytes, cost.result_bytes - sizeof(P1Result),
                                                std::numeric_limits<std::size_t>::max()});
    allocate(static_cast<std::size_t>(bytes / sizeof(Entry)));
}
void FixedScatterTerms::allocate(std::size_t count) noexcept {
    if (!count)
        return;
    try {
        rows_ = std::make_unique<Entry[]>(count);
        size_ = count;
    } catch (const std::bad_alloc&) {
        // Retention is optional; use the original sequential kernel.
    }
}
const P1Result* FixedScatterTerms::Cursor::find(const P1Query& q, const P1Accuracy& a,
                                                std::array<bool, 3> mask, bool constant,
                                                const QueryCounts* station) {
    if (!read_)
        return nullptr;
    // The two runs are ordered by the original stream position. A gap
    // means the term was never saved or was evicted by a later Gauss pair.
    const Entry* saved{};
    if (index_ < read_->used_ && read_->rows_[index_].ordinal == ordinal_)
        saved = &read_->rows_[index_++];
    else if (near_ < read_->tail_ && read_->rows_[read_->size_ - 1 - near_].ordinal == ordinal_)
        saved = &read_->rows_[read_->size_ - 1 - near_++];
    if (!saved)
        return nullptr;
    const auto& row = *saved;
    const auto& r = row.result;
    const auto& src = r.source;
    const auto& old = r.request;
    if (row.constant != constant || row.mask != mask || src.snapshot != q.snapshot ||
        src.id != q.id || src.target != q.target || src.source.index() != q.source.index() ||
        src.radius.hi != q.radius.hi || src.radius.lo != q.radius.lo ||
        old.precision != a.precision || old.basis_width != a.basis_width ||
        old.derivative_width != a.derivative_width)
        return nullptr;
    if (const auto* v = std::get_if<SourceVertex>(&q.source)) {
        if (std::get<SourceVertex>(src.source).id != v->id)
            return nullptr;
    } else if (const auto* x = std::get_if<FreePoint>(&q.source)) {
        if (!station)
            return nullptr;
        const auto& prior = std::get<FreePoint>(src.source).coordinates;
        for (std::size_t i = 0; i < 3; ++i) {
            if (prior[i].hi != x->coordinates[i].hi || prior[i].lo != x->coordinates[i].lo)
                return nullptr;
        }
        if (constant) {
            const auto hit =
                std::ranges::find(station->interior_hits, q.target) != station->interior_hits.end();
            if (hit != (r.incidence == Incidence::Verified))
                return nullptr;
        }
    } else {
        // plan() has already verified the midpoint, physical load edge,
        // orientation and exclusion at this query.
        const auto& a0 = std::get<SourceEdge>(src.source);
        const auto& b0 = std::get<SourceEdge>(q.source);
        if (a0.id != b0.id || a0.t.hi != b0.t.hi || a0.t.lo != b0.t.lo)
            return nullptr;
    }
    return &r;
}
numeric::Result<ScatterResult> FixedScatterTerms::Cursor::scatter(const ScatterInput& input,
                                                                  ScatterAccuracy accuracy,
                                                                  std::stop_token stop) noexcept {
    try {
        check(stop);
        const auto reservation = plan_scatter_induction(input, stop);
        if (!reservation)
            return std::unexpected(reservation.error());
        admit(*reservation, accuracy.local.budget);
        State state;
        initialize(state, input, accuracy, stop);
        std::optional<QueryCounts> qualified;
        if (input.station) {
            auto* x = std::get_if<FreePoint>(&input.source);
            require(x && !input.load_midpoint && exact(input.radius) > 0);
            for (const auto& trace : input.faces)
                require(std::holds_alternative<BoundColumn>(trace.columns) ||
                        std::holds_alternative<ConstantWakeColumn>(trace.columns) ||
                        std::holds_alternative<WakeColumns>(trace.columns));
            auto probe =
                input.snapshot->qualify(InteriorSample{input.station->face, x->coordinates},
                                        input.station->probe_steps, stop);
            if (!probe)
                return std::unexpected(probe.error().failure);
            qualified = *probe;
        }
        auto pieces = plan(input, state, stop);
        const auto facets = input.snapshot->topology().facets();
        MaterialMap map;
        if (!facets.empty())
            map = resolve(query(input, facets.front().id), stop).map;
        connect_query(state, map, false);
        ScatterResult result;
        result.usage.reservation = *reservation;
        result.facets.reserve(facets.size());
        for (std::size_t i = 0; i < facets.size(); ++i) {
            check(stop);
            const auto id = facets[i].id;
            const auto& piece = pieces[i];
            auto mask = piece.exclude;
            for (std::size_t j = 0; j < 3; ++j)
                mask[j] = mask[j] || piece.midpoint[j] ||
                          (piece.constant && piece.edge_columns[j].empty());
            const auto q = query(input, id);
            const bool eligible =
                input.station ? ((read_ && read_->stations_) || (write_ && write_->stations_))
                              : (std::holds_alternative<SourceVertex>(q.source) ||
                                 input.load_midpoint.has_value());
            auto apply = [&](const P1Result& local) {
                for (std::size_t j = 0; j < 3; ++j) {
                    if (piece.constant) {
                        for (auto c : piece.edge_columns[j])
                            accumulate(state, facets[i], c, j, local);
                    } else
                        accumulate(state, facets[i], piece.trace[j], j, local);
                }
                result.facets.push_back(
                    {id, local.branch, piece.exclude, piece.midpoint, local.difference});
            };
            // Saturation disables retention; a wrapped ordinal must never
            // address a term belonging to an earlier query.
            const bool tracked = eligible && ordinal_ < std::numeric_limits<std::uint32_t>::max();
            if (tracked) {
                ++ordinal_;
                if (const auto* saved = find(q, accuracy.local, mask, piece.constant,
                                             qualified ? &*qualified : nullptr)) {
                    apply(*saved);
                    continue;
                }
            }
            auto local = evaluate_terms(q, accuracy.local, mask, piece.constant, stop, nullptr,
                                        (piece.constant && qualified) ? &*qualified : nullptr);
            if (!local)
                return std::unexpected(local.error());
            combine(result.usage, local->usage);
            apply(*local);
            if (tracked && write_ && write_->used_ < write_->size_) {
                // Grow from opposite ends. Each new Gauss entry may
                // replace only the most recently retained non-Gauss entry.
                const bool far = local->branch == P1Branch::Gauss12;
                if (write_->tail_ == write_->size_ - write_->used_) {
                    if (!far)
                        continue;
                    --write_->tail_;
                }
                const auto slot = far ? write_->used_++ : write_->size_ - ++write_->tail_;
                auto& target = write_->rows_[slot];
                target.ordinal = ordinal_;
                target.result = std::move(*local);
                target.mask = mask;
                target.constant = piece.constant;
            }
        }
        connect_query(state, map, true);
        project(result, state, accuracy, input.free_direction.has_value());
        check(stop);
        return result;
    } catch (Code code) {
        return std::unexpected(numeric::Failure(code, "P1 scatter"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure(Code::ResourceExceeded, "P1 scatter"));
    } catch (const std::length_error&) {
        return std::unexpected(numeric::Failure(Code::ResourceExceeded, "P1 scatter"));
    } catch (...) {
        return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "P1 scatter"));
    }
}
} // namespace uvlas::aero::detail
