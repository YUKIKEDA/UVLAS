#include "aero/scatter.hpp"

#include "aero/p1_interval.hpp"
#include "aero/p1_meter.hpp"
#include "aero/query.hpp"

#include <cmath>
#include <map>
#include <new>
#include <stdexcept>
#include <type_traits>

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
Interval recover(const P1Enclosure& x) {
    const auto c = from_grid(exact(x.center), x.exponent - 2148);
    const auto r = from_grid(decode(x.radius), x.exponent - 2148);
    return {(c - r).low, (c + r).high};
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
template <std::size_t N>
struct Column {
    Complex value, direction;
    std::array<Complex, N> gradient;
};
template <std::size_t N>
struct Vertex {
    Triple direction;
    std::array<Triple, N> gradient;
};
template <std::size_t N>
struct State {
    std::map<PointId, Vertex<N>> vertices;
    std::map<StrengthId, Column<N>> columns;
    Vertex<N> query;
    Interval radius_direction;
    std::array<Interval, N> radius_gradient;
    std::array<Complex, 3> dual, value, jvp;
};
template <std::size_t N>
void initialize(State<N>& s, const ScatterInput& input, ScatterAccuracy accuracy,
                const std::stop_token& stop) {
    require(input.snapshot != nullptr);
    for (const double w :
         {accuracy.local.basis_width, accuracy.local.derivative_width, accuracy.velocity,
          accuracy.jvp, accuracy.point_dual, accuracy.strength_dual, accuracy.radius_dual})
        require(std::isfinite(w) && w >= 0);
    if (accuracy.local.precision != P1Precision::Binary64 &&
        accuracy.local.precision != P1Precision::TwoWord)
        throw Code::PrecisionUnsupported;
    require(scalar(input.radius).low.m >= 0);
    for (std::size_t j = 0; j < 3; ++j)
        s.dual[j] = N == 1 ? words(input.dual[j]) : Complex{Interval(1), Interval{}};
    if (const auto* direction = std::get_if<numeric::WordPair>(&input.radius_direction))
        s.radius_direction = scalar(*direction);
    require(input.free_direction.has_value() == std::holds_alternative<FreePoint>(input.source));
    if (input.free_direction)
        s.query.direction = vector(*input.free_direction);
    const auto& top = input.snapshot->topology();
    for (const auto& motion : input.motions) {
        check(stop);
        require(s.vertices.emplace(motion.point, Vertex<N>{vector(motion.direction), {}}).second);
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
        require(s.columns
                    .emplace(strength.id,
                             Column<N>{words(strength.value), words(strength.direction), {}})
                    .second);
    }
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
    Trace trace{};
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
template <std::size_t N>
std::vector<Piece> plan(const ScatterInput& input, const State<N>& state,
                        const std::stop_token& stop) {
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
template <std::size_t N>
void connect_query(State<N>& state, const MaterialMap& map, bool transpose) {
    for (std::size_t i = 0; i < map.count; ++i) {
        const auto& term = map.terms[i];
        auto& v = state.vertices.at(term.point);
        const auto beta = from_grid(term.weight, -1074);
        for (std::size_t a = 0; a < 3; ++a) {
            if (transpose) {
                for (std::size_t axis = 0; axis < N; ++axis)
                    v.gradient[axis][a] =
                        v.gradient[axis][a] + beta * state.query.gradient[axis][a];
            } else
                state.query.direction[a] = state.query.direction[a] + beta * v.direction[a];
        }
    }
}
template <std::size_t N>
void accumulate(State<N>& state, const Facet& facet, SignedStrength trace, std::size_t k,
                const P1Result& local) {
    std::array<Vertex<N>*, 4> variables{&state.query, &state.vertices.at(facet.vertices[0]),
                                        &state.vertices.at(facet.vertices[1]),
                                        &state.vertices.at(facet.vertices[2])};
    auto& column = state.columns.at(trace.id);
    const Interval sign(trace.sign);
    const auto mu = column.value * sign;
    for (std::size_t a = 0; a < 3; ++a) {
        const auto b = recover(local.basis[k][a]);
        // For a unit dual only component a contributes to its transpose.
        // Omitted zero interval additions are exact identities.
        const std::size_t axis = N == 1 ? 0 : a;
        const auto& dual = state.dual[a];
        state.value[a] = state.value[a] + mu * b;
        const auto signed_basis = b * sign;
        column.gradient[axis] = column.gradient[axis] + dual * signed_basis;
        const auto geometry_dual = inner(dual, mu);
        const auto& row = local.jacobian[k][a];
        const auto dr = recover(row[12]);
        auto db = dr * state.radius_direction;
        state.radius_gradient[axis] = state.radius_gradient[axis] + geometry_dual * dr;
        for (std::size_t j = 0; j < 12; ++j) {
            auto& v = *variables[j / 3];
            const auto derivative = recover(row[j]);
            db = db + derivative * v.direction[j % 3];
            v.gradient[axis][j % 3] = v.gradient[axis][j % 3] + geometry_dual * derivative;
        }
        state.jvp[a] = state.jvp[a] + column.direction * signed_basis + mu * db;
    }
}
template <std::size_t N>
using Output = std::conditional_t<N == 1, ScatterResult, ScatterAxes>;
template <std::size_t N>
void project(Output<N>& out, const State<N>& s, ScatterAccuracy accuracy, bool free_query,
             const std::stop_token& stop) {
    auto real = [&](const Interval& x, double width) {
        return enclose(x, Interval(1), accuracy.local.precision, width);
    };
    auto complex = [&](const Complex& z, double width) {
        return ComplexEnclosure{real(z.real, width), real(z.imag, width)};
    };
    auto gradient = [&](const Triple& v) {
        std::array<P1Enclosure, 3> result{};
        for (std::size_t a = 0; a < 3; ++a)
            result[a] = real(v[a], accuracy.point_dual);
        return result;
    };
    for (std::size_t a = 0; a < 3; ++a) {
        out.velocity[a] = complex(s.value[a], accuracy.velocity);
        out.jvp[a] = complex(s.jvp[a], accuracy.jvp);
    }
    const auto emit = [&](auto& target, std::size_t axis) {
        target.radius_gradient = real(s.radius_gradient[axis], accuracy.radius_dual);
        if (free_query)
            target.free_gradient = gradient(s.query.gradient[axis]);
        for (const auto& [id, v] : s.vertices) {
            check(stop);
            target.points.push_back({id, gradient(v.gradient[axis])});
        }
        for (const auto& [id, c] : s.columns) {
            check(stop);
            target.strengths.push_back({id, complex(c.gradient[axis], accuracy.strength_dual)});
        }
    };
    if constexpr (N == 1)
        emit(out, 0);
    else
        for (std::size_t i = 0; i < N; ++i)
            emit(out.dual[i], i);
}
} // namespace
numeric::Result<P1Cost> plan_scatter_induction(const ScatterInput& input,
                                               const std::stop_token& stop) noexcept {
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
namespace {
template <std::size_t N>
numeric::Result<Output<N>> scatter(const ScatterInput& input, ScatterAccuracy accuracy,
                                   const std::stop_token& stop) noexcept {
    try {
        check(stop);
        const auto reservation = plan_scatter_induction(input, stop);
        if (!reservation)
            return std::unexpected(reservation.error());
        admit(*reservation, accuracy.local.budget);
        State<N> state;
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
        Output<N> result;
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
            auto local =
                evaluate_terms(query(input, id), accuracy.local, mask, piece.constant, stop,
                               nullptr, (piece.constant && qualified) ? &*qualified : nullptr);
            if (!local)
                return std::unexpected(local.error());
            combine(result.usage, local->usage);
            for (std::size_t j = 0; j < 3; ++j) {
                if (piece.constant) {
                    for (auto c : piece.edge_columns[j])
                        accumulate(state, facets[i], c, j, *local);
                } else
                    accumulate(state, facets[i], piece.trace[j], j, *local);
            }
            result.facets.push_back(
                {id, local->branch, piece.exclude, piece.midpoint, local->difference});
        }
        connect_query(state, map, true);
        project(result, state, accuracy, input.free_direction.has_value(), stop);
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
} // namespace
numeric::Result<ScatterResult> scatter_p1(const ScatterInput& input, ScatterAccuracy accuracy,
                                          const std::stop_token& stop) noexcept {
    return scatter<1>(input, accuracy, stop);
}
numeric::Result<ScatterAxes> scatter_p1_axes(const ScatterInput& input, ScatterAccuracy accuracy,
                                             const std::stop_token& stop) noexcept {
    return scatter<3>(input, accuracy, stop);
}
} // namespace uvlas::aero::detail
