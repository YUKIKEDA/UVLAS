#include "aero/steady.hpp"

#include "aero/p1_interval.hpp"
#include "aero/p1_meter.hpp"

#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <new>
#include <stdexcept>

namespace uvlas::aero::detail {
namespace {
using numeric::Code;
using numeric::WordPair;
using p1::Interval;
using V = std::array<Interval, 3>;
void require(bool ok, Code c = Code::InvalidInput) {
    if (!ok)
        throw c;
}
Interval scalar(WordPair x) {
    require(std::isfinite(x.hi) && std::isfinite(x.lo), Code::Nonfinite);
    return p1::from_grid(exact(x), -2148);
}
Interval scalar(double x) {
    return scalar(WordPair{x, 0});
}
Interval recover(const P1Enclosure& x) {
    const auto c = p1::from_grid(exact(x.center), x.exponent - 2148);
    const auto r = p1::from_grid(decode(x.radius), x.exponent - 2148);
    return {(c - r).low, (c + r).high};
}
V vector(const Position& x) {
    return {scalar(x[0]), scalar(x[1]), scalar(x[2])};
}
V operator+(const V& a, const V& b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
V operator-(const V& a, const V& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
V operator*(const V& a, const Interval& b) {
    return {a[0] * b, a[1] * b, a[2] * b};
}
V cross(const V& a, const V& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
Interval dot(const V& a, const V& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
P1Enclosure enclose(const Interval& x, const SteadyLimits& limits) {
    return p1::enclose(x, Interval(1), limits.induction.local.precision, limits.load_width);
}
EnclosedVector enclose(const V& x, const SteadyLimits& limits) {
    return {enclose(x[0], limits), enclose(x[1], limits), enclose(x[2], limits)};
}
std::size_t check(const SteadyPlate& plate, const SteadyLimits& limits) {
    const auto nx = plate.chordwise, ny = plate.spanwise;
    require(nx && ny);
    for (double x :
         {plate.chord, plate.span, plate.wake_length, plate.density, limits.velocity_scale})
        require(std::isfinite(x) && x > 0);
    for (double x : {limits.matrix_absolute, limits.load_width})
        require(std::isfinite(x) && x >= 0);
    require(scalar(plate.radius).low.m > 0);
    if (const auto* tail = std::get_if<PrescribedTail>(&plate.wake))
        require(tail->strength.size() == ny);
    // n panels, <=2n quads, <=6n vertices, <=10n edges.
    require(nx <= limits.max_panels / ny, Code::ResourceExceeded);
    const auto n = nx * ny;
    const auto max = static_cast<std::size_t>(std::numeric_limits<Eigen::Index>::max());
    require(n <= max / sizeof(double) / n && n <= max / 10 / sizeof(EdgeLoad),
            Code::ResourceExceeded);
    return n;
}
struct Lattice {
    std::vector<Point> points;
    std::vector<Edge> edges;
    std::vector<Face> faces;
    std::vector<DirectedEdge> trailing;
    std::map<std::pair<PointId, PointId>, EdgeId> lookup;
    DirectedEdge edge(PointId a, PointId b) {
        const auto [first, last] = std::minmax(a, b);
        const auto [it, inserted] = lookup.emplace(std::pair{first, last}, EdgeId{edges.size()});
        if (inserted)
            edges.push_back({it->second, first, last});
        return {it->second, a < b ? 1 : -1};
    }
    Contact::Owner build(const SteadyPlate& plate, ContactLimits limits, std::stop_token stop) {
        const auto nx = plate.chordwise, ny = plate.spanwise;
        const auto index = [ny](std::size_t i, std::size_t j) { return PointId{i * (ny + 1) + j}; };
        for (std::size_t i = 0; i <= nx + 1; ++i) {
            const double x =
                i == nx + 1 ? plate.chord + plate.wake_length
                : i == nx
                    ? plate.chord
                    : plate.chord * ((static_cast<double>(i) + .25) / static_cast<double>(nx));
            for (std::size_t j = 0; j <= ny; ++j) {
                p1::check(stop);
                const double y =
                    plate.span * (static_cast<double>(j) / static_cast<double>(ny) - .5);
                const Position point{{{x, 0}, {y, 0}, {0, 0}}};
                points.push_back({index(i, j), {0}, 0, point, point});
            }
        }
        for (std::size_t i = 0; i <= nx; ++i)
            for (std::size_t j = 0; j < ny; ++j) {
                p1::check(stop);
                const auto a = index(i, j), b = index(i, j + 1), c = index(i + 1, j + 1),
                           d = index(i + 1, j);
                const FaceId id{faces.size()};
                const Quad q{{FacetId{2 * id.value}, FacetId{2 * id.value + 1}},
                             {a, b, c, d},
                             {edge(a, b), edge(b, c), edge(c, d), edge(d, a)},
                             edge(a, c)};
                if (i == nx)
                    trailing.push_back(q.boundary[0]);
                faces.push_back({id, i == nx ? Role{Wake{{j}}} : Role{Bound{}}, q});
            }
        auto top = Topology::build({points, edges, faces, trailing}, stop);
        if (!top)
            throw top.error();
        auto contact = Contact::check(*top, limits, stop);
        if (!contact)
            throw contact.error().failure;
        return *contact;
    }
};
struct Operator {
    Contact::Owner geometry;
    const SteadyPlate& plate;
    const SteadyLimits& limits;
    P1Usage& usage;
    std::vector<FaceTrace> faces;
    std::vector<Strength> strengths;
    std::vector<Motion> motions;
    Operator(Contact::Owner owner, const SteadyPlate& p, const SteadyLimits& l, std::size_t n,
             P1Usage& work)
        : geometry(std::move(owner)), plate(p), limits(l), usage(work) {
        const auto& top = geometry->topology();
        for (const auto& point : top.input().points)
            motions.push_back({point.id, {}});
        for (std::size_t i = 0; i < n; ++i) {
            faces.push_back({{i}, BoundColumn{{{i}, 1}}});
            strengths.push_back({{i}, {}, {}});
        }
        for (std::size_t j = 0; j < plate.spanwise; ++j) {
            const auto wake = top.input().faces[n + j];
            const auto edge = std::get<Quad>(wake.shape).boundary[0];
            auto te = std::ranges::find_if(top.trailing(),
                                           [&](const auto& x) { return x.wake_source == edge; });
            require(te != top.trailing().end(), Code::GeometryInvalid);
            const SignedStrength front{{te->bound_face.value}, te->transfer};
            if (auto tail = std::get_if<PrescribedTail>(&plate.wake)) {
                const SignedStrength end{{n + j}, 1};
                faces.push_back({wake.id, WakeColumns{front, end}});
                strengths.push_back({end.id, {tail->strength[j], {}}, {}});
            } else
                faces.push_back({wake.id, ConstantWakeColumn{front}});
        }
    }
    ScatterResult action(const Source& source, std::optional<EdgeId> midpoint,
                         std::stop_token stop) const {
        ScatterInput input{geometry, {0},          source,        plate.radius, faces,   strengths,
                           motions,  std::nullopt, FixedRadius{}, {},           midpoint};
        // The z transpose yields an entire A_eff row in one evaluation.
        input.dual[2].real.hi = 1;
        auto result = scatter_p1(input, limits.induction, stop);
        if (!result)
            throw result.error();
        p1::combine(usage, result->usage);
        return std::move(*result);
    }
    ScatterResult collocate(std::size_t i, std::stop_token stop) const {
        // Physical 3/4 chord, midspan. The last vortex interval ends on
        // the TE; its local chord fraction is 2/3 instead of 1/2.
        const bool last = i / plate.spanwise + 1 == plate.chordwise;
        return action(SourceFace{{2 * i + 1}, {last ? 1. / 6 : 0., 0}, {.5, 0}}, std::nullopt,
                      stop);
    }
};
double project(const P1Enclosure& value, double tolerance) {
    const double x = std::ldexp(value.center.hi + value.center.lo, value.exponent);
    require(std::isfinite(x), Code::PrecisionUnresolved);
    const auto deviation = absolute(recover(value) - scalar(x));
    require(!(scalar(tolerance).low < deviation.high), Code::PrecisionUnresolved);
    return x;
}
void circulation(Operator& op, const V& relative, SteadySolution& out, std::stop_token stop) {
    const auto n = static_cast<Eigen::Index>(out.circulation.size());
    Eigen::MatrixXd matrix(n, n);
    Eigen::VectorXd rhs(n);
    for (Eigen::Index row = 0; row < n; ++row) {
        const auto influence = op.collocate(static_cast<std::size_t>(row), stop);
        for (Eigen::Index col = 0; col < n; ++col) {
            const auto& c = influence.strengths[static_cast<std::size_t>(col)];
            require(c.id.value == static_cast<std::size_t>(col));
            matrix(row, col) = project(c.gradient.real, op.limits.matrix_absolute);
        }
        auto direct = relative[2] + recover(influence.velocity[2].real);
        auto center = enclose(-direct, op.limits);
        rhs[row] = std::ldexp(center.center.hi + center.center.lo, center.exponent);
    }
    require(rhs.allFinite(), Code::PrecisionUnresolved);
    p1::check(stop);
    Eigen::FullPivLU<Eigen::MatrixXd> lu(matrix);
    require(lu.isInvertible(), Code::FactorizationFailed);
    Eigen::VectorXd solved = lu.solve(rhs);
    require(solved.allFinite(), Code::LinearUnconverged);
    for (std::size_t i = 0; i < out.circulation.size(); ++i) {
        out.circulation[i] = solved[static_cast<Eigen::Index>(i)];
        op.strengths[i].value.real = {out.circulation[i], 0};
    }
    const auto threshold = scalar(op.limits.velocity_scale) * scalar(1e-11);
    for (std::size_t i = 0; i < out.circulation.size(); ++i) {
        auto original = op.collocate(i, stop);
        const auto residual = relative[2] + recover(original.velocity[2].real);
        require(!(threshold.low < absolute(residual).high), Code::LinearUnconverged);
        out.residual.push_back(enclose(residual, op.limits));
    }
}
void loads(const Operator& op, const V& relative, SteadySolution& out, std::stop_token stop) {
    const auto& top = op.geometry->topology();
    const auto& p = op.plate;
    const auto& limits = op.limits;
    std::map<EdgeId, Interval> kappa;
    // Physical perimeter is clockwise; never put the artificial diagonal
    // or a wake edge into the force complex.
    for (std::size_t i = 0; i < out.circulation.size(); ++i) {
        const auto& q = std::get<Quad>(top.input().faces[i].shape);
        const auto gamma = scalar(out.circulation[i]);
        for (auto e : q.boundary)
            kappa[e.id] = kappa[e.id] + gamma * Interval(e.sign);
    }
    for (auto te : top.trailing())
        kappa.erase(te.wake_source.id);
    std::vector<V> nodal((p.chordwise + 1) * (p.spanwise + 1));
    V force{}, moment{};
    const auto origin = vector(p.origin);
    for (const auto& [id, strength] : kappa) {
        const auto& edge = top.edge_owners()[id.value];
        const auto a = vector(top.input().points[edge.first.value].current);
        const auto b = vector(top.input().points[edge.last.value].current);
        const auto result = op.action(SourceEdge{id, {.5, 0}}, id, stop);
        V induced;
        for (std::size_t j = 0; j < 3; ++j)
            induced[j] = recover(result.velocity[j].real);
        const auto f = cross(relative + induced, b - a) * (scalar(p.density) * strength);
        force = force + f;
        moment = moment + cross((a + b) * scalar(.5) - origin, f);
        nodal[edge.first.value] = nodal[edge.first.value] + f * scalar(.5);
        nodal[edge.last.value] = nodal[edge.last.value] + f * scalar(.5);
        out.loads.push_back(
            {id, edge.first, edge.last, enclose(induced, limits), enclose(f, limits)});
    }
    for (const auto& f : nodal)
        out.nodal_force.push_back(enclose(f, limits));
    out.force = enclose(force, limits);
    out.moment = enclose(moment, limits);
    out.translation_power = enclose(dot(force, vector(p.translation)), limits);
}
} // namespace
numeric::Result<P1Cost> plan_plate_induction(const SteadyPlate& plate) noexcept {
    try {
        using p1::checked_add;
        using p1::checked_product;
        const auto nx = plate.chordwise, ny = plate.spanwise;
        require(nx && ny);
        // n matrix and n residual rows, n span filaments before the TE,
        // nx*(ny+1) chord filaments. The diagonal is never a load edge.
        const auto n = checked_product(nx, ny);
        const auto queries = checked_add(checked_product(4, n), nx);
        const auto bound = checked_product(2, n), wake = checked_product(2, ny);
        if (std::holds_alternative<SteadyWakeClosure>(plate.wake))
            return plan_p1(checked_add(bound, wake), 0, queries);
        return plan_p1(bound, wake, queries);
    } catch (Code code) {
        return std::unexpected(numeric::Failure(code, "plate induction plan"));
    }
}
numeric::Result<SteadySolution> solve_plate(const SteadyPlate& p, const SteadyLimits& limits,
                                            std::stop_token stop) noexcept {
    try {
        p1::check(stop);
        const auto n = check(p, limits);
        const auto relative = vector(p.wind) - vector(p.translation);
        SteadySolution result{};
        auto reservation = plan_plate_induction(p);
        if (!reservation)
            return std::unexpected(reservation.error());
        p1::admit(*reservation, limits.induction.local.budget);
        result.usage.reservation = *reservation;
        result.geometry = Lattice{}.build(p, limits.contact, stop);
        result.circulation.resize(n);
        Operator op(result.geometry, p, limits, n, result.usage);
        circulation(op, relative, result, stop);
        loads(op, relative, result, stop);
        return result;
    } catch (const numeric::Failure& failure) {
        return std::unexpected(failure);
    } catch (Code code) {
        return std::unexpected(numeric::Failure(code, "steady W-P1 plate"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure(Code::ResourceExceeded, "steady W-P1 plate"));
    } catch (const std::length_error&) {
        return std::unexpected(numeric::Failure(Code::ResourceExceeded, "steady W-P1 plate"));
    } catch (...) {
        return std::unexpected(
            numeric::Failure(Code::PrecisionUnresolved, "steady W-P1 arithmetic"));
    }
}
} // namespace uvlas::aero::detail
