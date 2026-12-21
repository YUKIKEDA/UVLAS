#include "aero/test_wing_support.hpp"
#include "aero/wake.hpp"

#include <Eigen/Geometry>
#include <boost/math/quadrature/gauss.hpp>

namespace {
using namespace uvlas::aero::wing_test;
constexpr GrowthLimits budget{
    18,
    {100000, 100000},
    {{P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
    1e-18,
    1e-18,
    1e-18,
    1e-12,
    1e-12};
GrowthModel model(Transport mode = Transport::Prescribed) {
    return {{17}, 11, {1, 0}, {.75, 0}, mode};
}
Position wind(Ord t) {
    return std::array{xyz(1, 0, 0), xyz(1.5, 0, .25), xyz(2, 0, .875)}.at(t);
}
double strength(Ord t, Ord wing, Ord j) {
    return (wing ? -1. : 1.) *
           (.25 + .125 * static_cast<double>(j) + .375 * static_cast<double>(t));
}
PointId node(Ord wing, Ord i, Ord j) {
    return {100 * wing + 10 * i + j};
}
Position grid(Ord t, Ord wing, Ord i, Ord j) {
    return xyz(static_cast<double>(i), static_cast<double>(3 * wing + j),
               (wing ? -1. : 1.) * static_cast<double>(i * t * (j + 1)) / 32.);
}
struct Frame {
    Contact::Owner bound;
    std::vector<BoundStrength> gamma;
    Ord step;
    explicit Frame(Ord t, bool opposite = false) : step(t) {
        Wing mesh;
        for (Ord w : {0u, 1u}) {
            for (Ord i : {0u, 1u})
                for (Ord j : {0u, 1u, 2u})
                    mesh.points.push_back(
                        {node(w, i, j), {5}, 1, grid(0, w, i, j), grid(t, w, i, j)});
            for (Ord j : {0u, 1u}) {
                const auto a = node(w, 0, j), b = node(w, 0, j + 1), c = node(w, 1, j + 1),
                           d = node(w, 1, j);
                const FaceId f{10 * w + j};
                Quad q{{FacetId{2 * f.value}, FacetId{2 * f.value + 1}},
                       {a, b, c, d},
                       {mesh.edge(a, b), mesh.edge(b, c), mesh.edge(c, d), mesh.edge(d, a)},
                       mesh.edge(a, c)};
                mesh.faces.push_back({f, Bound{}, q});
                mesh.te.push_back({q.boundary[2].id, opposite && w ? -1 : 1});
                gamma.push_back({f, {strength(t, w, j), 0}});
            }
        }
        std::ranges::reverse(gamma);
        mesh.prepare();
        bound = mesh.contact;
    }
    BoundFrame input() const {
        return {bound, gamma, wind(step), {step}, {17}, 11};
    }
};
// h=1. The first step integrates the two endpoint winds. On step
// two, the oldest row moves (1.75,0,.625) by BDF2; the newest
// moves (1.75,0,.5625) by trapezoidal quadrature.
Position material(Ord t, Ord epoch, Ord wing, Ord j) {
    auto p = grid(epoch, wing, 1, j);
    p[0].hi += epoch ? 1.75 : t == 1 ? 1.25 : 3.;
    p[2].hi += epoch ? .5625 : t == 1 ? .125 : .75;
    return p;
}
std::vector<MaterialPosition> proposal(Ord t) {
    std::vector<MaterialPosition> x;
    for (Ord e = 0; e < t; ++e)
        for (Ord w : {0u, 1u})
            for (Ord j : {0u, 1u, 2u})
                x.push_back({{node(w, 1, j), {e}}, material(t, e, w, j)});
    std::ranges::reverse(x);
    return x;
}
WakeGrowth::Owner value(uvlas::numeric::Result<WakeGrowth::Owner> v) {
    if (!v)
        FAIL("wake " << static_cast<int>(v.error().code) << " " << v.error().operation.data());
    return *v;
}
TEST_CASE("Material rows release once from a shared TE and keep signed P1 traces",
          "[aero][UW-D03][UW-D04][UW-D08][J1-D01]") {
    Frame a(0, true), b(1, true), c(2, true);
    auto zero = value(WakeGrowth::start(model(), a.input(), budget));
    auto one = value(zero->trial(b.input(), proposal(1), budget));
    auto two = value(one->trial(c.input(), proposal(2), budget));
    REQUIRE(zero->rows().empty());
    REQUIRE(one->rows().size() == 6);
    REQUIRE(two->rows().size() == 12);
    REQUIRE(two->front().size() == 6);
    REQUIRE(two->bands().size() == 12);
    REQUIRE(two->traces().size() == 12);
    REQUIRE(one->transport_converged());
    REQUIRE(two->transport_converged());
    std::map<StrengthId, double> values;
    for (const auto& s : two->strengths())
        values.emplace(s.id, s.value.real.hi);
    std::map<FaceId, SignedStrength> gamma;
    std::vector<WakeColumns> strips;
    for (const auto& trace : two->traces()) {
        if (const auto* f = std::get_if<BoundColumn>(&trace.columns))
            gamma.emplace(trace.face, f->column);
        else
            strips.push_back(std::get<WakeColumns>(trace.columns));
    }
    REQUIRE(strips.size() == 8);
    for (Ord w : {0u, 1u})
        for (Ord j : {0u, 1u}) {
            const auto k = 2 * w + j;
            const auto bound_column = gamma.at({10 * w + j});
            REQUIRE(strips[4 + k].left.id == bound_column.id);
            REQUIRE(strips[4 + k].left.sign == (w ? -1 : 1));
            REQUIRE(strips[4 + k].right == strips[k].left);
            REQUIRE(strips[k].left.id != strips[k].right.id);
            REQUIRE(strips[k].left.sign * values.at(strips[k].left.id) ==
                    (w ? -1. : 1.) * strength(1, w, j));
            REQUIRE(strips[k].right.sign * values.at(strips[k].right.id) ==
                    (w ? -1. : 1.) * strength(0, w, j));
        }
    for (Ord e = 0; e < 3; ++e)
        for (Ord w : {0u, 1u}) {
            for (Ord j : {0u, 1u}) {
                const auto& band = two->bands()[4 * e + 2 * w + j];
                REQUIRE(band.epoch.value == e);
                REQUIRE(band.trailing == a.bound->topology().trailing()[2 * w + j].wake_source.id);
                REQUIRE(band.mu.hi == (w ? -1. : 1.) * strength(e, w, j));
            }
            for (Ord j : {0u, 1u, 2u}) {
                if (e == 2) {
                    const auto& front = two->front()[3 * w + j];
                    REQUIRE(front.id.point == node(w, 1, j));
                    REQUIRE(front.position[2].hi == grid(2, w, 1, j)[2].hi);
                    continue;
                }
                const auto& row = two->rows()[6 * e + 3 * w + j];
                REQUIRE(row.id == (Material{node(w, 1, j), {e}}));
                REQUIRE(row.vertex != row.id.point);
                REQUIRE(row.stencil == (e ? Stencil::Birth : Stencil::Bdf2));
                REQUIRE(row.previous.has_value() == (e == 0));
                for (Ord k = 0; k < 3; ++k) {
                    if (!e)
                        REQUIRE((*row.previous)[k].hi == grid(0, w, 1, j)[k].hi);
                    REQUIRE(row.position[k].hi == material(2, e, w, j)[k].hi);
                    REQUIRE(std::abs(center(row.residual[k])) < 1e-15);
                }
            }
        }
}
TEST_CASE("Retry reconstructs the step from the same immutable wake",
          "[aero][UW-D07][UW-D08][J1-D01]") {
    Frame a(0), b(1), c(2);
    auto scaled = model();
    scaled.step = {.25, 0};
    const auto input = [](const Frame& frame) {
        auto f = frame.input();
        for (auto& component : f.wind)
            component.hi *= 4.;
        return f;
    };
    auto zero = value(WakeGrowth::start(scaled, input(a), budget));
    auto one = value(zero->trial(input(b), proposal(1), budget));
    auto x = proposal(2);
    x.back().position[1].hi += .125;
    x.front().position[0].hi -= .125;
    const auto not_solved = value(one->trial(input(c), x, budget));
    REQUIRE_FALSE(not_solved->transport_converged());
    REQUIRE(std::abs(center(not_solved->rows().front().residual[1]) - .75) < 1e-15);
    REQUIRE(std::abs(center(not_solved->rows().back().residual[0]) + .125) < 1e-15);
    auto future = input(c);
    future.epoch = {3};
    const auto refused = not_solved->trial(future, {}, budget);
    REQUIRE_FALSE(refused);
    REQUIRE(refused.error().code == Code::NonlinearUnconverged);
    auto stale = input(c);
    stale.input_revision++;
    REQUIRE_FALSE(one->trial(stale, x, budget));
    REQUIRE_FALSE(one->trial(input(b), x, budget));
    auto cap = budget;
    cap.material_points = 11;
    auto over = one->trial(input(c), x, cap);
    REQUIRE_FALSE(over);
    REQUIRE(over.error().code == Code::ResourceExceeded);
    x[0].id = x[1].id;
    REQUIRE_FALSE(one->trial(input(c), x, budget));
    x = proposal(2);
    x[0].position = grid(2, 1, 1, 2);
    REQUIRE_FALSE(one->trial(input(c), x, budget));
    x = proposal(2);
    x.back().position = grid(2, 1, 1, 0);
    const auto touch = one->trial(input(c), x, budget);
    REQUIRE_FALSE(touch);
    REQUIRE(touch.error().code == Code::GeometryInvalid);
    x = proposal(2);
    std::stop_source source;
    source.request_stop();
    auto cancelled = one->trial(input(c), x, budget, source.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    auto retry = value(one->trial(input(c), x, budget));
    REQUIRE(retry->transport_converged());
    REQUIRE(one->epoch().value == 1);
    REQUIRE(one->rows().size() == 6);
    REQUIRE(retry->rows().front().id == one->rows().front().id);
    REQUIRE(retry->rows().back().id == not_solved->rows().back().id);
}
using Vec = Eigen::Vector3d;
Vec to_vec(const Position& p) {
    return {p[0].hi, p[1].hi, p[2].hi};
}
// Integrate the regularized doublet density over each physical
// triangle directly, without the contour/sheet decomposition.
template <unsigned N>
Vec integral(Vec p, Vec a, Vec b, Vec c, double ma, double mb, double mc) {
    using Gauss = boost::math::quadrature::gauss<double, N>;
    const Vec normal = (b - a).cross(c - a);
    const auto entries = [](Vec v) { return std::array{v.x(), v.y(), v.z()}; };
    const auto n = entries(normal), pa = entries(p - a), ab = entries(b - a), ac = entries(c - a);
    constexpr double e2 = .75 * .75;
    Vec result;
    for (Ord k = 0; k < 3; ++k)
        result[static_cast<int>(k)] = Gauss::integrate(
            [&](double u) {
                return Gauss::integrate(
                    [&](double s) {
                        const double v = (1 - u) * s;
                        std::array<double, 3> r{};
                        double rr = 0, rn = 0;
                        for (Ord i = 0; i < 3; ++i) {
                            r[i] = pa[i] - u * ab[i] - v * ac[i];
                            rr += r[i] * r[i];
                            rn += r[i] * n[i];
                        }
                        const double mu = ma + u * (mb - ma) + v * (mc - ma);
                        return (1 - u) * mu * ((rr - 2 * e2) * n[k] - 3 * r[k] * rn) /
                               (4 * std::numbers::pi * std::pow(rr + e2, 2.5));
                    },
                    0., 1.);
            },
            0., 1.);
    return result;
}
template <unsigned N>
Vec field(Vec p, Ord t, std::span<const MaterialPosition> x = {}) {
    Vec u = to_vec(wind(t));
    auto add = [&](Position a, Position b, Position c, Position d, double left, double right) {
        u += integral<N>(p, to_vec(a), to_vec(c), to_vec(b), left, right, left);
        u += integral<N>(p, to_vec(a), to_vec(d), to_vec(c), left, right, right);
    };
    for (Ord w : {0u, 1u})
        for (Ord j : {0u, 1u}) {
            const auto g = strength(t, w, j);
            add(grid(t, w, 0, j), grid(t, w, 0, j + 1), grid(t, w, 1, j + 1), grid(t, w, 1, j), g,
                g);
            const auto point = [&](Ord e, Ord k) {
                if (e == t)
                    return grid(t, w, 1, k);
                if (x.empty())
                    return material(t, e, w, k);
                return x[x.size() - 1 - (6 * e + 3 * w + k)].position;
            };
            for (Ord e = 0; e < t; ++e)
                add(point(e + 1, j), point(e + 1, j + 1), point(e, j + 1), point(e, j),
                    strength(e + 1, w, j), strength(e, w, j));
        }
    return u;
}
Vec oracle(Position x, Ord t, std::span<const MaterialPosition> points = {}) {
    const auto u = field<32>(to_vec(x), t, points);
    REQUIRE((u - field<48>(to_vec(x), t, points)).norm() < 1e-12);
    return u;
}
TEST_CASE("Free transport uses all bound and P1 sheets and parent TE fluid velocities",
          "[aero][UI-D02][UW-D03][UW-D04][J1-D01]") {
    Frame a(0), b(1);
    auto start = value(WakeGrowth::start(model(Transport::Free), a.input(), budget));
    auto trial = value(start->trial(b.input(), proposal(1), budget));
    REQUIRE_FALSE(trial->transport_converged());
    REQUIRE(trial->usage().contour_calls > 0);
    REQUIRE(trial->usage().analytic_calls > 0);
    REQUIRE(trial->rows().size() == 6);
    for (Ord w : {0u, 1u})
        for (Ord j : {0u, 1u, 2u}) {
            const auto i = 3 * w + j;
            const auto x = grid(0, w, 1, j), y = material(1, 0, w, j);
            const auto old = oracle(x, 0), now = oracle(y, 1), front = oracle(grid(1, w, 1, j), 1);
            const Vec residual = to_vec(y) - to_vec(x) - .5 * (old + now);
            for (Ord k = 0; k < 3; ++k) {
                const auto c = static_cast<int>(k);
                REQUIRE(std::abs(center(start->front()[i].velocity[k]) - old[c]) < 1e-10);
                REQUIRE(std::abs(center(trial->front()[i].velocity[k]) - front[c]) < 1e-10);
                REQUIRE(std::abs(center(trial->rows()[i].velocity[k]) - now[c]) < 1e-10);
                REQUIRE(std::abs(center(trial->rows()[i].residual[k]) - residual[c]) < 1e-10);
            }
        }
    auto low = budget;
    low.scatter.local.budget = P1Limits{trial->usage().reservation, Admission::Estimate};
    low.scatter.local.budget->capacity.steps--;
    auto refused = start->trial(b.input(), proposal(1), low);
    REQUIRE_FALSE(refused);
    REQUIRE(refused.error().code == Code::ResourceExceeded);
    REQUIRE(start->rows().empty());
}
// Solve the six first-step positions by a separate fixed-point
// integration, then exercise the second-step residual off solution.
TEST_CASE("Second free strip transports the original signed material history",
          "[aero][UW-D03][UW-D04][J1-D01]") {
    Frame a(0), b(1), c(2);
    auto start = value(WakeGrowth::start(model(Transport::Free), a.input(), budget));
    auto x = proposal(1);
    std::array<Vec, 6> base;
    for (Ord i = 0; i < x.size(); ++i) {
        auto p = grid(0, i / 3, 1, i % 3);
        base[i] = to_vec(p) + .5 * oracle(p, 0);
    }
    for (int iter = 0; iter < 20; ++iter) {
        auto y = x;
        double error = 0;
        for (Ord i = 0; i < x.size(); ++i) {
            const auto j = x.size() - 1 - i;
            const Vec p = to_vec(x[j].position);
            const Vec q = base[i] + .5 * field<24>(p, 1, x);
            error = std::max(error, (q - p).norm());
            y[j].position = xyz(q.x(), q.y(), q.z());
        }
        x = std::move(y);
        if (error < 1e-14)
            break;
    }
    const auto first = value(start->trial(b.input(), x, budget));
    REQUIRE(first->transport_converged());
    const auto second = value(first->trial(c.input(), proposal(2), budget));
    REQUIRE_FALSE(second->transport_converged());
    REQUIRE(second->rows().size() == 12);
    for (Ord i = 0; i < 6; ++i) {
        const Ord w = i / 3, j = i % 3;
        const auto old = x[5 - i].position;
        REQUIRE((to_vec(old) - base[i] - .5 * oracle(old, 1, x)).norm() < 1e-12);
        const auto attached = grid(1, w, 1, j), young = material(2, 1, w, j),
                   mature = material(2, 0, w, j);
        const Vec birth =
            to_vec(young) - to_vec(attached) - .5 * (oracle(attached, 1, x) + oracle(young, 2));
        const Vec history = .5 * (3 * to_vec(mature) - 4 * to_vec(old) + to_vec(grid(0, w, 1, j))) -
                            oracle(mature, 2);
        for (Ord k = 0; k < 3; ++k) {
            const auto axis = static_cast<int>(k);
            REQUIRE(std::abs(center(second->rows()[i].residual[k]) - history[axis]) < 1e-10);
            REQUIRE(std::abs(center(second->rows()[i + 6].residual[k]) - birth[axis]) < 1e-10);
        }
    }
}
} // namespace
