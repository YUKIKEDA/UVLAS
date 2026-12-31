#include "aero/scatter_replay.hpp"
#include "aero/test_wake_support.hpp"
#include "aero/unsteady_tangent.hpp"

#include <bit>
#include <utility>

namespace {
using namespace uvlas::aero::wake_test;
using uvlas::aero::detail::Motion;
using uvlas::numeric::WordPair;
constexpr UnsteadyLimits cap{budget, 1, 10000, 1e-12, 10., 1e-15};
constexpr FaceId face{5};
Position pack(Vec x) {
    return xyz(x.x(), x.y(), x.z());
}
std::array<Vec, 4> flat() {
    return {Vec(0, 0, 0), Vec(0, 1, 0), Vec(1, 1, 0), Vec(1, 0, 0)};
}
struct Plate {
    Topology::Owner top;
    Contact::Owner bound;
    EdgeId te;
    explicit Plate(const std::array<Vec, 4>& x) {
        Wing mesh;
        for (Ord i = 0; i < 4; ++i)
            mesh.points.push_back({{i}, {7}, 1, pack(flat()[i]), pack(x[i])});
        const Quad q{
            {FacetId{4}, FacetId{6}},
            {{{0}, {1}, {2}, {3}}},
            {mesh.edge({0}, {1}), mesh.edge({1}, {2}), mesh.edge({2}, {3}), mesh.edge({3}, {0})},
            mesh.edge({0}, {2})};
        mesh.faces.push_back({face, Bound{}, q});
        te = q.boundary[2].id;
        mesh.te.push_back({te, -1});
        mesh.prepare();
        top = mesh.top;
        bound = mesh.contact;
    }
};
template <unsigned N>
Vec panel(Vec p, double x, double front, double rear) {
    const Vec a(x, 0, 0), b(x, 1, 0), c(x + 1, 1, 0), d(x + 1, 0, 0);
    return integral<N>(p, a, c, b, front, rear, front) + integral<N>(p, a, d, c, front, rear, rear);
}
// On the parent plane only the normal induced velocity is nonzero.
// Choose the known flow so both free tips satisfy the original birth
// equation for every perturbation, without solving with the tangent.
template <unsigned N>
double downwash(double a, double b) {
    const Vec first(1, 0, 0), second(2, 0, 0);
    return (panel<N>(first, 0, a, a) + panel<N>(second, 0, b, b) + panel<N>(second, 1, b, a)).z();
}
struct Problem {
    WakeGrowth::Owner parent;
    Contact::Owner bound;
    Kinematics::Owner mapping;
    std::vector<Motion> old_points;
    std::vector<PastMotion> old_material;
    std::vector<BandVariation> old_bands;
    std::vector<CirculationVariation> gamma, prior;
    std::vector<BoundMotion> points;
    std::vector<DofMotion> dofs;
    std::vector<MapVariation> jac;
    std::vector<MaterialPosition> positions, dp;
    std::vector<InitialRate> rate, dr;
    Station station{}, ds{};
    Position known, reference, dold;
    double radius, density;
    Ord stage;
    bool moving;
    Problem(double t, Ord interval, Transport mode, bool history, bool inherited = false)
        : radius(interval == 1 && history ? .0625 : 0.),
          density(1.25 + .25 * t),
          stage(interval),
          moving(history) {
        const double s = history ? t : 0.;
        const Vec past(-.125, .125, -.0625), last(.125, .125, -.0625);
        auto seed = flat(), next = flat();
        for (auto& p : seed)
            p += s * past;
        for (auto& p : next)
            p += s * last;
        Plate initial(seed), previous(next);
        auto m = model(mode);
        m.step = {.5, 0};
        m.radius = {.75 + t * radius, 0};
        const double a = .25 + s * .0625, b = .5 - s * .125;
        std::array<BoundStrength, 1> column{{{face, {a, 0}}}};
        const auto flow0 = xyz(2 + .5 * s, 0, .125 + .25 * s);
        parent = value(WakeGrowth::start(
            m, {initial.bound, column, flow0, {0}, m.id, m.input_revision}, budget));
        if (stage == 2) {
            const auto down = mode == Transport::Free ? downwash<32>(a, b) : 0.;
            if (mode == Transport::Free)
                REQUIRE(std::abs(down - downwash<48>(a, b)) < 1e-13);
            const auto flow = xyz(2 + .5 * s, 0, -flow0[2].hi - down);
            dold = xyz(.5, 0, -.25 - (mode == Transport::Free ? downwash<32>(.0625, -.125) : 0.));
            column[0].gamma = {b, 0};
            std::vector<MaterialPosition> x;
            for (Ord i : {2u, 3u}) {
                const Material id{{i}, {0}};
                x.push_back({id, pack(next[i] + Vec(1, 0, 0))});
                old_material.push_back({id, pack(last), pack(past)});
            }
            parent = value(parent->trial(
                {previous.bound, column, flow, {1}, m.id, m.input_revision}, x, budget));
            REQUIRE(parent->transport_converged());
            prior.push_back({face, {.0625, 0}});
            old_bands.push_back({initial.te, {0}, {.0625, 0}});
        } else {
            if (inherited) {
                // Perturb the old tail differently from the TE. The
                // prescribed convection itself is independent of wind.
                std::vector<MaterialPosition> old;
                for (Ord i : {2u, 3u}) {
                    const Material id{{i}, {0}};
                    old.push_back({id, pack(next[i] + Vec(1, 0, 0))});
                    old_material.push_back({id, pack(last), {}});
                }
                old_bands.push_back({initial.te, {0}, {.0625, 0}});
                const BoundFrame frame{initial.bound, column, flow0, {0}, m.id, m.input_revision};
                parent = mode == Transport::Free
                             ? value(WakeGrowth::start_free(m, frame, 1, old, budget))
                             : value(WakeGrowth::start_prescribed(m, frame, {1, xyz(2, 0, 0)}, old,
                                                                  budget));
            }
            dold = xyz(.5, 0, .25);
            rate.push_back({face, {.375 + t * .125, 0}});
            dr.push_back({face, {.125, 0}});
        }
        gamma.push_back({face, {stage == 2 ? -.125 : .0625, 0}});
        auto x = flat();
        const std::array<Vec, 4> dx{Vec(.125, -.125, .25), Vec(.0625, .25, -.1875),
                                    Vec(-.125, .125, .1875), Vec(.25, .25, -.125)};
        const Vec dxrate(.125, -.25, .0625);
        const DofId id{3};
        std::vector<Index> offsets{0};
        std::vector<Derivative> entries;
        std::vector<Position> explicit_rate;
        std::vector<Dof> coordinates{{id, {1}, {1}, 1, {.5 + .125 * t, 0}}};
        dofs.push_back({id, {.125, 0}});
        for (Ord i = 0; i < 4; ++i) {
            old_points.push_back({{i}, pack(stage == 1 ? past : last)});
            x[i] += t * dx[i];
            points.push_back({{i}, pack(dx[i]), pack(dxrate)});
            const auto j = static_cast<Index>(entries.size());
            entries.push_back({id, {.25 + t * .125, 0}});
            offsets.insert(offsets.end(), {j, j, j + 1});
            jac.push_back({{i}, 2, id, {.125, 0}});
            explicit_rate.push_back(pack(Vec(.125, -.25, .0625) + t * dxrate));
        }
        Plate current(x);
        bound = current.bound;
        auto kin = Kinematics::check(current.top, {coordinates, offsets, entries, explicit_rate});
        REQUIRE(kin);
        mapping = *kin;
        const auto sample = [](const auto& v, Vec speed) {
            return Station{face, pack(.375 * v[0] + .375 * v[2] + .25 * v[3]), pack(v[3] - v[0]),
                           pack(v[2] - v[3]), pack(speed)};
        };
        station = sample(x, to_vec(explicit_rate.front()) +
                                Vec(0, 0, (.25 + t * .125) * (.5 + t * .125)));
        ds = sample(dx, dxrate + Vec(0, 0, .09375));
        const auto released = parent->material_epoch().value + 1;
        for (Ord e = 0; e < released; ++e)
            for (Ord i : {2u, 3u}) {
                const Vec shift(.125 * static_cast<double>(e + 1), .0625, i == 2 ? .125 : -.25);
                const Material key{{i}, {e}};
                positions.push_back(
                    {key,
                     pack(flat()[i] + Vec(static_cast<double>(released - e), 0, 0) + t * shift)});
                dp.push_back({key, pack(shift)});
            }
        known = xyz(2 + .25 * t, .125 * t, .375 - .125 * t);
        reference = xyz(.125 + .25 * t, .5 - .125 * t, -.125 + .125 * t);
    }
    UnsteadyInput input() const {
        return {parent,  bound, mapping, {&station, 1}, positions, rate,
                {stage}, {17},  11,      known,         reference, density};
    }
    UnsteadyDirection direction() const {
        UnsteadyDirection d{parent,
                            mapping,
                            FixedHistory{},
                            points,
                            dofs,
                            jac,
                            {&ds, 1},
                            dp,
                            dr,
                            xyz(.25, .125, -.125),
                            xyz(.25, -.125, .125),
                            {radius, 0},
                            {.25, 0},
                            EliminateCirculation{}};
        if (moving)
            d.history = HistoryVariation{old_points, old_material, old_bands, gamma, prior, dold};
        return d;
    }
};
UnsteadyTangent tangent(const Problem& p) {
    auto result = linearize_unsteady(p.input(), p.direction(), cap, 10);
    if (!result)
        FAIL("tangent " << static_cast<int>(result.error().code) << " "
                        << result.error().operation.data());
    return std::move(*result);
}
struct Samples {
    std::vector<double> data;
    void add(double x) {
        data.push_back(x);
    }
    void add(P1Enclosure x) {
        add(center(x));
    }
    void add(WordPair x) {
        add(x.hi + x.lo);
    }
    void add(const EnclosedVector& v) {
        for (auto x : v)
            add(x);
    }
    void add(Vec v) {
        for (int i = 0; i < 3; ++i)
            add(v[i]);
    }
    template <class T>
    void loads(const T& x) {
        for (const auto& f : x.triangles) {
            add(f.location);
            add(f.area);
            add(f.force);
        }
        for (const auto& f : x.vertices)
            add(f.force);
        for (const auto& f : x.generalized)
            add(f.force);
        add(x.force);
        add(x.moment);
        add(x.power);
        add(x.explicit_power);
    }
    explicit Samples(const UnsteadyTangent& d) {
        const auto& row = d.rows.at(0);
        add(row.equation.circulation);
        add(row.rate);
        add(row.equation.normal);
        for (const auto& b : d.bands)
            add(b.mu);
        for (const auto& p : d.front)
            add(p.velocity);
        for (const auto& p : d.transport) {
            add(p.velocity);
            add(p.residual);
        }
        for (const auto& e : d.edges) {
            add(e.midpoint);
            add(e.velocity);
            add(e.induced);
            add(e.force);
        }
        loads(d);
    }
    Samples(const UnsteadySolution& y, double t) {
        const auto& row = y.rows.at(0);
        add(row.equation.circulation);
        add(row.rate);
        const auto& s = row.equation.station;
        add(to_vec(s.chord_tangent).cross(to_vec(s.span_tangent)).normalized());
        for (const auto& b : y.candidate->bands())
            add(b.mu);
        for (const auto& p : y.candidate->front())
            add(p.velocity);
        for (const auto& p : y.candidate->rows()) {
            add(p.velocity);
            add(p.residual);
        }
        const Vec speed(.125 + .125 * t, -.25 - .25 * t,
                        .0625 + .0625 * t + (.25 + .125 * t) * (.5 + .125 * t));
        for (const auto& e : y.edges) {
            add(e.location);
            add(speed);
            add(e.load.induced);
            add(e.load.force);
        }
        loads(y);
    }
};
void compare(Ord interval, Transport mode, bool moving, bool inherited = false) {
    const Problem p(0., interval, mode, moving, inherited);
    const auto d = tangent(p);
    REQUIRE(std::abs(center(d.rows.at(0).equation.residual)) < 1e-11);
    REQUIRE(d.value.usage.steps <= d.value.usage.reservation.steps);
    if (inherited) {
        if (mode == Transport::Free) {
            // A seeded free point already has induced speed at t=0.
            const Vec rear(2, 0, 0);
            const auto u = (panel<48>(rear, 0, .25, .25) + panel<48>(rear, 1, .25, .25)).z();
            REQUIRE(std::abs(u) > 1e-6);
            for (const auto& row : p.parent->rows())
                REQUIRE(std::abs(center(row.velocity[2]) - (.125 + u)) < 1e-11);
        }
        // Independent regularized doublet quadrature on three planar
        // panels: unknown bound plus new front, old rear plus tail.
        const auto x = to_vec(p.station.location);
        auto circulation = [&]<unsigned N>() {
            const double coefficient = (panel<N>(x, 0, 1, 1) + panel<N>(x, 1, 1, 0)).z();
            const double old = (panel<N>(x, 1, 0, .25) + panel<N>(x, 2, .25, .25)).z();
            return -(.375 - (.0625 + .25 * .5) + old) / coefficient;
        };
        const auto expected = circulation.template operator()<48>();
        REQUIRE(std::abs(expected - circulation.template operator()<32>()) < 1e-12);
        REQUIRE(std::abs(d.value.rows.at(0).equation.circulation - expected) < 1e-11);
    }
    const auto direct = Samples(d).data;
    const auto solve = [&](double step) {
        const Problem offset(step, interval, mode, moving, inherited);
        const auto solution = solve_unsteady(offset.input(), cap);
        if (!solution)
            FAIL("shifted " << static_cast<int>(solution.error().code) << " "
                            << solution.error().operation.data());
        auto y = Samples(*solution, step).data;
        REQUIRE(y.size() == direct.size());
        return y;
    };
    constexpr double step = 1. / 512.;
    const auto plus = solve(step), minus = solve(-step), right = solve(step / 2),
               left = solve(-step / 2);
    for (Ord i = 0; i < direct.size(); ++i) {
        const auto fine = (right[i] - left[i]) / step, coarse = (plus[i] - minus[i]) / (2 * step);
        const auto reference = (4 * fine - coarse) / 3;
        CAPTURE(i, direct[i], fine, coarse, reference);
        REQUIRE(std::abs(direct[i] - reference) < 1e-8 * std::max(1., std::abs(reference)));
    }
}
TEST_CASE("Derivative follows both the initial material tail and the first released TE",
          "[aero][UW-D03][UW-D04][J1-D03][J1-D04]") {
    compare(1, Transport::Prescribed, true, true);
    compare(1, Transport::Free, true, true);
}
TEST_CASE("Free transport differentiates the prior material strip and its birth velocity",
          "[aero][UW-D03][UW-D04][UW-D05][UW-D06][J1-D01][J1-D04]") {
    compare(2, Transport::Free, true);
}
TEST_CASE("Startup differentiates the Taylor rate and regularized free velocity",
          "[aero][UW-D03][UW-D04][J1-D03]") {
    compare(1, Transport::Free, true);
}
TEST_CASE("Prescribed transport differentiates the endpoint with fixed history",
          "[aero][UW-D04][J1-D01]") {
    compare(2, Transport::Prescribed, false);
}
TEST_CASE("Independent circulation column and retry use the same endpoint",
          "[aero][UW-D08][J1-D04]") {
    const Problem p(0., 1, Transport::Prescribed, false);
    auto d = p.direction();
    std::array<CirculationVariation, 1> dg{{{face, {1, 0}}}};
    d.circulation = std::span<const CirculationVariation>(dg);
    const auto base = tangent(p);
    auto result = linearize_unsteady(p.input(), d, cap, 10.);
    REQUIRE(result);
    const auto loc = to_vec(p.station.location);
    const Vec unit = panel<32>(loc, 0, 1, 1) + panel<32>(loc, 1, 1, 0);
    const auto diff = 1. - base.rows.front().equation.circulation.hi;
    REQUIRE(std::abs(center(result->rows.front().equation.residual) - unit.z() * diff) < 1e-10);
    REQUIRE(std::abs(center(result->rows.front().rate) - center(base.rows.front().rate) -
                     3 * diff) < 1e-10);
    auto low = cap;
    low.growth.scatter.local.budget =
        P1Limits{result->value.usage.reservation, Admission::Estimate};
    low.growth.scatter.local.budget->capacity.steps--;
    auto over = linearize_unsteady(p.input(), d, low, 10.);
    REQUIRE_FALSE(over);
    REQUIRE(over.error().code == Code::ResourceExceeded);
    const Problem foreign(0., 1, Transport::Prescribed, false);
    auto stale = linearize_unsteady(p.input(), foreign.direction(), cap, 10.);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    std::stop_source cancel;
    cancel.request_stop();
    auto stop = linearize_unsteady(p.input(), d, cap, 10., cancel.get_token());
    REQUIRE_FALSE(stop);
    REQUIRE(stop.error().code == Code::Cancelled);
    auto retry = linearize_unsteady(p.input(), d, cap, 10.);
    REQUIRE(retry);
    REQUIRE(Samples(*retry).data == Samples(*result).data);
    REQUIRE(p.parent->rows().empty());
}
TEST_CASE("Fixed load midpoints preserve exclusion and reject invalid edge queries on replay",
          "[aero][UI-D04][UI-D05][UW-D08][J1-D05]") {
    const Plate plate(flat());
    const auto& shape = std::get<Quad>(plate.top->input().faces.front().shape);
    const auto edge = shape.boundary[0].id;
    const std::array traces{FaceTrace{face, BoundColumn{{{0}, 1}}}};
    std::array strengths{Strength{{0}, {{1, 0}, {}}, {{.125, 0}, {}}}};
    std::array<Motion, 4> motions{};
    for (std::size_t i = 0; i < motions.size(); ++i)
        motions[i].point = {i};
    ScatterInput input{plate.bound, {1},    SourceEdge{edge, {.5, 0}},
                       {.75, 0},    traces, strengths,
                       motions,     {},     FixedRadius{},
                       {},          edge};
    const auto cost = plan_p1(2, 0, 3);
    REQUIRE(cost);
    FixedScatterTerms table;
    table.prepare(*cost, 2, 0, 1);
    const auto write = [&]() {
        return FixedScatterTerms::Cursor(table).scatter(input, budget.scatter, {});
    };
    const auto read = [&]() {
        return FixedScatterTerms::Cursor(std::as_const(table)).scatter(input, budget.scatter, {});
    };
    const auto initial = write();
    REQUIRE(initial);
    REQUIRE(initial->usage.steps > 0);
    strengths[0].direction.real = {-.5, 0x1p-60};
    motions[2].direction = xyz(0, .25, .5);
    const auto replay = read();
    const auto fresh = scatter_p1(input, budget.scatter);
    REQUIRE(replay);
    REQUIRE(fresh);
    REQUIRE(replay->usage.steps == 0);
    REQUIRE(replay->usage.reservation == fresh->usage.reservation);
    REQUIRE(replay->facets.size() == 2);
    for (std::size_t i = 0; i < 2; ++i)
        REQUIRE(replay->facets[i].midpoint_excluded == fresh->facets[i].midpoint_excluded);
    for (std::size_t k = 0; k < 3; ++k) {
        auto a = replay->jvp[k].real, b = fresh->jvp[k].real;
        REQUIRE(a.center.hi == b.center.hi);
        REQUIRE(a.center.lo == b.center.lo);
        REQUIRE(a.radius == b.radius);
        REQUIRE(a.exponent == b.exponent);
    }
    input.source = SourceEdge{edge, {.5, 0x1p-60}};
    REQUIRE_FALSE(read());
    const auto change = [&](EdgeId id) {
        input.source = SourceEdge{id, {.5, 0}};
        input.load_midpoint = id;
    };
    change(plate.te);
    REQUIRE_FALSE(read());
    change(shape.diagonal.id);
    REQUIRE_FALSE(read());
    change(shape.boundary[1].id);
    const auto moved = read();
    REQUIRE(moved);
    REQUIRE(moved->usage.steps > 0);
    change(edge);
    input.load_midpoint.reset();
    const auto ordinary = read();
    REQUIRE(ordinary);
    REQUIRE(ordinary->usage.steps > 0);
    // Exactly one query can be retained. The transport entry wins.
    const auto tight = plan_p1(2, 0, 2);
    REQUIRE(tight);
    table.prepare(*tight, 2, 1, 1);
    input.source = SourceVertex{{1}};
    auto store = FixedScatterTerms::Cursor(table);
    REQUIRE(store.scatter(input, budget.scatter, {}));
    change(edge);
    REQUIRE(store.scatter(input, budget.scatter, {}));
    auto visit = FixedScatterTerms::Cursor(std::as_const(table));
    input.source = SourceVertex{{1}};
    input.load_midpoint.reset();
    const auto vertex = visit.scatter(input, budget.scatter, {});
    REQUIRE(vertex);
    REQUIRE(vertex->usage.steps == 0);
    change(edge);
    const auto uncached = visit.scatter(input, budget.scatter, {});
    REQUIRE(uncached);
    REQUIRE(uncached->usage.steps > 0);
}

TEST_CASE("Fixed station terms recheck contact and both words of each coordinate",
          "[aero][UI-D04][UI-D05][UW-D08][J1-D05]") {
    const Plate plate(flat());
    const std::array traces{FaceTrace{face, BoundColumn{{{0}, 1}}}};
    std::array strengths{Strength{{0}, {{1, 0}, {}}, {{.125, 0}, {}}}};
    std::array<Motion, 4> motions{};
    for (std::size_t i = 0; i < motions.size(); ++i)
        motions[i].point = {i};
    const auto x = xyz(.625, .375, 0);
    ScatterInput input{plate.bound,   {0},       FreePoint{x}, {.75, 0},
                       traces,        strengths, motions,      xyz(.5, .125, .25),
                       FixedRadius{}, {},        {},           MappedStation{face, 10000}};
    const auto cost = plan_p1(2, 0, 2);
    REQUIRE(cost);
    FixedScatterTerms table;
    table.prepare(*cost, 2, 0, 0, 1);
    auto save = FixedScatterTerms::Cursor(table);
    REQUIRE(save.read_only().scatter(input, budget.scatter, {}));
    const auto initial = save.scatter(input, budget.scatter, {});
    REQUIRE(initial);
    const auto get = [&]() {
        return FixedScatterTerms::Cursor(std::as_const(table)).scatter(input, budget.scatter, {});
    };
    strengths[0].direction.real = {-.5, 0x1p-62};
    input.free_direction = xyz(-.125, .25, .5);
    const auto cached = get();
    REQUIRE(cached);
    REQUIRE(cached->usage.steps == 0);
    const auto exact = scatter_p1(input, budget.scatter);
    REQUIRE(exact);
    for (std::size_t k = 0; k < 3; ++k) {
        auto a = cached->jvp[k].real, b = exact->jvp[k].real;
        REQUIRE(a.center.hi == b.center.hi);
        REQUIRE(a.center.lo == b.center.lo);
        REQUIRE(a.radius == b.radius);
        REQUIRE(a.exponent == b.exponent);
    }
    input.station->probe_steps = 0;
    REQUIRE_FALSE(get());
    input.station->probe_steps = 10000;
    input.station->face = {99};
    REQUIRE_FALSE(get());
    input.station->face = face;
    for (std::size_t k = 0; k < 2; ++k) {
        auto moved = x;
        moved[k].lo = 0x1p-62;
        input.source = FreePoint{moved};
        const auto different = get();
        REQUIRE(different);
        REQUIRE(different->usage.steps > 0);
    }
    input.source = FreePoint{xyz(.625, .375, .01)};
    const auto detached = get();
    REQUIRE(detached);
    REQUIRE(detached->usage.steps > 0);
    table.prepare(*cost, 2, 1, 0, 1);
    input.source = FreePoint{x};
    REQUIRE(FixedScatterTerms::Cursor(table).scatter(input, budget.scatter, {}));
    const auto shortfall = get();
    REQUIRE(shortfall);
    REQUIRE(shortfall->usage.steps > 0);
}
TEST_CASE("An implicit fixed window reuses only its own checked circulation factor",
          "[aero][UW-D08][J1-D04][J1-D05]") {
    Problem p(0., 2, Transport::Free, true);
    // Remove the two expired nodes from the trial, not the parent.
    p.positions.erase(p.positions.begin(), p.positions.begin() + 2);
    p.dp.erase(p.dp.begin(), p.dp.begin() + 2);
    auto x = p.input();
    x.window = FixedAge{1};
    auto d = p.direction();
    FixedTangentPoint point;
    const auto apply = [&](UnsteadyLimits bounds = cap, std::stop_token token = {}) {
        return linearize_unsteady(x, d, bounds, 10., token, &point);
    };
    const auto first = apply();
    REQUIRE(first);
    const auto& value = first->value;
    // The PG grid rebuilds equivalent owners at each directional call.
    const Problem other(0., 2, Transport::Free, false);
    x.bound = other.bound;
    x.mapping = other.mapping;
    d.mapping = x.mapping;
    d.wind = xyz(-.25, .5, .375);
    const auto fresh = linearize_unsteady(x, d, cap, 10.);
    REQUIRE(fresh);
    const auto next = apply();
    REQUIRE(next);
    REQUIRE(next->value.candidate == value.candidate);
    REQUIRE(next->value.mapping == x.mapping);
    REQUIRE(next->value.usage.reservation == fresh->value.usage.reservation);
    const auto& used = next->value.usage;
    REQUIRE(used.steps == 0);
    REQUIRE(used.contour_calls + used.analytic_calls + used.gauss_calls == 0);
    REQUIRE(next->value.usage.steps < fresh->value.usage.steps);
    REQUIRE(Samples(*next).data == Samples(*fresh).data);
    REQUIRE(Samples(next->value, 0).data == Samples(fresh->value, 0).data);
    REQUIRE(Samples(*next).data != Samples(*first).data);
    // A changed grant invalidates the previous operator. A replacement
    // cannot overlap the old table under one owner reservation.
    {
        FixedTangentPoint limited = point;
        auto granted = [&](UnsteadyLimits grant) {
            return linearize_unsteady(x, d, grant, 10., {}, &limited);
        };
        auto limits = cap;
        limits.fixed_replay_bytes = 0;
        const auto reset = granted(limits);
        REQUIRE(reset);
        REQUIRE(reset->value.candidate != value.candidate);
        const auto disabled = granted(limits);
        REQUIRE(disabled);
        REQUIRE(disabled->value.usage.steps > 0);
        REQUIRE(Samples(*disabled).data == Samples(*fresh).data);
        limits.fixed_replay_bytes = value.usage.reservation.result_bytes;
        REQUIRE(granted(limits));
        const auto changed_owner = granted(limits);
        REQUIRE(changed_owner);
        REQUIRE(changed_owner->value.usage.steps > 0);
        REQUIRE(Samples(*changed_owner).data == Samples(*fresh).data);
        FixedTangentPoint clean;
        REQUIRE(linearize_unsteady(x, d, limits, 10., {}, &clean));
        const auto replay = linearize_unsteady(x, d, limits, 10., {}, &clean);
        REQUIRE(replay);
        REQUIRE(replay->value.usage.steps == 0);
        REQUIRE(Samples(*replay).data == Samples(*fresh).data);
    }
    auto low = cap;
    low.growth.scatter.local.budget = P1Limits{value.usage.reservation, Admission::Estimate};
    --low.growth.scatter.local.budget->capacity.steps;
    const auto over = apply(low);
    REQUIRE_FALSE(over);
    REQUIRE(over.error().code == Code::ResourceExceeded);
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = apply(cap, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    const auto again = apply();
    REQUIRE(again);
    REQUIRE(again->value.candidate == value.candidate);
    // Mutating the borrowed array in place must invalidate the old LU.
    p.positions.front().position[2].lo = 0x1p-60;
    const auto moved = apply();
    REQUIRE(moved);
    REQUIRE(moved->value.candidate != value.candidate);
    const auto reference = linearize_unsteady(x, d, cap, 10.);
    REQUIRE(reference);
    REQUIRE(Samples(*moved).data == Samples(*reference).data);
    REQUIRE(moved->value.usage.steps == reference->value.usage.steps);
    p.station.surface_velocity[0].lo = 0x1p-61;
    const auto changed = apply();
    REQUIRE(changed);
    REQUIRE(changed->value.candidate != moved->value.candidate);
    x.origin[0].lo = 0x1p-62;
    const auto translated = apply();
    REQUIRE(translated);
    REQUIRE(translated->value.candidate != changed->value.candidate);
    // Only the low word of a DOF changes on a new but identical grid.
    const Plate rebuilt(flat());
    auto motion = other.mapping->motion();
    std::vector<Dof> dofs(motion.dofs.begin(), motion.dofs.end());
    dofs.front().velocity.lo = 0x1p-63;
    motion.dofs = dofs;
    motion.assertions = {};
    const auto updated = Kinematics::check(rebuilt.top, motion);
    REQUIRE(updated);
    x.bound = rebuilt.bound;
    x.mapping = *updated;
    d.mapping = x.mapping;
    const auto remapped = apply();
    REQUIRE(remapped);
    REQUIRE(remapped->value.candidate != translated->value.candidate);
    ++x.window->intervals;
    REQUIRE_FALSE(apply());
    --x.window->intervals;
    const auto retry = apply();
    REQUIRE(retry);
    REQUIRE(retry->value.candidate == remapped->value.candidate);
}

TEST_CASE("Explicit fixed-window columns share only a matching primal reservation",
          "[aero][UW-D08][J1-D04][J1-D05]") {
    Problem p(0., 2, Transport::Free, true);
    p.positions.erase(p.positions.begin(), p.positions.begin() + 2);
    p.dp.erase(p.dp.begin(), p.dp.begin() + 2);
    auto x = p.input();
    x.window = FixedAge{1};
    auto d = p.direction();
    FixedTangentPoint point;
    const auto apply = [&]() { return linearize_unsteady(x, d, cap, 10., {}, &point); };
    auto implicit = apply();
    REQUIRE(implicit);
    std::array<CirculationVariation, 1> dg{{{face, {0., 0.}}}};
    d.circulation = std::span<const CirculationVariation>(dg);
    const auto first = apply();
    REQUIRE(first);
    REQUIRE(first->value.candidate != implicit->value.candidate);
    REQUIRE_FALSE(first->value.usage.reservation == implicit->value.usage.reservation);
    dg[0].delta = {1., 0x1p-60};
    const auto fresh = linearize_unsteady(x, d, cap, 10.);
    REQUIRE(fresh);
    const auto next = apply();
    REQUIRE(next);
    REQUIRE(next->value.candidate == first->value.candidate);
    REQUIRE(next->value.usage.reservation == fresh->value.usage.reservation);
    REQUIRE(next->value.usage.steps < fresh->value.usage.steps);
    const auto& used = next->value.usage;
    REQUIRE(used.steps == 0);
    REQUIRE(used.contour_calls + used.analytic_calls + used.gauss_calls == 0);
    REQUIRE(Samples(*next).data != Samples(*first).data);
    REQUIRE(Samples(*next).data == Samples(*fresh).data);
    REQUIRE(Samples(next->value, 0).data == Samples(fresh->value, 0).data);
    auto equal = [](const P1Enclosure& a, const P1Enclosure& b) {
        auto bits = [](double y) { return std::bit_cast<std::uint64_t>(y); };
        REQUIRE(bits(a.center.hi) == bits(b.center.hi));
        REQUIRE(bits(a.center.lo) == bits(b.center.lo));
        REQUIRE(bits(a.radius) == bits(b.radius));
        REQUIRE(a.exponent == b.exponent);
    };
    equal(next->rows.at(0).equation.residual, fresh->rows.at(0).equation.residual);
    equal(next->rows.at(0).rate, fresh->rows.at(0).rate);
    REQUIRE(next->transport.size() == fresh->transport.size());
    REQUIRE_FALSE(next->transport.empty());
    for (std::size_t i = 0; i < next->transport.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            equal(next->transport[i].residual[k], fresh->transport[i].residual[k]);
    REQUIRE(next->generalized.size() == fresh->generalized.size());
    for (std::size_t i = 0; i < next->generalized.size(); ++i)
        equal(next->generalized[i].force, fresh->generalized[i].force);
    auto low = cap;
    low.growth.scatter.local.budget = P1Limits{first->value.usage.reservation, Admission::Estimate};
    --low.growth.scatter.local.budget->capacity.steps;
    const auto denied = linearize_unsteady(x, d, low, 10., {}, &point);
    REQUIRE_FALSE(denied);
    REQUIRE(denied.error().code == Code::ResourceExceeded);
    const auto retry = apply();
    REQUIRE(retry);
    REQUIRE(retry->value.candidate == first->value.candidate);
    d.circulation = EliminateCirculation{};
    const auto resumed = apply();
    REQUIRE(resumed);
    REQUIRE(resumed->value.candidate != first->value.candidate);
    REQUIRE(resumed->value.usage.steps == implicit->value.usage.steps);
    REQUIRE(Samples(*resumed).data == Samples(*implicit).data);
}
// Independently integrate the doublet density in a frame rotated by t
// about -y. The normal component of its field is invariant under rotation.
// The free-stream term contributes -(2-.5) and the station rate contributes
// -.25 to the derivative. Only the field needs numerical differentiation.
template <unsigned N>
double normal_reference(double h) {
    const auto field = [](double t) {
        const auto chord = 1 + .5 * t, tail = 2 - .25 * t;
        const Vec p(.625 * chord, .375, 0);
        auto strip = [&](double x, double y, double front, double rear) {
            const Vec a(x, 0, 0), b(x, 1, 0), c(y, 1, 0), d(y, 0, 0);
            return (integral<N>(p, a, c, b, front, rear, front) +
                    integral<N>(p, a, d, c, front, rear, rear))
                .z();
        };
        const auto g = .5 - .125 * t;
        return strip(0, chord, g, g) + strip(chord, tail, g, .25 + .375 * t);
    };
    return -1.75 + (8 * (field(h) - field(-h)) - (field(2 * h) - field(-2 * h))) / (12 * h);
}
TEST_CASE("Stored normal rows keep bound and released strengths without another solve",
          "[aero][UW-D03][UW-D06][J1-D05]") {
    const Problem p(0., 2, Transport::Free, true);
    const auto& w = p.parent;
    const Station s{face, xyz(.625, .375, 0), xyz(1, 0, 0), xyz(0, 1, 0), xyz(.5, 0, 0)};
    Station ds{face, xyz(.3125, 0, .625), xyz(.5, 0, 1), {}, xyz(0, 0, .25)};
    auto bound = p.old_points;
    for (auto& x : bound)
        x.direction = x.point.value < 2 ? Position{} : xyz(.5, 0, 1);
    std::vector<MaterialPosition> material;
    for (const auto& r : w->rows())
        material.push_back({r.id, xyz(-.25, 0, 2)});
    std::ranges::reverse(material);
    auto released = p.old_bands;
    released.at(0).mu = {.375, 0};
    auto gamma = p.gamma;
    const NormalDirection d{bound, material, released, gamma, {&ds, 1}};
    const auto run = [&](UnsteadyLimits l = cap, std::stop_token token = {}) {
        return normal_tangent(w, w->wind(), {&s, 1}, d, l, token);
    };
    const auto check = run();
    if (!check)
        FAIL(check.error().operation.data() << " " << static_cast<int>(check.error().code));
    REQUIRE(check->rows.size() == 1);
    const auto& row = check->rows[0];
    REQUIRE(row.face == face);
    REQUIRE(row.circulation.hi == -.125);
    REQUIRE(center(row.normal[0]) == -1);
    const auto reference = normal_reference<48>(0x1p-11);
    REQUIRE(std::abs(reference - normal_reference<32>(0x1p-10)) < 1e-11);
    REQUIRE(std::abs(reference) > 1.);
    REQUIRE(std::abs(center(row.residual) - reference) < 1e-10);
    REQUIRE(row.residual.radius > 0);
    REQUIRE(check->usage.steps > 0);
    REQUIRE(check->usage.steps <= check->usage.reservation.steps);
    const auto expected = plan_p1(2, 2, 1);
    REQUIRE(expected);
    REQUIRE(check->usage.reservation == *expected);
    auto reject = [](const auto& r, Code c) {
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == c);
    };
    auto limited = cap;
    limited.growth.scatter.local.budget = P1Limits{*expected, Admission::Estimate};
    --limited.growth.scatter.local.budget->capacity.steps;
    reject(run(limited), Code::ResourceExceeded);
    limited = cap;
    limited.output_width = 0;
    reject(run(limited), Code::PrecisionUnresolved);
    limited = cap;
    limited.growth.material_points = 1;
    reject(run(limited), Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    reject(run(cap, stop.get_token()), Code::Cancelled);
    reject(normal_tangent(w, {}, {&s, 1}, d, cap), Code::StaleGeneration);
    ++material.front().id.epoch.value;
    reject(run(), Code::InvalidInput);
    --material.front().id.epoch.value;
    ++released.front().epoch.value;
    reject(run(), Code::InvalidInput);
    --released.front().epoch.value;
    ds.face = {7};
    reject(run(), Code::InvalidInput);
    ds.face = face;
    // With zero geometry motion isolate a low-word dGamma: its influence
    // includes the attached trace but no released strength.
    for (auto& x : bound)
        x.direction = {};
    for (auto& x : material)
        x.position = {};
    released.front().mu = {};
    ds = {face, {}, {}, {}, {}};
    gamma.front().delta = {0, 0x1p-65};
    const auto small = run();
    REQUIRE(small);
    const auto loc = to_vec(s.location);
    const auto unit = (panel<48>(loc, 0, 1, 1) + panel<48>(loc, 1, 1, 0)).z();
    REQUIRE(std::abs(unit) > 1e-4);
    REQUIRE(std::abs(center(small->rows[0].residual) * 0x1p65 - unit) < 1e-10);
}
TEST_CASE("A reversed trailing column induces the other wing through the same P1 trace",
          "[aero][UW-D03][UW-D06][J1-D04]") {
    Wing w;
    std::vector<BoundStrength> g;
    std::vector<BoundMotion> dx;
    std::vector<Station> stations, ds;
    std::vector<MaterialPosition> x, dp;
    std::vector<InitialRate> seed_rate;
    std::vector<CirculationVariation> dg;
    for (Ord i : {0u, 1u}) {
        const auto shift = Vec(0, i ? 3. : 0., 0);
        const FaceId f{20 + i};
        auto id = [&](Ord j) { return PointId{10 * i + j}; };
        for (Ord j = 0; j < 4; ++j) {
            const auto p = pack(flat()[j] + shift);
            w.points.push_back({id(j), {7}, 1, p, p});
            dx.push_back({id(j), {}, {}});
            if (j >= 2) {
                const Material key{id(j), {0}};
                x.push_back({key, pack(flat()[j] + shift + Vec(1, 0, 0))});
                dp.push_back({key, {}});
            }
        }
        const Quad q{{FacetId{2 * f.value}, FacetId{2 * f.value + 1}},
                     {id(0), id(1), id(2), id(3)},
                     {w.edge(id(0), id(1)), w.edge(id(1), id(2)), w.edge(id(2), id(3)),
                      w.edge(id(3), id(0))},
                     w.edge(id(0), id(2))};
        w.faces.push_back({f, Bound{}, q});
        w.te.push_back({q.boundary[2].id, i ? -1 : 1});
        g.push_back({f, {}});
        seed_rate.push_back({f, {}});
        dg.push_back({f, {i ? 0. : 1., 0}});
        ds.push_back({f, {}, {}, {}, {}});
        stations.push_back({f, pack(shift + Vec(.625, .5, 0)), xyz(1, 0, 0), xyz(0, 1, 0), {}});
    }
    w.prepare();
    const auto m = model();
    const auto u = xyz(1, 0, 0);
    const auto parent =
        value(WakeGrowth::start(m, {w.contact, g, u, {0}, m.id, m.input_revision}, budget));
    const UnsteadyInput input{parent, w.contact, w.mapping,        stations, x,  seed_rate,
                              {1},    m.id,      m.input_revision, u,        {}, 1.};
    const UnsteadyDirection d{parent,
                              w.mapping,
                              FixedHistory{},
                              dx,
                              {},
                              {},
                              ds,
                              dp,
                              seed_rate,
                              {},
                              {},
                              {},
                              {},
                              std::span<const CirculationVariation>(dg)};
    auto settings = cap;
    settings.max_panels = 2;
    const auto result = linearize_unsteady(input, d, settings, 10.);
    REQUIRE(result);
    REQUIRE(result->bands.size() == 4);
    std::vector<Motion> motion;
    for (const auto& node : dx)
        motion.push_back({node.point, {}});
    std::vector<BandVariation> released;
    for (const auto& band : result->value.candidate->bands())
        if (band.epoch != result->value.candidate->material_epoch())
            released.push_back({band.trailing, band.epoch, {}});
    std::ranges::reverse(stations);
    const auto stored = normal_tangent(result->value.candidate, u, stations,
                                       {motion, dp, released, dg, ds}, settings);
    REQUIRE(stored);
    REQUIRE(stored->rows.size() == 2);
    std::ranges::reverse(stations);
    REQUIRE(result->bands.at(2).mu.hi == -1.);
    REQUIRE(result->rows.size() == 2);
    for (Ord i : {0u, 1u}) {
        const auto p = to_vec(stations[i].location);
        const Vec influence = panel<32>(p, 0, 1, 1) + panel<32>(p, 1, 1, 0);
        const Vec refined = panel<48>(p, 0, 1, 1) + panel<48>(p, 1, 1, 0);
        REQUIRE((refined - influence).norm() < 1e-12);
        REQUIRE(std::abs(influence.z()) > 1e-4);
        REQUIRE(stored->rows[1 - i].face == stations[i].face);
        REQUIRE(std::abs(center(stored->rows[1 - i].residual) - influence.z()) < 1e-10);
        REQUIRE(std::abs(center(result->rows[i].equation.residual) - influence.z()) < 1e-10);
    }
}
} // namespace
