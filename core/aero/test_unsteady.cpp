#include "aero/test_wake_support.hpp"
#include "aero/unsteady.hpp"
#include "aero/wake_history.hpp"

#include <bit>

namespace {
using namespace uvlas::aero::wake_test;
void identical(const P1Enclosure& a, const P1Enclosure& b) {
    using U = std::uint64_t;
    REQUIRE(std::bit_cast<U>(a.center.hi) == std::bit_cast<U>(b.center.hi));
    REQUIRE(std::bit_cast<U>(a.center.lo) == std::bit_cast<U>(b.center.lo));
    REQUIRE(std::bit_cast<U>(a.radius) == std::bit_cast<U>(b.radius));
    REQUIRE(a.exponent == b.exponent);
}

constexpr UnsteadyLimits cap{budget, 4, 10000, 1e-12, 10., 1e-15};
constexpr double density = 1.375;
constexpr double h = .5;
const Position origin = xyz(.25, -.875, .125);

double coefficient(Ord t, Ord w, Ord j) {
    return strength(t, w, j) + (t == 2 ? (w ? .125 : -.0625) : 0.);
}
double gamma_at(Ord t, Ord w, Ord j) {
    return coefficient(t, w, j) / h;
}
double initial(Ord w, Ord j) {
    return .375 + .625 * static_cast<double>(j) - .875 * static_cast<double>(w);
}
double rate(Ord t, Ord w, Ord j) {
    const double old = gamma_at(t - 1, w, j);
    const double prior = t == 1 ? old - h * initial(w, j) : gamma_at(t - 2, w, j);
    return (3 * gamma_at(t, w, j) - 4 * old + prior) / (2 * h);
}
Position pack(Vec x) {
    return xyz(x.x(), x.y(), x.z());
}
Vec flow(Ord t, Vec p) {
    const Vec u = field<32>(p, t, {}, coefficient) / h;
    REQUIRE((u - field<48>(p, t, {}, coefficient) / h).norm() < 1e-11);
    return u;
}
WakeGrowth::Owner seed(Transport mode) {
    auto m = model(mode);
    m.step = {h, 0};
    Frame f(0);
    for (auto& g : f.gamma)
        g.gamma.hi /= h;
    auto start = f.input();
    start.wind = pack(to_vec(wind(0)) / h);
    return value(WakeGrowth::start(m, start, budget));
}
// Manufacture exact nonpenetration by prescribing the normal velocity
// from a separate 2D integral. A span-affine z rate matches both samples
// while the in-plane velocities remain independent of the fluid.
struct Sample {
    Frame frame;
    Topology::Owner top;
    Contact::Owner bound;
    Kinematics::Owner mapping;
    std::map<PointId, Vec> x, v;
    std::vector<Station> stations;
    std::vector<InitialRate> rates;
    std::vector<MaterialPosition> material_points;
    explicit Sample(Ord t) : frame(t), material_points(proposal(t)) {
        auto raw = frame.bound->topology().input();
        auto built = Topology::build(raw);
        REQUIRE(built);
        top = *built;
        auto checked = Contact::check(top, budget.geometry);
        REQUIRE(checked);
        bound = *checked;
        for (const auto& p : raw.points)
            x.emplace(p.id, to_vec(p.current));
        for (Ord w : {0u, 1u}) {
            std::array<double, 2> z{};
            for (Ord j : {0u, 1u}) {
                const FaceId f{10 * w + j};
                const auto a = x.at(node(w, 0, j)), d = x.at(node(w, 1, j)),
                           c = x.at(node(w, 1, j + 1));
                const Vec chord = d - a, span = c - d, location = a + .625 * chord + .5 * span;
                const Vec air = flow(t, location);
                z[j] = air.z() - chord.z() * (air.x() - .125) - span.z() * (air.y() + .0625);
                stations.push_back(
                    {f, pack(location), pack(chord), pack(span), xyz(.125, -.0625, z[j])});
                if (t == 1)
                    rates.push_back({f, {initial(w, j), 0}});
            }
            for (Ord i : {0u, 1u})
                for (Ord j : {0u, 1u, 2u})
                    v.emplace(
                        node(w, i, j),
                        Vec(.125, -.0625, z[0] + (static_cast<double>(j) - .5) * (z[1] - z[0])));
        }
        std::ranges::reverse(stations);
        std::ranges::reverse(rates);
        std::vector<Dof> dofs{{{47}, {17}, {15}, 0, {.5, 0}}};
        std::vector<Index> offsets{0};
        std::vector<Derivative> entries;
        std::vector<Position> explicit_rates;
        for (const auto& p : raw.points) {
            explicit_rates.push_back(xyz(.125, -.0625, 0));
            const auto k = static_cast<Index>(entries.size());
            entries.push_back({{47}, {2 * v.at(p.id).z(), 0}});
            offsets.insert(offsets.end(), {k, k, k + 1});
        }
        auto kin = Kinematics::check(top, {dofs, offsets, entries, explicit_rates});
        REQUIRE(kin);
        mapping = *kin;
    }
    UnsteadyInput input(WakeGrowth::Owner parent) const {
        return {std::move(parent),
                bound,
                mapping,
                stations,
                material_points,
                rates,
                {frame.step},
                {17},
                11,
                pack(to_vec(wind(frame.step)) / h),
                origin,
                density};
    }
};
UnsteadySolution solved(const UnsteadyInput& input) {
    auto s = solve_unsteady(input, cap);
    if (!s)
        FAIL("endpoint " << static_cast<int>(s.error().code) << " " << s.error().operation.data());
    return std::move(*s);
}
void check_rows(const UnsteadySolution& s, Ord t) {
    REQUIRE(s.rows.size() == 4);
    // One matrix pass, one verification pass and one midpoint call per
    // load edge. A prescribed wake adds no material velocity queries.
    auto calls = 2 * s.rows.size() + s.edges.size();
    if (s.candidate->model().transport == Transport::Free)
        calls += 2 * (s.candidate->rows().size() + s.mapping->topology().attached().size());
    const auto bound = s.mapping->topology().facets().size();
    const auto wake = s.candidate->geometry()->topology().facets().size() - bound;
    const auto plan = plan_p1(bound, wake, calls);
    REQUIRE(plan);
    REQUIRE(s.usage.reservation == *plan);
    REQUIRE(s.usage.contour_calls == calls * bound);
    REQUIRE(s.usage.analytic_calls + s.usage.gauss_calls == calls * wake);
    for (const auto& row : s.rows) {
        const auto f = row.equation.station.face.value;
        CAPTURE(t, f, row.equation.circulation);
        REQUIRE(std::abs(row.equation.circulation - gamma_at(t, f / 10, f % 10)) < 1e-10);
        REQUIRE(std::abs(center(row.equation.residual)) < 1e-11);
        REQUIRE(std::abs(center(row.rate) - rate(t, f / 10, f % 10)) < 1e-10);
    }
}
Vec read(const EnclosedVector& v) {
    return {center(v[0]), center(v[1]), center(v[2])};
}
void check_vector(const EnclosedVector& v, Vec expected) {
    const auto actual = read(v);
    CAPTURE(actual.transpose(), expected.transpose());
    REQUIRE((actual - expected).norm() < 1e-9);
}
void check_loads(const UnsteadySolution& s, const Sample& sample) {
    const auto t = sample.frame.step;
    const auto& x = sample.x;
    const auto& v = sample.v;
    std::map<PointId, Vec> nodal;
    for (const auto& [id, _] : x)
        nodal.emplace(id, Vec::Zero());
    std::map<std::pair<PointId, PointId>, double> lines;
    auto edge = [&](PointId a, PointId b, double g) { lines[std::minmax(a, b)] += a < b ? g : -g; };
    REQUIRE(s.triangles.size() == 8);
    REQUIRE(s.edges.size() == 10);
    REQUIRE(s.vertices.size() == 12);
    for (Ord w : {0u, 1u})
        for (Ord j : {0u, 1u}) {
            const auto a = node(w, 0, j), b = node(w, 0, j + 1), c = node(w, 1, j + 1),
                       d = node(w, 1, j);
            const auto g = gamma_at(t, w, j);
            edge(a, b, g);
            edge(b, c, g);
            edge(d, a, g);
            auto triangle = [&](Ord child, PointId p, PointId q) {
                const auto f = 10 * w + j;
                const auto item = std::ranges::find(s.triangles, FacetId{2 * f + child},
                                                    &NoncirculatoryLoad::facet);
                REQUIRE(item != s.triangles.end());
                REQUIRE(item->face.value == f);
                const Vec area = .5 * (x.at(p) - x.at(a)).cross(x.at(q) - x.at(a));
                const Vec force = density * rate(t, w, j) * area;
                check_vector(item->area, area);
                check_vector(item->location, (x.at(a) + x.at(p) + x.at(q)) / 3.);
                check_vector(item->force, force);
                for (auto id : {a, p, q})
                    nodal.at(id) += force / 3.;
            };
            triangle(0, c, b);
            triangle(1, d, c);
        }
    for (const auto& e : s.edges) {
        const auto a = e.load.first, b = e.load.last;
        const Vec p = .5 * (x.at(a) + x.at(b)), u = flow(t, p);
        const auto it = lines.find({a, b});
        REQUIRE(it != lines.end());
        const Vec relative = u - .5 * (v.at(a) + v.at(b));
        const Vec force = density * it->second * relative.cross(x.at(b) - x.at(a));
        check_vector(e.location, p);
        check_vector(e.load.induced, u - to_vec(wind(t)) / h);
        check_vector(e.load.force, force);
        nodal.at(a) += .5 * force;
        nodal.at(b) += .5 * force;
        lines.erase(it);
    }
    REQUIRE(lines.empty());
    Vec total = Vec::Zero(), moment = Vec::Zero();
    double power = 0, work = 0, explicit_power = 0;
    for (const auto& [id, f] : nodal) {
        const auto it = std::ranges::find(s.vertices, id, &VertexLoad::point);
        REQUIRE(it != s.vertices.end());
        check_vector(it->force, f);
        total += f;
        moment += (x.at(id) - to_vec(origin)).cross(f);
        power += v.at(id).dot(f);
        work += 2 * v.at(id).z() * f.z();
        explicit_power += .125 * f.x() - .0625 * f.y();
    }
    check_vector(s.force, total);
    check_vector(s.moment, moment);
    REQUIRE(std::abs(center(s.power) - power) < 1e-9);
    REQUIRE(std::abs(center(s.explicit_power) - explicit_power) < 1e-9);
    REQUIRE(s.generalized.size() == 1);
    REQUIRE(s.generalized[0].coordinate.value == 47);
    REQUIRE(std::abs(center(s.generalized[0].force) - work) < 1e-9);
}
TEST_CASE("Two wings solve simultaneous circulation on a growing material wake",
          "[aero][IO4-06][UW-D03][UW-D05][UW-D06][J1-D01][J1-D03]") {
    auto start = seed(Transport::Prescribed);
    Sample a(1), b(2);
    const auto first = solved(a.input(start));
    check_rows(first, 1);
    check_loads(first, a);
    const auto second = solved(b.input(first.candidate));
    check_rows(second, 2);
    check_loads(second, b);
    constexpr WakeHistoryLimits hist{1000000, cap.growth};
    auto saved = save_wake_history(*first.candidate, {7}, hist);
    REQUIRE(saved);
    auto restored =
        value(restore_wake_history({first.candidate->model(), {1}, {7}}, a.bound, *saved, hist));
    const auto replay = solved(b.input(restored));
    check_rows(replay, 2);
    check_loads(replay, b);
    for (Ord i = 0; i < 3; ++i) {
        identical(replay.force[i], second.force[i]);
        identical(replay.moment[i], second.moment[i]);
    }
    identical(replay.power, second.power);
    for (Ord i = 0; i < 4; ++i) {
        identical(replay.rows[i].rate, second.rows[i].rate);
        REQUIRE(replay.rows[i].equation.circulation == second.rows[i].equation.circulation);
    }
}
TEST_CASE("Solved circulation drives endpoint free velocities and a rejected step is retryable",
          "[aero][UW-D03][UW-D04][UW-D08][J1-D01]") {
    const auto start = seed(Transport::Free);
    Sample a(1);
    const auto original = a.input(start);
    auto rejected = [&](UnsteadyInput in, UnsteadyLimits limits_in, Code reason) {
        const auto r = solve_unsteady(in, limits_in);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == reason);
        REQUIRE(start->rows().empty());
    };
    auto absent = original;
    absent.initial = {};
    rejected(absent, cap, Code::InvalidInput);
    auto stale = original;
    stale.input_revision++;
    rejected(stale, cap, Code::StaleGeneration);
    auto small = cap;
    small.max_panels = 3;
    rejected(original, small, Code::ResourceExceeded);
    std::stop_source source;
    source.request_stop();
    const auto cancelled = solve_unsteady(original, cap, source.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    auto crossed = a.stations;
    crossed.front().location = material(1, 0, 1, 2);
    auto off = original;
    off.stations = crossed;
    rejected(off, cap, Code::GeometryInvalid);
    const auto retry = solved(original);
    check_rows(retry, 1);
    REQUIRE_FALSE(retry.candidate->transport_converged());
    REQUIRE(retry.candidate->rows().size() == 6);
    for (Ord w : {0u, 1u})
        for (Ord j : {0u, 1u, 2u}) {
            const auto& row = retry.candidate->rows()[3 * w + j];
            const Vec old = to_vec(grid(0, w, 1, j)), now = to_vec(material(1, 0, w, j));
            const Vec u = flow(1, now);
            check_vector(row.velocity, u);
            check_vector(row.residual, now - old - .5 * h * (flow(0, old) + u));
        }
    auto low = cap;
    low.growth.scatter.local.budget = P1Limits{retry.usage.reservation, Admission::Estimate};
    low.growth.scatter.local.budget->capacity.steps--;
    rejected(original, low, Code::ResourceExceeded);
}
} // namespace
