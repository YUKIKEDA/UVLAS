// Linux, one process per scenario. Whole operator stages, no timing gates.
#include "aero/wake.hpp"
#include "aero/wing.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>
#include <sys/resource.h>

namespace {
using namespace uvlas::aero;
using namespace uvlas::aero::detail;
using uvlas::numeric::WordPair;
using Clock = std::chrono::steady_clock;
constexpr double h = 1. / 512;
constexpr WordPair radius{.002, 0};
constexpr double rad = std::numbers::pi / 180.;
constexpr GrowthLimits limits{
    304,
    {898'837'600, 5'000'000},
    {{P1Precision::TwoWord, 1e-20, 1e-18}, 1e-16, 1e-16, 1e-16, 1e-16, 1e-16},
    1e-15,
    1e-15,
    1e-15,
    1e-11,
    1e-11};
Position xyz(double x, double y, double z) {
    return {{{x, 0}, {y, 0}, {z, 0}}};
}
const auto wind = xyz(20 * std::cos(3 * rad), 0, 20 * std::sin(3 * rad));
template <class T>
T take(uvlas::numeric::Result<T> v) {
    if (!v)
        throw v.error();
    return std::move(*v);
}
void require(bool ok) {
    if (!ok)
        throw std::runtime_error("unexpected benchmark data");
}
double center(P1Enclosure x) {
    const double value = std::ldexp(x.center.hi + x.center.lo, x.exponent);
    require(std::isfinite(value));
    return value;
}
struct Stage {
    Clock::time_point start = Clock::now();
    std::clock_t cpu = std::clock();
    void write(const char* label) const {
        const auto finish = std::clock();
        const auto elapsed = std::chrono::duration<double>(Clock::now() - start);
        rusage usage{};
        require(getrusage(RUSAGE_SELF, &usage) == 0);
        std::ifstream in("/proc/self/status");
        std::string name;
        long rss = 0;
        while (in >> name) {
            if (name == "VmRSS:") {
                in >> rss;
                break;
            }
            std::getline(in, name);
        }
        require(rss > 0);
        std::cout << "stage," << label << ',' << elapsed.count() << ','
                  << static_cast<double>(finish - cpu) / CLOCKS_PER_SEC << ',' << rss << ','
                  << usage.ru_maxrss << std::endl;
    }
};
// P-CURVED-BOX reference graph. y is the physical span coordinate.
// eta is the chord fraction. Evaluate the graph separately at quarter
// nodes and three-quarter collocation points, including both tangents.
struct Skin {
    unsigned nx, ny;
    double span, root, taper, sweep, x0, z0, rise, camber;
    Station sample(FaceId face, double eta, double y) const {
        const double chord = root - taper * y;
        const double slope = std::tan(sweep * rad);
        const double a = eta * chord;
        return {face,
                xyz(x0 + y * slope + a, y, z0 + rise * y + camber * a * (chord - a)),
                xyz(chord, 0, camber * chord * (chord - 2 * a)),
                xyz(slope - eta * taper, 1, rise - 2 * camber * a * taper * (1 - eta)),
                {}};
    }
};
struct Mesh {
    std::vector<Point> points;
    std::vector<Face> faces;
    std::vector<Edge> edges;
    std::vector<DirectedEdge> trailing;
    std::vector<Station> stations;
    std::map<std::pair<PointId, PointId>, EdgeId> ids;
    DirectedEdge edge(PointId a, PointId b) {
        const auto pair = std::minmax(a, b);
        const auto [it, added] = ids.emplace(pair, EdgeId{edges.size()});
        if (added)
            edges.push_back({it->second, pair.first, pair.second});
        return {it->second, a < b ? 1 : -1};
    }
    void skin(Skin s) {
        const auto first = points.size();
        auto id = [&](unsigned i, unsigned j) { return PointId{first + i * (s.ny + 1) + j}; };
        for (unsigned i = 0; i <= s.nx; ++i) {
            const double eta = i == s.nx ? 1. : (i + .25) / s.nx;
            for (unsigned j = 0; j <= s.ny; ++j) {
                const auto p = s.sample({}, eta, s.span * j / s.ny).location;
                points.push_back({id(i, j), {1}, 1, p, p});
            }
        }
        for (unsigned i = 0; i < s.nx; ++i)
            for (unsigned j = 0; j < s.ny; ++j) {
                const auto a = id(i, j), b = id(i, j + 1), c = id(i + 1, j + 1), d = id(i + 1, j);
                const FaceId face{faces.size()};
                const Quad q{{FacetId{2 * face.value}, FacetId{2 * face.value + 1}},
                             {a, b, c, d},
                             {edge(a, b), edge(b, c), edge(c, d), edge(d, a)},
                             edge(a, c)};
                faces.push_back({face, Bound{}, q});
                if (i + 1 == s.nx)
                    trailing.push_back({q.boundary[2].id, 1});
                stations.push_back(s.sample(face, (i + .75) / s.nx, s.span * (j + .5) / s.ny));
            }
    }
    Contact::Owner prepare() {
        Stage mesh;
        skin({40, 100, 1.2, .4, 1. / 6., 20, 0, 0, .04, .2});
        skin({20, 50, .5, .16, .096, 5, 1.2, .15, 0, .1});
        require(points.size() == 5212 && faces.size() == 5000 && trailing.size() == 150);
        mesh.write("mesh");
        Stage topo;
        auto top = take(Topology::build({points, edges, faces, trailing}));
        require(top->attached().size() == 152);
        topo.write("topology");
        Stage contact;
        auto checked = Contact::check(top, limits.geometry);
        if (!checked)
            throw checked.error().failure;
        contact.write("contact");
        return *checked;
    }
};
WakeGrowth::Owner sheet(Contact::Owner geometry, unsigned intervals) {
    const GrowthModel model{{11}, 1, {h, 0}, radius, Transport::Prescribed};
    WakeGrowth::Owner parent;
    for (unsigned i = 0; i <= intervals; ++i) {
        Stage stage;
        std::vector<BoundStrength> strengths;
        for (const auto& f : geometry->topology().input().faces)
            strengths.push_back(
                {f.id, {(.25 + static_cast<double>(f.id.value % 17) / 64) + i / 32., 0}});
        const BoundFrame frame{geometry, strengths, wind, {i}, {11}, 1};
        if (!i) {
            parent = take(WakeGrowth::start(model, frame, limits));
        } else {
            std::vector<MaterialPosition> proposal;
            auto add = [&](Material id, Position p) {
                for (unsigned k = 0; k < 3; ++k)
                    p[k].hi += h * wind[k].hi;
                proposal.push_back({id, p});
            };
            for (const auto& row : parent->rows())
                add(row.id, row.position);
            for (const auto& node : parent->front())
                add({node.id.point, parent->epoch()}, node.position);
            parent = take(parent->trial(frame, proposal, limits));
        }
        require(parent->transport_converged() && parent->rows().size() == i * 152 &&
                parent->geometry()->topology().facets().size() == 10000 + i * 300);
        stage.write(i == 0 ? "initial" : (i == 1 ? "birth" : "history"));
    }
    return parent;
}
void dense(const WakeGrowth& wake, const Mesh& mesh) {
    Stage prepare;
    const auto& geometry = wake.geometry();
    Topology::Owner top(geometry, &geometry->topology());
    const auto n = top->input().points.size();
    const std::vector<uvlas::numeric::Index> offsets(3 * n + 1);
    const std::vector<Position> rates(n);
    const auto map = take(Kinematics::check(top, {{}, offsets, {}, rates}));
    const WingInput x{geometry, map, mesh.stations, {}, wind, {}, radius, 1.225};
    const auto plan = take(plan_wing(x));
    const WingLimits cap{plan, Admission::Estimate, 1e-9, 20, 1e-6};
    std::cout << "plan,wing," << plan.workspace_bytes << ',' << plan.output_bytes << ','
              << plan.edge_actions << ',' << plan.dense_work << std::endl;
    prepare.write("mapping");
    Stage solve;
    auto result = solve_wing(x, cap);
    solve.write(result ? "solve_wing" : "solve_failed");
    const auto solution = take(std::move(result));
    require(solution.rows.size() == 5000 && solution.vertices.size() == 5212);
    double residual = 0;
    for (const auto& row : solution.rows)
        residual = std::max(residual, std::abs(center(row.residual)) +
                                          std::ldexp(row.residual.radius, row.residual.exponent));
    require(residual <= 2e-10);
    const auto& u = solution.usage;
    std::cout << "wing,solved," << u.queries << ',' << u.query_steps << ',' << u.edge_actions << ','
              << solution.edges.size() << ',' << residual << ',' << center(solution.force[2])
              << std::endl;
}
// With either station mode redirect stderr to a separate file. A byte
// comparison covers every result field, independent of the stage times.
void fields(const auto& common, const auto& dual) {
    auto& out = std::clog;
    out << std::hexfloat;
    const auto store = [&](const P1Enclosure& a) {
        out << a.center.hi << ' ' << a.center.lo << ' ' << a.radius << ' ' << a.exponent << '\n';
    };
    for (const auto& s : common.velocity) {
        store(s.real);
        store(s.imag);
    }
    for (const auto& s : common.jvp) {
        store(s.real);
        store(s.imag);
    }
    for (const auto& s : dual.strengths) {
        out << s.id.value << ' ';
        store(s.gradient.real);
        store(s.gradient.imag);
    }
    for (const auto& p : dual.points) {
        out << p.id.value << ' ';
        for (const auto& g : p.gradient)
            store(g);
    }
    if (dual.free_gradient)
        for (const auto& g : *dual.free_gradient)
            store(g);
    store(dual.radius_gradient);
    for (const auto& f : common.facets) {
        out << f.id.value << ' ' << static_cast<int>(f.branch) << ' ';
        for (bool flag : f.cancelled)
            out << flag;
        for (bool flag : f.midpoint_excluded)
            out << flag;
        if (f.difference) {
            for (double d : f.difference->basis)
                out << ' ' << d;
            for (const auto& p : f.difference->jacobian)
                for (double d : p)
                    out << ' ' << d;
        }
        out << '\n';
    }
    out.flush();
    require(out.good());
}
void measured(const P1Usage& u) {
    std::cout << "usage," << u.steps << ',' << u.contour_calls << ',' << u.analytic_calls << ','
              << u.gauss_calls << std::endl;
}
void sample(const WakeGrowth& wake, const Mesh& mesh, const std::string& mode) {
    const auto& top = wake.geometry()->topology();
    std::vector<uvlas::aero::detail::Motion> motion;
    for (const auto& p : top.input().points)
        motion.push_back({p.id, {}});
    const auto& target = mesh.stations.at(20 * 100 + 50);
    const auto& material = wake.rows()[50];
    const auto edge = std::get<Quad>(mesh.faces.at(target.face.value).shape).boundary[0].id;
    Source at = SourceVertex{material.vertex};
    if (mode.starts_with("station"))
        at = FreePoint{target.location};
    else if (mode == "edge")
        at = SourceEdge{edge, {.5, 0}};
    ScatterInput input{wake.geometry(),  {1},    at, radius,        wake.traces(),
                       wake.strengths(), motion, {}, FixedRadius{}, {}};
    if (mode.starts_with("station")) {
        input.station = MappedStation{target.face, 1'000'000};
        input.free_direction = Position{};
        input.dual[2].real = {1, 0};
    } else if (mode == "edge") {
        input.load_midpoint = edge;
    }
    const auto cost = take(plan_scatter_induction(input));
    std::cout << "plan,scatter," << cost.workspace_bytes << ',' << cost.result_bytes << ','
              << cost.boost_forecast << ',' << cost.steps << std::endl;
    if (mode == "station-shared") {
        input.dual = {};
        Stage timer;
        const auto all = take(scatter_p1_axes(input, limits.scatter));
        timer.write("shared");
        measured(all.usage);
        for (const auto& dual : all.dual)
            fields(all, dual);
        return;
    }
    if (mode == "station-single") {
        for (unsigned i = 0; i < 3; ++i) {
            input.dual = {};
            input.dual[i].real = {1, 0};
            Stage timer;
            const auto one = take(scatter_p1(input, limits.scatter));
            timer.write("single");
            measured(one.usage);
            fields(one, one);
        }
        return;
    }
    Stage action;
    auto result = scatter_p1(input, limits.scatter);
    action.write(result ? mode.c_str() : "scatter_failed");
    const auto value = take(std::move(result));
    const auto& use = value.usage;
    require(value.facets.size() == top.facets().size());
    require(use.contour_calls == 10000 && use.gauss_calls + use.analytic_calls == 600);
    if (mode == "edge") {
        unsigned excluded = 0;
        for (const auto& facet : value.facets)
            for (bool midpoint : facet.midpoint_excluded)
                if (midpoint)
                    ++excluded;
        require(excluded == 2);
    }
    if (mode.starts_with("station"))
        require(std::ranges::any_of(value.strengths,
                                    [](const auto& v) { return center(v.gradient.real) != 0; }));
    std::cout << "scatter," << mode << ',' << use.steps << ',' << use.contour_calls << ','
              << use.analytic_calls << ',' << use.gauss_calls << ','
              << center(value.velocity[2].real) << std::endl;
}
} // namespace
int main(int argc, char** argv) try {
    if (argc != 2)
        throw std::runtime_error("expected dense, station, station-single, station-shared, "
                                 "station-repeat, edge or material");
    const std::string mode = argv[1];
    require(mode == "dense" || mode == "station" || mode == "station-single" ||
            mode == "station-shared" || mode == "station-repeat" || mode == "edge" ||
            mode == "material");
    std::cout << std::setprecision(17) << "mode," << mode << std::endl;
    Stage total;
    Mesh mesh;
    auto geometry = mesh.prepare();
    auto wake = sheet(geometry, mode == "dense" ? 1 : 2);
    if (mode == "station-repeat") {
        // The paired driver alternates two executables at one CPU. Retain
        // only the immutable geometry and wake, never a local evaluation.
        for (int trial = 0; trial < 3; ++trial) {
            std::cout << "ready," << trial << std::endl;
            std::string command;
            require(std::getline(std::cin, command) && command == "run");
            sample(*wake, mesh, "station-shared");
        }
        std::cout << "done" << std::endl;
        return 0;
    }
    if (mode == "dense")
        dense(*wake, mesh);
    else
        sample(*wake, mesh, mode);
    total.write("total");
    return 0;
} catch (const uvlas::numeric::Failure& e) {
    std::cerr << "failed," << e.operation.data() << ',' << static_cast<int>(e.code) << std::endl;
    return 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << std::endl;
    return 1;
}
