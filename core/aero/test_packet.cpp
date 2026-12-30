#include "aero/packet.hpp"

#include <boost/multiprecision/cpp_int.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <future>
#include <limits>

namespace {
using namespace uvlas::aero;
using namespace uvlas::aero::detail;
using uvlas::numeric::Code;
using uvlas::numeric::WordPair;
using R = boost::multiprecision::cpp_rational;
using I = boost::multiprecision::cpp_int;
using Points = std::array<Position, 3>;
constexpr GeometryContext ctx{{1}, {2}, {3}, {4}, {5}, {6}, {7}, {8}, {9}, .25};
constexpr GeometryAccuracy tight{P1Precision::TwoWord, 0}, regular{P1Precision::TwoWord, 1e-10};
Position xyz(double x, double y, double z = 0) {
    return {{{x, 0}, {y, 0}, {z, 0}}};
}
const Points standard{xyz(0, 0), xyz(3, 0), xyz(0, 4)};
const SourceFace interior{{9}, {.25, 0}, {.25, 0}};
auto mesh(const Points& positions, const Points& reference = standard) {
    std::array<Point, 3> points{};
    std::array<Edge, 3> edges{};
    Triangle t{{9}, {}, {}};
    for (std::size_t i = 0; i < 3; ++i) {
        points[i] = {{i}, {1}, 0, reference[i], positions[i]};
        edges[i] = {{10 + i}, {i}, {(i + 1) % 3}};
        t.vertices[i] = {i};
        t.boundary[i] = {{10 + i}, 1};
    }
    const std::array f{Face{{7}, Bound{}, t}};
    return Topology::build({points, edges, f, {}});
}
P1Query query(const Points& vertices = standard, Source source = interior,
              WordPair radius = {.25, 0}) {
    const auto topology = mesh(vertices);
    REQUIRE(topology);
    const auto owner = Contact::check(*topology, {10, 10});
    REQUIRE(owner);
    return {*owner, {0}, source, {9}, radius};
}
GeometryKey key(const P1Query& q) {
    return identify(q.snapshot, q.radius, ctx).value();
}
GeometryLimits limits(const P1Query& q) {
    return {GeometryWorkspace::plan(q.snapshot).value(), Admission::Estimate};
}
auto prepare(const P1Query& q, GeometryAccuracy a = regular) {
    GeometryWorkspace workspace;
    return workspace.prepare(q, key(q), ctx, a, limits(q));
}
template <class T>
void reject(const T& x, Code code) {
    REQUIRE_FALSE(x);
    REQUIRE(x.error().code == code);
}
R pow2(int exponent) {
    if (exponent < 0)
        return R(1, I(1) << (-exponent));
    return R(I(1) << exponent);
}
R value(WordPair x) {
    return R(x.hi) + R(x.lo);
}
R center(const P1Enclosure& x) {
    return value(x.center) * pow2(x.exponent);
}
R error(const P1Enclosure& x) {
    return R(x.radius) * pow2(x.exponent);
}
// Compare squares as exact rationals, independently of production root extraction.
void contains(const P1Enclosure& x, const R& square, int sign, const R& scale_squared,
              double width) {
    REQUIRE(x.radius >= 0);
    const R c = sign * center(x), r = error(x), lo = c - r, hi = c + r;
    REQUIRE(hi >= 0);
    if (lo > 0)
        REQUIRE(lo * lo <= square);
    REQUIRE(hi * hi >= square);
    REQUIRE(4 * r * r <= scale_squared * R(width) * R(width));
}
TEST_CASE("LG-F01 to F05 distinguish support, contact and closed candidate masks",
          "[UI-D03][UI-D05][AE-03]") {
    auto q = query();
    auto f = prepare(q, tight);
    REQUIRE(f);
    const auto& d = (*f)->data();
    REQUIRE(d.incidence == Incidence::Verified);
    REQUIRE(d.support == Support{FacetId{9}});
    REQUIRE(d.nearest == d.support);
    REQUIRE(d.minimum_mask == 64);
    REQUIRE(d.usage.predicate_steps == 17);
    REQUIRE(d.usage.steps <= limits(q).capacity.steps);
    REQUIRE(center(d.length) == 5);
    REQUIRE(center(d.distance) == 0);
    REQUIRE(center(d.position[0]) == R(3, 4));
    REQUIRE(center(d.position[1]) == 1);
    REQUIRE(center(d.normal[2]) == 1);
    REQUIRE(center(d.area[2]) == 6);
    REQUIRE(center(d.radius) == R(1, 4));
    q.radius = {0, 0};
    reject(prepare(q), Code::GeometryInvalid);
    q.radius = {.25, 0};
    q.source = FreePoint{xyz(.75, 1)};
    reject(prepare(q), Code::GeometryInvalid);
    q.source = SourceEdge{{10}, {.25, 0}};
    auto e = prepare(q, tight);
    REQUIRE(e);
    REQUIRE((*e)->data().minimum_mask == 72);
    REQUIRE((*e)->data().nearest == Support{EdgeId{10}});
    REQUIRE((*e)->data().projection == Projection::Edge);
    for (auto src : {Source{SourceVertex{{0}}}, Source{SourceEdge{{10}, {0, 0}}}}) {
        q.source = src;
        auto point = prepare(q, tight);
        REQUIRE(point);
        REQUIRE((*point)->data().minimum_mask == 105);
        REQUIRE((*point)->data().support == Support{PointId{0}});
        REQUIRE((*point)->data().source.id == QueryId{0});
    }
    q.source = FreePoint{xyz(.75, 1, 2)};
    auto lifted = prepare(q, tight);
    REQUIRE(lifted);
    REQUIRE((*lifted)->data().incidence == Incidence::Detached);
    REQUIRE((*lifted)->data().projection == Projection::Interior);
    REQUIRE(center((*lifted)->data().distance) == 2);
    REQUIRE((*lifted)->data().plane_sign == 1);
}
TEST_CASE("LG-F06 to F09 finite distance, exact branch and thin triangles", "[UI-D06][AE-03]") {
    auto outside = query({xyz(0, 0), xyz(2, 0), xyz(0, 2)}, FreePoint{xyz(3, 3)});
    auto result = prepare(outside);
    REQUIRE(result);
    auto& d = (*result)->data();
    REQUIRE(d.projection == Projection::Outside);
    REQUIRE(d.usage.predicate_steps == 16);
    REQUIRE(d.minimum_mask == 16);
    REQUIRE(d.nearest == Support{EdgeId{11}});
    contains(d.distance, 8, 1, 8, regular.width);
    for (double z : {std::nextafter(20., 0.), 20., std::nextafter(20., 21.)}) {
        auto boundary = prepare(query(standard, FreePoint{xyz(.75, 1, z)}), tight);
        REQUIRE(boundary);
        REQUIRE((*boundary)->data().separation == (z == 20  ? Separation::Boundary
                                                   : z > 20 ? Separation::Far
                                                            : Separation::Near));
        REQUIRE(center((*boundary)->data().distance) == R(z));
    }
    auto thin = prepare(query({xyz(0, 0), xyz(1, 0), xyz(1, 0x1p-60)}));
    REQUIRE(thin);
    REQUIRE(center((*thin)->data().area[2]) == pow2(-61));
    contains((*thin)->data().length, 1 + pow2(-120), 1, 1 + pow2(-120), regular.width);
    auto collinear = mesh({xyz(0, 0), xyz(1, 0), xyz(2, 0)});
    REQUIRE(collinear);
    const auto bad = Contact::check(*collinear, {10, 10});
    REQUIRE_FALSE(bad);
    REQUIRE(bad.error().failure.code == Code::GeometryInvalid);
}
TEST_CASE("LG-F10 to F14 preserve SI exponents, low words, rotation and radius signs",
          "[AE-03][UI-D06]") {
    for (int exponent : {-900, 900}) {
        const auto s = std::ldexp(1., exponent);
        auto scaled = prepare(
            query({xyz(0, 0), xyz(3 * s, 0), xyz(0, 4 * s)}, interior, {.25 * s, 0}), tight);
        REQUIRE(scaled);
        REQUIRE(center((*scaled)->data().area[2]) == 6 * pow2(2 * exponent));
        REQUIRE(center((*scaled)->data().length) == 5 * pow2(exponent));
        REQUIRE((*scaled)->data().work_exponent == exponent + 2);
    }
    auto vertices = standard;
    for (auto& p : vertices)
        for (auto& x : p)
            x = {0x1p500, x.hi};
    auto large = prepare(query(vertices), tight);
    REQUIRE(large);
    REQUIRE(center((*large)->data().position[0]) == pow2(500) + R(3, 4));
    REQUIRE(center((*large)->data().area[2]) == 6);
    for (auto& p : vertices)
        for (auto& x : p)
            x.lo = 0;
    reject(mesh(vertices), Code::GeometryInvalid);
    auto rotated = prepare(query({xyz(0, 0), xyz(3, 0), xyz(0, -4)}), tight);
    REQUIRE(rotated);
    REQUIRE(center((*rotated)->data().normal[2]) == -1);
    REQUIRE(center((*rotated)->data().area[2]) == -6);
    REQUIRE(center((*rotated)->data().position[1]) == -1);
    auto q = query(standard, interior, {-.25, .5});
    auto radius = prepare(q, tight);
    REQUIRE(radius);
    REQUIRE(center((*radius)->data().radius) == R(1, 4));
    q.radius = {.25, -.25};
    reject(prepare(q), Code::GeometryInvalid);
    q.radius = {.25, -.5};
    reject(identify(q.snapshot, q.radius, ctx), Code::InvalidInput);
    reject(prepare(query({xyz(0, 0), xyz(2, 0), xyz(0, 2)}), tight), Code::PrecisionUnresolved);
}
TEST_CASE("All twelve enclosures contain rational geometry for every permutation",
          "[AE-03][UI-D06]") {
    // e=(1,2,0), f=(0,1,2), e x f=(4,-2,1), |e-f|^2=6.
    // Observe at the centroid of the parallelogram shifted along its normal.
    const Points original{xyz(0, 0), xyz(1, 2), xyz(0, 1, 2)};
    std::array<std::size_t, 3> order{0, 1, 2};
    do {
        Points vertices{original[order[0]], original[order[1]], original[order[2]]};
        int sign = order[1] == (order[0] + 1) % 3 ? 1 : -1;
        auto pos = xyz(4.5, -.5, 2);
        auto q = query(vertices, FreePoint{pos}, {1, 0x1p-80});
        for (auto precision : {P1Precision::Binary64, P1Precision::TwoWord}) {
            auto packet = prepare(q, {precision, 1e-10});
            REQUIRE(packet);
            const auto& d = (*packet)->data();
            const std::array<int, 3> normal{4, -2, 1};
            for (std::size_t i = 0; i < 3; ++i) {
                int n = sign * normal[i];
                contains(d.position[i], value(pos[i]) * value(pos[i]), pos[i].hi < 0 ? -1 : 1, 6,
                         1e-10);
                contains(d.normal[i], R(n * n, 21), n < 0 ? -1 : 1, 1, 1e-10);
                contains(d.area[i], R(n * n, 4), n < 0 ? -1 : 1, 36, 1e-10);
            }
            contains(d.length, 6, 1, 6, 1e-10);
            contains(d.distance, 21, 1, 6, 1e-10);
            contains(d.radius, value(q.radius) * value(q.radius), 1, 6, 1e-10);
            REQUIRE(d.plane_sign == sign);
        }
    } while (std::next_permutation(order.begin(), order.end()));
}
TEST_CASE("Geometry identity rejects stale generation, payload or raw radius words",
          "[N4-03][UI-D06]") {
    auto q = query();
    GeometryWorkspace w;
    auto first = key(q);
    auto packet = w.prepare(q, first, ctx, tight, limits(q));
    REQUIRE(packet);
    auto next = ctx;
    ++next.current.value;
    reject(w.prepare(q, first, next, tight, limits(q)), Code::StaleGeneration);
    auto coordinates = standard;
    coordinates[1][0] = {2.5, .5};
    auto equivalent = query(coordinates);
    REQUIRE(key(equivalent) != first);
    reject(w.prepare(equivalent, first, ctx, tight, limits(q)), Code::StaleGeneration);
    q.radius = {.5, -.25};
    reject(w.prepare(q, first, ctx, tight, limits(q)), Code::StaleGeneration);
    constexpr P1Accuracy precision{P1Precision::TwoWord, 1e-26, 1e-26};
    reject((*packet)->evaluate(key(q), precision), Code::StaleGeneration);
    q.snapshot.reset();
    auto old = (*packet)->evaluate(first, precision);
    REQUIRE(old);
    REQUIRE(old->incidence == Incidence::Verified);
    REQUIRE(old->source.radius.hi == .25);
    REQUIRE(old->source.radius.lo == 0);
}
TEST_CASE("Geometry checks full width using the exact longest edge", "[N4-06][UI-D06]") {
    // The only non-representable component is the radius, so 2r/ell
    // has an exactly representable boundary.
    auto q = query(standard, interior, {1, 5 * 0x1p-70});
    const double tau = 0x1p-69;
    auto packet = prepare(q, {P1Precision::Binary64, tau});
    REQUIRE(packet);
    REQUIRE(error((*packet)->data().radius) == 5 * pow2(-70));
    reject(prepare(q, {P1Precision::Binary64, std::nextafter(tau, 0.)}), Code::PrecisionUnresolved);
    REQUIRE(prepare(q, tight));
}
TEST_CASE("Workspace plans, stop and independent arithmetic preserve the old owner",
          "[N4-03][N4-09][AE-03]") {
    const auto q = query();
    const auto exact = limits(q);
    const auto k = key(q);
    GeometryWorkspace w;
    auto old = w.prepare(q, k, ctx, tight, exact);
    REQUIRE(old);
    for (auto field :
         {&GeometryCost::workspace_bytes, &GeometryCost::result_bytes,
          &GeometryCost::boost_forecast, &GeometryCost::steps, &GeometryCost::predicate_steps}) {
        auto shortfall = exact;
        --(shortfall.capacity.*field);
        reject(w.prepare(q, k, ctx, tight, shortfall), Code::ResourceExceeded);
    }
    auto strict = exact;
    strict.mode = Admission::RequireProvenBound;
    reject(w.prepare(q, k, ctx, tight, strict), Code::Unsupported);
    std::stop_source stop;
    stop.request_stop();
    reject(w.prepare(q, k, ctx, tight, exact, stop.get_token()), Code::Cancelled);
    auto job = std::async(std::launch::async, [&] {
        GeometryWorkspace independent;
        return independent.prepare(q, k, ctx, tight, exact);
    });
    auto again = w.prepare(q, k, ctx, tight, exact);
    auto other = job.get();
    REQUIRE(again);
    REQUIRE(other);
    REQUIRE((*again)->data().usage.steps == (*other)->data().usage.steps);
    REQUIRE((*old)->data().minimum_mask == (*again)->data().minimum_mask);
    REQUIRE((*old)->data().key == k);
}
struct FaultResource final : std::pmr::memory_resource {
    std::function<void()> probe;
    bool fail = true;
    std::size_t requested = 0;
    void* do_allocate(std::size_t bytes, std::size_t alignment) override {
        requested = bytes;
        if (probe)
            probe();
        if (fail)
            throw std::bad_alloc();
        return std::pmr::new_delete_resource()->allocate(bytes, alignment);
    }
    void do_deallocate(void* p, std::size_t bytes, std::size_t alignment) override {
        std::pmr::new_delete_resource()->deallocate(p, bytes, alignment);
    }
    bool do_is_equal(const std::pmr::memory_resource& other) const noexcept override {
        return this == &other;
    }
};
TEST_CASE("Workspace lease rejects recursive use before a failed allocation", "[N4-03][N4-09]") {
    const auto q = query();
    const auto plan = limits(q);
    const auto k = key(q);
    FaultResource fault;
    GeometryWorkspace w(fault);
    bool nested_rejected = false;
    fault.probe = [&] {
        auto nested = w.prepare(q, k, ctx, tight, plan);
        nested_rejected = !nested && nested.error().code == Code::InvalidInput;
    };
    reject(w.prepare(q, k, ctx, tight, plan), Code::ResourceExceeded);
    REQUIRE(nested_rejected);
    REQUIRE(fault.requested == plan.capacity.workspace_bytes);
    fault.probe = {};
    fault.fail = false;
    REQUIRE(w.prepare(q, k, ctx, tight, plan));
    fault.fail = true;
    REQUIRE(w.prepare(q, k, ctx, tight, plan));
}
TEST_CASE("A material subnormal product cannot vanish from the radius", "[N4-06][UI-D06]") {
    const double tiny = std::numeric_limits<double>::denorm_min();
    Points vertices{xyz(1, 0), xyz(1, 1), xyz(0, 1)};
    vertices[1][0].lo = tiny;
    auto q = query(vertices, SourceEdge{{10}, {tiny, 0}});
    auto result = prepare(q);
    REQUIRE(result);
    const auto& x = (*result)->data().position[0];
    REQUIRE(center(x) == 1);
    REQUIRE(error(x) >= pow2(-2148));
    REQUIRE(x.radius > 0);
}
} // namespace
namespace {
TEST_CASE("P1 schedule expands the 13-column far sample and meters independent invocations",
          "[UI-D04][UI-D06][N4-03][N4-09]") {
    const auto& s = kernel_schedule();
    constexpr std::uint64_t plus = 14, product = 40, quotient = 40, scale = 14;
    constexpr auto dot = 3 * product + 2 * plus;
    constexpr auto root = 1 + 2 * 257 + 2 + 13;
    constexpr auto r = 5 + 3 * 4;           // shared offset derivatives and three coordinates
    constexpr auto square = 3 + 2 + 12 * 2; // one axis per nonzero derivative
    constexpr auto numerator = 4 * plus + 6 * product + 3 * plus;
    constexpr auto kernel = (1 + 13 * 2) + product + root + 1 + 3 * quotient;
    constexpr auto weight = 3 + 3;
    constexpr auto sample =
        4 + r + square + dot + plus + numerator + kernel + weight + 9 * (scale + plus);
    CHECK(s.sample.steps == sample);
    // r, square, d, dot with area, numerator, denominator, kernel and sums.
    constexpr auto jets = 3 + 1 + 1 + 5 + 13 + 3 + 3 + 18;
    CHECK(s.sample.jet_slots == jets);
    // At the quotient: barycentric factors, d*d, square root (candidate
    // tests use no interval slots), reciprocal and one live component.
    constexpr auto scalars = 4 + (1 + 13 * 2) + (1 + 2 + 13) + 1 + quotient;
    CHECK(s.sample.scalar_slots == scalars);
    CHECK(s.gauss.scalar_slots <= s.analytic.scalar_slots);
    CHECK(s.gauss.steps > 208 * sample);
    // Thirteen independent seeds, core square, three point offsets,
    // two area offsets and three 2-product determinants.
    constexpr unsigned setup = 13 + 1 + 3 * 3 + 2 * 3 + 3 * (2 + 1);
    CHECK(s.gauss.jet_slots == setup + s.sample.jet_slots + 2 * 3 * 3);
    CHECK(s.gauss.jet_slots < 208 * s.sample.jet_slots);
    const auto cost = plan_p1(0, 1);
    REQUIRE(cost);
    CHECK(cost->steps == std::max(s.gauss.steps, s.analytic.steps));
    CHECK(cost->result_bytes == sizeof(P1Result));
    CHECK(plan_p1(0, 0).value() == P1Cost{});
    reject(plan_p1(0, 1, std::numeric_limits<std::uint64_t>::max()), Code::ResourceExceeded);
    const auto q = query(standard, FreePoint{xyz(1, 2, 26)});
    const auto held = prepare(q);
    REQUIRE(held);
    const auto k = key(q);
    P1Accuracy request{P1Precision::TwoWord, 1e-24, 1e-24, P1Limits{*cost, Admission::Estimate}};
    auto strict = request;
    strict.budget->mode = Admission::RequireProvenBound;
    reject((*held)->evaluate(k, strict), Code::Unsupported);
    auto shortfall = request;
    --shortfall.budget->capacity.steps;
    reject((*held)->evaluate(k, shortfall), Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    reject((*held)->evaluate(k, request, stop.get_token()), Code::Cancelled);
    auto task = std::async(std::launch::async, [&] { return (*held)->evaluate(k, request); });
    const auto first = (*held)->evaluate(k, request), second = task.get();
    REQUIRE(first);
    REQUIRE(second);
    CHECK(first->usage.steps > 208 * (sample - 514));
    CHECK(first->usage.steps <= cost->steps);
    CHECK(first->usage.gauss_calls == 1);
    CHECK(first->usage.steps == second->usage.steps);
    for (std::size_t a = 0; a < 3; ++a)
        for (std::size_t b = 0; b < 3; ++b) {
            CHECK(center(first->basis[a][b]) == center(second->basis[a][b]));
            CHECK(error(first->basis[a][b]) == error(second->basis[a][b]));
        }
}
} // namespace
namespace {
TEST_CASE("P1 execution reserves before allocation and rejects re-entry without losing the lease",
          "[N4-03][UI-D06][N4-09]") {
    const auto q = query();
    auto held = prepare(q);
    REQUIRE(held);
    const auto k = key(q);
    const auto reservation = plan_p1(0, 1);
    REQUIRE(reservation);
    const P1Accuracy accuracy{P1Precision::TwoWord, 1e-23, 1e-23,
                              P1Limits{*reservation, Admission::Estimate}};
    FaultResource resource;
    P1Workspace workspace(resource);
    auto shortfall = accuracy;
    --shortfall.budget->capacity.result_bytes;
    reject(workspace.evaluate(**held, k, shortfall), Code::ResourceExceeded);
    CHECK(resource.requested == 0);
    bool rejected = false;
    resource.probe = [&] {
        auto nested = workspace.evaluate(**held, k, accuracy);
        rejected = !nested && nested.error().code == Code::InvalidInput;
    };
    reject(workspace.evaluate(**held, k, accuracy), Code::ResourceExceeded);
    CHECK(rejected);
    CHECK(resource.requested <= reservation->workspace_bytes);
    resource.probe = {};
    resource.fail = false;
    auto good = workspace.evaluate(**held, k, accuracy);
    REQUIRE(good);
    CHECK(good->usage.analytic_calls == 1);
    CHECK(good->usage.steps <= kernel_schedule().analytic.steps);
    resource.fail = true;
    auto again = workspace.evaluate(**held, k, accuracy);
    REQUIRE(again);
    CHECK(good->usage.steps == again->usage.steps);
    CHECK(center(good->basis[0][2]) == center(again->basis[0][2]));
}
} // namespace
