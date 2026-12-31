#include "coupled/static_criteria.hpp"
#include "coupled/test_j1_plate.hpp"
#include "io/flutter_normal.hpp"
#include "io/static_policy.hpp"
#include "io/transport_policy.hpp"

namespace {
using uvlas::io::apply_static_policy;
using uvlas::io::StaticNumerics;
namespace ad = uvlas::aero::detail;
j1::NewtonLimits settings() {
    return {{limits,
             {{ad::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
             20,
             1e-12},
            {64ULL << 20},
            {10000, 1000000, 6000000000ULL, 2000000000, 16384},
            {7, 7},
            {9, 9},
            cap,
            10,
            1,
            1e-10,
            1e-11,
            1e-10};
}
StaticNumerics policy() {
    StaticNumerics x{};
    x.primary = {36, 9};
    x.independent = {37, 10};
    x.maximum_subdivisions = 5;
    x.maximum_iterations = 20;
    x.maximum_line_searches = 9;
    x.absolute = Q(1, 1000000000000LL);
    x.relative = 2 * x.absolute;
    x.correction = x.absolute;
    x.minimum_step = Q(1, 256);
    x.scales.force_balance = {2, 4, 8};
    x.scales.shell_position = {1, 2, 3};
    x.scales.aero.emplace().aero_residual = 1;
    return x;
}
TEST_CASE("Modal normals use both complex components and the previous multiplier magnitude",
          "[J1-D05][N4-07][CS-03]") {
    using namespace uvlas::numeric;
    auto x = policy();
    x.scales.aero->aero_residual = Q(5, 7);
    const Q unit(1, 700000000000LL);
    const Q tiny = unit * Q(0x1p-80);
    Multiplier z{{.375, 0}, {.5, 0}};
    std::array<j1::ModalNormal, 2> rows{};
    rows[1].face.value = 1;
    auto& current = rows[1].current;
    auto& earlier = rows[1].scaled_previous;
    current[0].center = -3 * unit;
    current[1].center = 4 * unit;
    earlier[0].center = 15 * unit / 8;
    earlier[1].center = -20 * unit / 8;
    auto check = [&](std::size_t n = 2) {
        return uvlas::io::check_modal_normals(x, z, n, rows, cap);
    };
    REQUIRE(check());
    current[0].local = tiny;
    auto overlap = check();
    REQUIRE_FALSE(overlap);
    REQUIRE(overlap.error().code == Code::PrecisionUnresolved);
    REQUIRE(overlap.error().id);
    REQUIRE(overlap.error().id->value == 1);
    current[0].local = 0;
    current[1].center += tiny;
    auto violation = check();
    REQUIRE_FALSE(violation);
    REQUIRE(violation.error().code == Code::EigenCoverageUnresolved);
    current[1].center -= tiny;
    earlier[1].mapping = tiny;
    auto prior = check();
    REQUIRE_FALSE(prior);
    REQUIRE(prior.error().code == Code::PrecisionUnresolved);
    REQUIRE(std::string_view(prior.error().operation.data()) == "flutter.normal.previous");
    earlier[1].mapping = -tiny;
    REQUIRE_FALSE(check());
    earlier[1].mapping = 0;
    z.imag.lo = -0x1p-85;
    REQUIRE_FALSE(check());
    z.imag.lo = 0x1p-85;
    REQUIRE(check());
    REQUIRE_FALSE(check(1));
    rows[1].face.value = 0;
    REQUIRE_FALSE(check());
    rows[1].face.value = 1;
    x.scales.aero->aero_residual /= 2;
    REQUIRE_FALSE(check());
    x.scales.aero->aero_residual *= 2;
    std::stop_source stop;
    stop.request_stop();
    REQUIRE_FALSE(uvlas::io::check_modal_normals(x, z, 2, rows, cap, stop.get_token()));
    z = {};
    REQUIRE_FALSE(check());
}
TEST_CASE("Transport uses the exact step for both trapezoids and velocity for BDF2",
          "[CS-03][N4-05][UW-D03][J1-D03]") {
    using uvlas::io::material_transport;
    auto x = policy();
    x.scales.aero->transport_residual = {3, 5, 7};
    x.scales.aero->wake_position = {11, 13, 17};
    const Q h(1, 3);
    const auto gates = take(material_transport(x, h));
    for (unsigned k = 0; k < 3; ++k) {
        const Q speed = x.absolute * (3 + 2 * k);
        auto downward = [](double d, const Q& exact) {
            REQUIRE(Q(d) <= exact);
            REQUIRE(Q(std::nextafter(d, 1.)) > exact);
        };
        downward(gates.trapezoid[k], speed * h);
        downward(gates.bdf2[k], speed);
    }
    REQUIRE_FALSE(material_transport(x, 0));
    x.absolute = 0;
    const auto zero = take(material_transport(x, h));
    for (unsigned k = 0; k < 3; ++k) {
        REQUIRE(zero.trapezoid[k] == 0);
        REQUIRE(zero.bdf2[k] == 0);
    }
    x.absolute = Q(1, boost::multiprecision::cpp_int(1) << 1100);
    const auto unresolved = material_transport(x, h);
    REQUIRE_FALSE(unresolved);
    REQUIRE(unresolved.error().code == uvlas::numeric::Code::PrecisionUnresolved);
}
TEST_CASE("Static policy intersects caller resources without relaxing Case budgets",
          "[CS-03][N4-05]") {
    auto cfg = settings();
    cfg.iterations = 8;
    cfg.minimum_step = Q(1, 32);
    cfg.tangent.value.plate.determinant_splits = 2;
    auto x = policy();
    const auto limited = take(apply_static_policy(x, cfg));
    REQUIRE(limited.iterations == 8);
    REQUIRE(limited.line_trials == 9);
    REQUIRE(limited.minimum_step == Q(1, 32));
    REQUIRE(limited.tangent.value.plate.determinant_splits == 2);
    REQUIRE(limited.krylov.bytes == cfg.krylov.bytes);
    REQUIRE(limited.assembly.bytes == cfg.assembly.bytes);
    REQUIRE(limited.tangent.value.wing.velocity_scale == 1);
    REQUIRE(limited.primary.surface_degree == 36);
    REQUIRE(limited.independent.thickness_points == 10);
    REQUIRE_FALSE(apply_static_policy(x, limited));
    cfg.tangent.value.plate.determinant_splits = 10;
    cfg.line_trials = 2;
    cfg.iterations = 30;
    cfg.minimum_step = 0;
    const auto bounded = take(apply_static_policy(x, cfg));
    REQUIRE(bounded.iterations == 20);
    REQUIRE(bounded.line_trials == 2);
    REQUIRE(bounded.minimum_step == Q(1, 256));
    REQUIRE(bounded.tangent.value.plate.determinant_splits == 5);
    cfg.iterations = 0;
    auto none = apply_static_policy(x, cfg);
    REQUIRE_FALSE(none);
    REQUIRE(none.error().code == Code::ResourceExceeded);
    x.scales.shell_position[1] = 0;
    REQUIRE_FALSE(apply_static_policy(x, settings()));
    x = policy();
    x.scales.aero.reset();
    REQUIRE_FALSE(apply_static_policy(x, settings()));
    x = policy();
    x.absolute = -1;
    REQUIRE_FALSE(apply_static_policy(x, settings()));
}
TEST_CASE("Component force bounds use the signed reduced RHS and include uncertainty",
          "[J1-D02][N4-05]") {
    const auto x = policy();
    const auto cfg = take(apply_static_policy(x, settings()));
    j1::State state{};
    state.applied = {{0, -7, 4}};
    state.dual.free_force.resize(1);
    state.free_width.resize(1);
    const auto t = x.absolute;
    REQUIRE(j1::detail::allowance(state, 0, cfg) == 2 * t);
    REQUIRE(j1::detail::allowance(state, 1, cfg) == 18 * t);
    REQUIRE(j1::detail::allowance(state, 2, cfg) == 16 * t);
    state.free_width[0][1] = t;
    REQUIRE(j1::detail::allowance(state, 1, cfg) == 18 * t - 2 * t * t);
    state.dual.free_force[0] = {-2 * t, 17 * t - 2 * t * t, 16 * t};
    REQUIRE(j1::detail::balanced(state, cfg));
    state.dual.free_force[0][1] += t * t;
    REQUIRE_FALSE(j1::detail::balanced(state, cfg));
    state.dual.free_force[0][1] = 0;
    state.applied[0][2] = 1000000;
    REQUIRE(j1::detail::allowance(state, 2, cfg) == 8 * Q(cfg.force_relative));
    const auto projected = j1::detail::scales(state, cfg);
    for (unsigned i = 0; i < 3; ++i) {
        const Q projected_width = Q(projected[i]) * Q(cfg.force_relative);
        const Q allowed = j1::detail::allowance(state, i, cfg);
        REQUIRE(projected_width <= allowed);
        REQUIRE(projected_width * 10000 > allowed * 9999);
    }
    state.dual.free_force[0][0] -= t * t;
    REQUIRE_FALSE(j1::detail::balanced(state, cfg));
    // Zero RHS and zero absolute allowance only admit a certified zero.
    auto strict = x;
    strict.absolute = 0;
    const auto relative = take(apply_static_policy(strict, settings()));
    state.dual.free_force[0] = {};
    REQUIRE(j1::detail::balanced(state, relative));
    state.free_width[0][0] = t * t;
    REQUIRE_FALSE(j1::detail::balanced(state, relative));
}
TEST_CASE("Free transport keeps physical component scales separate from the Krylov search",
          "[CS-03][N4-05][J1-D02][J1-D04]") {
    using uvlas::io::transport_criteria;
    auto x = policy();
    auto& a = *x.scales.aero;
    a.transport_residual = {3, 5, 7};
    a.wake_position = {8, 4, 2};
    auto c = take(transport_criteria(x));
    REQUIRE(c.scale == a.transport_residual);
    REQUIRE(c.wake_position == a.wake_position);
    for (unsigned k = 0; k < 3; ++k)
        REQUIRE(c.tolerance[k] == x.absolute * c.scale[k]);
    const auto cfg = take(apply_static_policy(x, settings()));
    uvlas::numeric::Correction step{};
    // Three plate entries, then two free points. Preserve the low word.
    step.value = {1, 0, 0, 4, 0, 0, 0, 0, 2};
    step.low.resize(step.value.size());
    step.low.back() = 0x1p-62;
    REQUIRE(j1::detail::correction(step, cfg, 3, c.wake_position) == 1 + Q(0x1p-63));
    step.value[1] = 3;
    REQUIRE(j1::detail::correction(step, cfg, 3, c.wake_position) == Q(3, 2));
    x.absolute = 1;
    c = take(transport_criteria(x));
    for (unsigned k = 0; k < 3; ++k)
        REQUIRE(c.tolerance[k] == Q(c.scale[k] / 10000000000LL));
    j1::AgeBalance age{};
    age.residual.resize(2);
    age.width.resize(2);
    age.residual[1][1] = -c.tolerance[1];
    REQUIRE(j1::detail::transport_balanced(age, c));
    age.width[1][1] = Q(0x1p-100);
    REQUIRE_FALSE(j1::detail::transport_balanced(age, c));
    x.absolute = 0;
    x.relative = 1;
    c = take(transport_criteria(x));
    REQUIRE(c.tolerance == PgTriple{});
    REQUIRE(j1::detail::transport_search_limit(c, 1, cfg) > 0);
    age.residual[1][1] = 0;
    REQUIRE_FALSE(j1::detail::transport_balanced(age, c));
    age.width[1][1] = 0;
    REQUIRE(j1::detail::transport_balanced(age, c));
    age.residual[0][2] = Q(0x1p-100);
    REQUIRE_FALSE(j1::detail::transport_balanced(age, c));
    x.absolute = -1;
    REQUIRE_FALSE(transport_criteria(x));
    x.absolute = 0;
    a.wake_position[1] = 0;
    REQUIRE_FALSE(transport_criteria(x));
    a.wake_position[1] = 1;
    a.transport_residual[2] = 0;
    REQUIRE_FALSE(transport_criteria(x));
    x.scales.aero.reset();
    REQUIRE_FALSE(transport_criteria(x));
}
TEST_CASE("Correction and force changes retain both words and component scales",
          "[J1-D02][N4-05]") {
    const auto cfg = take(apply_static_policy(policy(), settings()));
    uvlas::numeric::Correction step{};
    step.value = {0, 2, 1};
    step.low = {0, 0x1p-60, 0};
    REQUIRE(j1::detail::correction(step, cfg, 3, {}) == 1 + Q(0x1p-61));
    j1::State left{}, right{};
    left.wing.force[2] = {{1, 0x1p-60}, 0x1p-61, 2};
    right.wing.force[2] = {{1, -0x1p-60}, 0x1p-61, 2};
    REQUIRE(j1::detail::observation(left, right, cfg) == 3 * Q(0x1p-61));
}
TEST_CASE("Static solve consumes Case rules and nonuniform scales", "[CS-03][J1-D02][N4-05]") {
    const auto p = make_plate(Q(1, 8));
    auto trial = p.trial();
    trial.material.young = 10000000;
    const auto seed = p.free(p.reference);
    const PgChartInput start{p.chart.data().id, seed};
    const auto cfg = take(apply_static_policy(policy(), settings()));
    auto low = policy();
    low.primary = {7, 7};
    low.independent = {9, 9};
    auto shortfall =
        j1::solve(trial, start, conditions(0), take(apply_static_policy(low, settings())));
    REQUIRE_FALSE(shortfall);
    REQUIRE(shortfall.error().code == Code::PrecisionUnresolved);
    std::stop_source stop; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    stop.request_stop();
    auto cancelled = j1::solve(trial, start, conditions(1), cfg, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    auto answer = j1::solve(trial, start, conditions(1), cfg);
    if (!answer)
        FAIL(answer.error().operation.data() << " " << static_cast<int>(answer.error().code));
    const auto& state = answer->solution;
    REQUIRE(answer->history.size() > 1);
    REQUIRE(answer->history.back().change <= 1e-12);
    REQUIRE(center(state.wing.force[2]) > 0);
    PgValues rhs(state.position.size());
    for (std::size_t i = 0; i < state.wing.generalized.size(); ++i) {
        const auto& item = state.wing.generalized[i].force;
        const boost::multiprecision::cpp_int p2 = boost::multiprecision::cpp_int(1)
                                                  << static_cast<unsigned>(std::abs(item.exponent));
        const Q scale = item.exponent < 0 ? Q(1, p2) : Q(p2);
        rhs[i / 3][i % 3] = (Q(item.center.hi) + Q(item.center.lo)) * scale;
    }
    const auto mapped = take(p.chart.transpose({start.id, rhs}, cap));
    REQUIRE(mapped.free_force == state.applied);
    const auto x = policy();
    for (std::size_t i = 0; i < state.applied.size(); ++i)
        for (unsigned k = 0; k < 3; ++k) {
            const Q force = abs(state.dual.free_force[i][k]) + state.free_width[i][k];
            const Q threshold =
                x.absolute * x.scales.force_balance[k] + x.relative * abs(state.applied[i][k]);
            REQUIRE(force <= threshold);
        }
}
} // namespace
