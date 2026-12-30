#include "structure/pg_equilibrium.hpp"
#include "structure/pg_test_cantilever.hpp"

namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::shell;
using namespace uvlas::structure::cantilever_test;
PlateNewton options() {
    return {10,
            1,
            Q(1, 1'000'000'000'000LL),
            Q(1, 1'000'000'000'000LL),
            Q(1, 1'000'000'000'000LL),
            Q(1, 2048),
            30,
            12,
            cap};
}
template <class T>
void failure(const T& result, Code code) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().cause.code == code);
}
TEST_CASE("PG tension solves finite stretches from dead traction on all free rows",
          "[pg][SH-D04][SH-D05][N4-04][N4-05]") {
    const Q h(1, 8);
    const auto a = make_plate(h);
    const auto controls = options();
    for (const auto& expected : std::array<Q, 3>{1, Q(5, 4), 2}) {
        const Q pressure = 6 * expected * (expected * expected - 1);
        EndTraction load{};
        load.constant[0] = pressure;
        const auto result = solve_plate_tension(a.trial(), load, controls, plan);
        if (!result)
            FAIL(result.error().cause.operation.data()
                 << " code " << static_cast<unsigned>(result.error().cause.code));
        const auto& steps = result->accepted;
        REQUIRE_FALSE(steps.empty());
        REQUIRE(steps.front().stretch == 1);
        REQUIRE(steps.front().tip == 0);
        REQUIRE(steps.front().potential == -pressure * h);
        if (expected == 1)
            REQUIRE(steps.size() == 1);
        if (expected == 2) {
            REQUIRE(steps.size() > 2);
            REQUIRE(steps[1].step == Q(1, 2));
            REQUIRE(steps[1].trials == 2);
            REQUIRE(abs(steps[1].stretch - Q(5, 2)) < Q(1, 1'000'000'000'000LL));
        }
        for (std::size_t i = 1; i < steps.size(); ++i) {
            const auto& p = steps[i - 1];
            const auto& x = steps[i];
            const auto& l = x.stretch;
            const Q strain = (l * l - 1) / 2;
            REQUIRE(l >= 1);
            REQUIRE(x.potential == h * (6 * strain * strain - pressure * l));
            REQUIRE(x.potential <= p.potential + x.step * x.slope / 10000);
            REQUIRE(x.correction == abs(x.tip - p.tip));
            REQUIRE(x.reaction_change == abs(x.support_force - p.support_force));
            REQUIRE(x.trials <= controls.line_trials);
            REQUIRE(x.step >= controls.minimum_step);
        }
        const auto& x = steps.back();
        REQUIRE(abs(x.stretch - expected) < controls.correction_tolerance);
        REQUIRE(abs(x.tip - (expected - 1)) < controls.correction_tolerance);
        REQUIRE(abs(x.support_force + pressure * h) <
                controls.force_tolerance * controls.force_scale);
        REQUIRE(x.force_error <= controls.force_tolerance * controls.force_scale);
        REQUIRE(x.correction <= controls.correction_tolerance * controls.length_scale);
        REQUIRE(x.reaction_change <= controls.reaction_tolerance * controls.force_scale);
        const auto& action = result->action;
        const auto& g = a.chart.equations();
        const auto residual = take(g.residual({g.data().id, action.position}, cap));
        for (const auto& row : residual)
            REQUIRE(row == PgTriple{});
        for (const auto& row : action.residual.dual.free_force)
            for (const auto& c : row)
                REQUIRE(abs(c) <= controls.force_scale * controls.force_tolerance);
        const auto& data = a.p.data();
        const auto it = std::ranges::find_if(
            data.volumes, [](const PgVolumeTriangle& t) { return t.vertices[1].s == 1; });
        REQUIRE(it != data.volumes.end());
        const auto point = take(pg_samples(a.t, a.frame, std::array{PgSample{*it, {1, 0, Q(1, 2)}}},
                                           {100'000'000, 4096}, 100'000'000));
        Q tip = 0;
        for (std::size_t j = 0; j < action.position.size(); ++j) {
            const auto& value = point.shapes[j].value;
            tip += (action.position[j][0] - a.reference[j][0]) * (value.a + value.b);
        }
        REQUIRE(tip == x.tip);
    }
}
TEST_CASE("PG tension retains the parent after line and iteration exhaustion",
          "[pg][SH-D05][N4-05]") {
    const auto a = make_plate(Q(1, 8));
    EndTraction load{};
    load.constant[0] = 36;
    auto controls = options();
    controls.line_trials = 1;
    const auto rejected = solve_plate_tension(a.trial(), load, controls, plan);
    failure(rejected, Code::NonlinearUnconverged);
    const auto& seed = rejected.error().last_trial;
    if (!seed)
        FAIL("no reference trial");
    const auto& parent = *seed;
    REQUIRE(parent.accepted.size() == 1);
    REQUIRE(parent.action.position == a.reference);
    controls = options();
    controls.minimum_step = Q(3, 4);
    failure(solve_plate_tension(a.trial(), load, controls, plan), Code::NonlinearUnconverged);
    controls = options();
    controls.iterations = 1;
    const auto partial = solve_plate_tension(a.trial(), load, controls, plan);
    failure(partial, Code::NonlinearUnconverged);
    const auto& current = partial.error().last_trial;
    if (!current)
        FAIL("no accepted trial");
    const auto& last = *current;
    REQUIRE(last.accepted.size() == 2);
    REQUIRE(last.accepted.back().step == Q(1, 2));
    REQUIRE(last.action.position != a.reference);
    REQUIRE(parent.action.position == a.reference);
    REQUIRE(solve_plate_tension(a.trial(), load, options(), plan));
}
TEST_CASE("PG tension refuses incompatible loading and invalid controls before publishing a trial",
          "[pg][SH-D05][N4-05][N4-08]") {
    const auto a = make_plate(Q(1, 8));
    auto run = [&](const PlateNewton& o, const EndTraction& load = {}) {
        return solve_plate_tension(a.trial(), load, o, plan);
    };
    auto controls = options();
    controls.force_scale = 0;
    failure(run(controls), Code::InvalidInput);
    controls = options();
    controls.correction_tolerance = Q(1, 100);
    failure(run(controls), Code::InvalidInput);
    controls = options();
    controls.iterations = 31;
    failure(run(controls), Code::InvalidInput);
    controls = options();
    controls.line_trials = 13;
    failure(run(controls), Code::InvalidInput);
    controls = options();
    controls.work.bytes = 0;
    failure(run(controls), Code::ResourceExceeded);
    controls = options();
    controls.work.actions = 1;
    failure(run(controls), Code::ResourceExceeded);
    EndTraction load{};
    load.constant[0] = -1;
    failure(run(options(), load), Code::Unsupported);
    load.constant = {0, 0, 1};
    failure(run(options(), load), Code::Unsupported);
    std::stop_source cancel; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    cancel.request_stop();
    const auto cancelled = solve_plate_tension(a.trial(), {}, options(), plan, cancel.get_token());
    failure(cancelled, Code::Cancelled);
    REQUIRE_FALSE(cancelled.error().last_trial.has_value());
}
TEST_CASE("Sparse PG LLT solves every coordinate and certifies the perturbed tangent",
          "[pg][N4-05][SH-D05]") {
    // L = [[2], [1,3], [0,2,1]].  K*[1,-2,3] = [0,0,3].
    PlateSystem system{};
    system.order = 3;
    system.scale = 1;
    system.tangent = {4, 2, 10, 0, 6, 5};
    const Q tol(1, 1000000000000LL);
    const PlateLinear policy{tol, tol, tol, 1000000};
    const PgValues g{{0, 0, -3}};
    const auto solved = take(plate_correction(system, g, policy, cap));
    REQUIRE(solved.nonzeros == 5);
    REQUIRE(solved.residual <= tol);
    REQUIRE(solved.backward <= tol);
    // The normalized second row contains -2/3, so division on the
    // 192-bit grid truncates; rescaling the last two rows predicts these errors.
    const Q unit(1, PlateInteger(1) << 192);
    REQUIRE(solved.values == PgValues{{1 - unit, -2 + 2 * unit, 3}});
    auto exact = policy;
    exact.backward = 0;
    auto unconverged = plate_correction(system, g, exact, cap);
    REQUIRE_FALSE(unconverged);
    REQUIRE(unconverged.error().code == Code::LinearUnconverged);
    REQUIRE(take(plate_correction(system, PgValues(1), policy, cap)).values == PgValues(1));
    auto tiny = policy;
    tiny.bytes = solved.bytes - 1;
    auto denied = plate_correction(system, g, tiny, cap);
    REQUIRE_FALSE(denied);
    REQUIRE(denied.error().code == Code::ResourceExceeded);
    system.tangent_error = 1;
    auto ambiguous = plate_correction(system, g, policy, cap);
    REQUIRE_FALSE(ambiguous);
    REQUIRE(ambiguous.error().code == Code::FactorizationFailed);
    system.tangent_error = 0;
    system.tangent.back() = 4;
    REQUIRE_FALSE(plate_correction(system, g, policy, cap));
    system.tangent.back() = 3;
    REQUIRE_FALSE(plate_correction(system, g, policy, cap));
    system.tangent.pop_back();
    REQUIRE_FALSE(plate_correction(system, g, policy, cap));
}
} // namespace
