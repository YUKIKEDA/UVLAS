#include "app/catalog.hpp"
#include "coupled/advance_j1.hpp"
#include "coupled/endpoint_history.hpp"
#include "coupled/material_history.hpp"
#include "coupled/test_recovery_trial.hpp"
#include "io/checkpoint_directory.hpp"
#include "io/checkpoint_manifest.hpp"
#include "io/endpoint_chunks.hpp"
#include "io/execution_chunk.hpp"
#include "io/initial_shell.hpp"
#include "io/j1_checkpoint.hpp"
#include "io/j1_fingerprints.hpp"
#include "io/stencil_chunks.hpp"
#include "structure/pg_history_detail.hpp"

#include <boost/hash2/sha2.hpp>

#include <fstream>
namespace {
using Budget = uvlas::numeric::ExecutionBudget;
using Bytes = std::span<const unsigned char>;
using Archive = std::vector<unsigned char>;
constexpr j1::EndpointHistoryLimits storage{
    {{{10'000'000, cap, cap}, 1'000'000}, 16'000'000}, 64'000'000, cap};
j1::EndpointPolicy policy() {
    auto r = budget;
    r.kinematic = 0;
    r.force = Q(1e-8);
    r.acceleration_gap = 0;
    return {{r.transient, {4096, 0}, {1, 1, 1, 1, 1, 1}, cap}, r};
}
j1::InitialForcing initial_forcing(const Trial& t) {
    return {{{t.id, t.r}, {t.id, t.u}, {t.id, t.zero}}, xyz(0, -2, 0), {}};
}
// Both processes prepare the equilibrium from inputs. No
// live solver owner, startup result or material geometry crosses this boundary.
j1::EndpointPolicy prepared_policy(Trial& t, bool material) {
    auto p = policy();
    if (!material)
        return p;
    t.parent.reset();
    t.x.clear();
    t.dx.clear();
    const auto& trial = t.model.plate.trial;
    const j1::NewtonLimits cfg{{limits, budget.transient.flow.growth.scatter, 20, 1e-12},
                               {64ULL << 20},
                               {10000, 1000000, 6000000000ULL, 2000000000, 16384},
                               {36, 9},
                               {37, 10},
                               cap,
                               10,
                               1,
                               1e-10,
                               1e-11,
                               1e-10};
    const j1::Conditions c{
        t.model.grid.key,      1,    1, Q(1, 2), {0, -2, 0}, initial_forcing(t).wind, {},
        t.model.growth.radius, 1.25, 1};
    auto prepare = [&]() -> std::variant<j1::Equilibrium, j1::FreeEquilibrium> {
        if (t.model.growth.transport == flow::Transport::Prescribed)
            return take(j1::solve(trial, {t.id, t.r}, c, cfg));
        const auto seed = take(j1::evaluate(trial, {t.id, t.r}, c, limits));
        std::vector<j1::AgePoint> tail;
        const auto points = seed.wing.geometry->topology().input().points;
        REQUIRE(points.size() == 6);
        for (const auto& pt : points.last(2))
            tail.push_back({pt.id, pt.current});
        const Q tol(1, 10000000000LL);
        return take(j1::solve_free(trial, {t.id, t.r}, c, tail,
                                   {{1, 1, 1}, {tol, tol, tol}, {1, 1, 1}}, cfg));
    };
    auto eq = prepare();
    p.initial.linear.max_transport_entries = 14;
    auto increment =
        take(initial_increment(trial.patch, PgPolynomialField{}, PgPolynomialField{}, cap));
    p.material = std::make_shared<const j1::MaterialReplay>(
        j1::MaterialReplay{std::move(eq), {increment}, {}, limits});
    t.model.grid.key.trial = p.material->branch().conditions.key.trial + 1;
    t.key = t.model.grid.key;
    ++t.key.trial;
    return p;
}
// A constant -2 m/s over h=1/2 moves every old point by -1 m in y.
// The incoming gust changes circulation, never the prescribed transport.
void prescribed_trial(Trial& t) {
    t.x.clear();
    t.dx.clear();
    auto add = [&](uvlas::aero::Material id, Position pos) {
        pos[1].hi -= 1;
        t.x.push_back({id, pos});
        t.dx.push_back({id, {}});
    };
    const auto& wake = *t.parent->wake();
    for (const auto& row : wake.rows())
        add(row.id, row.position);
    for (const auto& front : wake.front())
        add({front.id.point, wake.material_epoch()}, front.position);
}
Archive start(Trial& t, const j1::EndpointPolicy& p) {
    const auto forcing = initial_forcing(t);
    if (p.material) {
        const auto& src = *p.material;
        const auto state = take(j1::initialize_material(
            t.model, std::get<j1::Equilibrium>(src.equilibrium), src.fields, src.points,
            forcing.structure.load, forcing.wind_rate, src.steady, p.initial));
        t.parent = state.parent;
        prescribed_trial(t);
        return take(
            j1::save_material_history(t.model, forcing, state, src, p.initial, storage.start));
    }
    const auto solved = take(j1::initialize_empty(t.model, forcing, p.initial));
    t.parent = solved.parent;
    return take(j1::save_initial_history(t.model, forcing, solved, p.initial, storage.start));
}
void manufacture(Trial& t) {
    const auto free = t.run();
    for (std::size_t i = 0; i < t.f.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            t.f[i][k] = -free.aerodynamic.value.force[i][k];
    // Only the manufactured external load comes from the reference trial.
    // The solver must reconstruct both types of wake positions from the parent.
}
j1::AdvanceLimits settings(const j1::EndpointPolicy& p) {
    return {{p.recovery.transient, {1ULL << 24, 32, 128}, 1e-8, .1, 6, 8},
            p.recovery.max_unknowns,
            p.recovery.work,
            p.recovery.acceleration_gap};
}
j1::TransientAction advance(Trial& t, Budget* execution) {
    const auto controls = settings(policy());
    auto accepted = take(j1::advance_transient(t.model, {t.parent, {t.id, t.f}, t.wind, {}},
                                               controls, {}, execution));
    REQUIRE(accepted.step.fractions.empty());
    REQUIRE(accepted.recovered.candidate->grid().key == t.key);
    return std::move(accepted.step.endpoint);
}
j1::TransientAction balanced(Trial& t, Budget* execution = nullptr) {
    manufacture(t);
    return advance(t, execution);
}
j1::EndpointForcing forcing(const Trial& t) {
    return {{t.id, t.f}, t.wind, {}};
}
void second_trial(Trial& t) {
    ++t.key.trial;
    t.wind = xyz(0, -2, .25);
    if (t.parent->wake()->prescribed_sheet())
        return prescribed_trial(t);
    t.x.clear();
    t.dx.clear();
    auto add = [&](uvlas::aero::Material id, Position x) {
        x[1].hi -= 1;
        x[2].hi += .09375;
        t.x.push_back({id, x});
        t.dx.push_back({id, {}});
    };
    for (const auto& row : t.parent->wake()->rows())
        add(row.id, row.position);
    for (const auto& node : t.parent->wake()->front())
        add({node.id.point, {1}}, node.position);
}
TEST_CASE("Restored endpoints retain the physical load and true BDF2 rate across a second save",
          "[J1-D01][J1-D08][IO4-06]") {
    Trial t;
    const auto p = policy();
    const auto initial = start(t, p);
    j1::ParentHistory saved;
    double previous = 0;
    for (unsigned n = 1; n <= 2; ++n) {
        if (n == 2)
            second_trial(t);
        const auto a = balanced(t);
        const auto original = take(j1::recover_endpoint(t.model, t.input(), a, p.recovery));
        const j1::Predecessor prior =
            n == 1 ? j1::Predecessor{Bytes(initial)} : j1::Predecessor{std::cref(saved)};
        auto data = take(j1::save_endpoint(t.model, prior, forcing(t), a, p, storage));
        auto restored =
            take(j1::restore_endpoint(t.model, t.key, {n}, forcing(t), data, p, storage));
        REQUIRE(restored.recovered.candidate != original.candidate);
        REQUIRE(restored.recovered.candidate == restored.action.candidate);
        REQUIRE(restored.recovered.a_bal == original.a_bal);
        REQUIRE(restored.recovered.support == original.support);
        REQUIRE(restored.recovered.lambda_bal == original.lambda_bal);
        REQUIRE(restored.recovered.dh_v == original.dh_v);
        REQUIRE(restored.recovered.difference == original.difference);
        REQUIRE(restored.action.aerodynamic.value.force == a.aerodynamic.value.force);
        REQUIRE(restored.action.aerodynamic.value.force != t.zero);
        const auto& row = restored.recovered.rows.front();
        const auto gamma = row.equation.circulation;
        REQUIRE(std::abs(center(row.rate) - (3 * gamma - 4 * previous)) < 1e-14);
        REQUIRE(std::abs(center(row.rate) - 2 * (gamma - previous)) > 1e-5);
        previous = gamma;
        t.parent = restored.recovered.candidate;
        saved = std::move(restored.current);
    }
}
TEST_CASE("Free equilibrium survives initial, trapezoidal and BDF2 endpoint images",
          "[J1-D03][J1-D08][IO4-06][UW-D03]") {
    Trial t;
    t.model.growth.transport = flow::Transport::Free;
    auto p = prepared_policy(t, true);
    p.recovery.transient.flow.growth.transport =
        flow::TransportAllowance{{1e-12, 1e-12, 1e-12}, {1e-12, 1e-12, 1e-12}};
    p.initial.transient.flow.growth.transport = p.recovery.transient.flow.growth.transport;
    const auto& src = *p.material;
    const auto& eq = std::get<j1::FreeEquilibrium>(src.equilibrium);
    const auto initial = initial_forcing(t);
    t.wind = initial.wind;
    const auto state = take(j1::initialize_free_material(t.model, eq, src.fields, src.points,
                                                         initial.structure.load, initial.wind_rate,
                                                         src.steady, p.initial));
    const auto image =
        take(j1::save_material_history(t.model, initial, state, src, p.initial, storage.start));
    t.parent = take(j1::restore_material_history(t.model, image, src, p.initial, storage.start, {},
                                                 &initial))
                   .parent;
    REQUIRE(t.parent->wake()->free_intervals() == 1);
    REQUIRE_FALSE(t.parent->wake()->prescribed_sheet());
    // A flat, zero-lift equilibrium has identical geometry under both policies.
    // Preserve the independent choice of transport even in this degenerate case.
    auto wrong = src;
    std::get<j1::FreeEquilibrium>(wrong.equilibrium).wake.front().current[0].lo += 0x1p-80;
    REQUIRE(take(j1::material_identity(src, cap)) != take(j1::material_identity(wrong, cap)));
    wrong.equilibrium = j1::Equilibrium{eq.branch};
    REQUIRE(take(j1::material_identity(src, cap)) != take(j1::material_identity(wrong, cap)));
    REQUIRE_FALSE(j1::restore_material_history(t.model, image, wrong, p.initial, storage.start));
    j1::ParentHistory saved;
    for (unsigned n = 1; n <= 2; ++n) {
        CAPTURE(n);
        const auto action = advance(t, nullptr);
        const auto prior =
            n == 1 ? j1::Predecessor{Bytes(image)} : j1::Predecessor{std::cref(saved)};
        const auto bytes = take(j1::save_endpoint(t.model, prior, forcing(t), action, p, storage));
        auto restored =
            take(j1::restore_endpoint(t.model, t.key, {n}, forcing(t), bytes, p, storage));
        const auto& wake = *restored.recovered.candidate->wake();
        REQUIRE(wake.free_intervals() == 1);
        REQUIRE(wake.epoch().value == n);
        REQUIRE(wake.material_epoch().value == n + 1);
        REQUIRE(wake.rows().size() == 2 * (n + 1));
        REQUIRE(wake.rows().front().stencil ==
                (n == 1 ? flow::Stencil::Trapezoid : flow::Stencil::Bdf2));
        REQUIRE(wake.rows().front().position[1].hi ==
                state.detached.front().position[1].hi - static_cast<double>(n));
        REQUIRE(restored.recovered.candidate->current().position == t.r);
        if (n == 2) {
            auto foreign = p;
            foreign.material = std::make_shared<const j1::MaterialReplay>(wrong);
            REQUIRE_FALSE(j1::save_endpoint(t.model, prior, forcing(t), action, foreign, storage));
            wrong = src;
            ++std::get<j1::FreeEquilibrium>(wrong.equilibrium).branch.conditions.intervals;
            foreign.material = std::make_shared<const j1::MaterialReplay>(wrong);
            REQUIRE_FALSE(j1::save_endpoint(t.model, prior, forcing(t), action, foreign, storage));
        }
        t.parent = restored.recovered.candidate;
        saved = std::move(restored.current);
        ++t.key.trial;
    }
}
TEST_CASE("Checkpoint replay checks forcing policy and physical outputs after digest verification",
          "[J1-D08][IO4-06][N4-08]") {
    Trial t;
    auto p = policy();
    const auto initial = start(t, p);
    const auto a = balanced(t);
    auto bytes = take(j1::save_endpoint(t.model, Bytes(initial), forcing(t), a, p, storage));
    auto check = [&](Code expected) {
        const auto result =
            j1::restore_endpoint(t.model, t.key, {1}, forcing(t), bytes, p, storage);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == expected);
    };
    auto low = storage;
    low.bytes = bytes.size() - 1;
    auto limited = j1::restore_endpoint(t.model, t.key, {1}, forcing(t), bytes, p, low);
    REQUIRE_FALSE(limited);
    REQUIRE(limited.error().code == Code::ResourceExceeded);
    std::stop_source source;
    source.request_stop();
    auto stopped = j1::restore_endpoint(t.model, t.key, {1}, forcing(t), bytes, p, storage,
                                        source.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    ++t.key.trial;
    check(Code::StaleGeneration);
    --t.key.trial;
    t.wind[2].lo = 1e-30;
    check(Code::CheckpointIncompatible);
    t.wind[2].lo = 0;
    t.f[0][1] += 1;
    check(Code::CheckpointIncompatible);
    t.f[0][1] -= 1;
    auto& axes = p.recovery.transient.flow.growth.transport;
    axes = flow::TransportAllowance{{1e-12, 1e-12, 1e-12}, {1e-12, 1e-12, 1e-12}};
    check(Code::CheckpointIncompatible);
    auto original = std::move(bytes);
    bytes = take(j1::save_endpoint(t.model, Bytes(initial), forcing(t), a, p, storage));
    axes->trapezoid[1] /= 2;
    check(Code::CheckpointIncompatible);
    axes->trapezoid[1] *= 2;
    axes->bdf2[2] /= 2;
    check(Code::CheckpointIncompatible);
    axes.reset();
    bytes = std::move(original);
    p.recovery.transient.flow.output_width *= 2;
    check(Code::CheckpointIncompatible);
    p = policy();
    bytes.back() ^= 1;
    check(Code::CheckpointCorrupt);
    const auto payload = bytes.size() - 32;
    bytes[payload - 8] ^= 1;
    boost::hash2::sha2_256 hash;
    hash.update(bytes.data(), payload);
    std::ranges::copy(hash.result(), bytes.begin() + static_cast<std::ptrdiff_t>(payload));
    check(Code::CheckpointCorrupt);
}
// These two hidden cases run in separate processes and a private directory.
// The load file is an independent stand-in for the caller's forcing history.
void write_image(const char* path, Bytes bytes) {
    std::ofstream file(path, std::ios::binary | std::ios::noreplace);
    REQUIRE(file.good());
    file.write(reinterpret_cast<const char*>(bytes.data()),
               static_cast<std::streamsize>(bytes.size()));
    file.close();
    REQUIRE(file.good());
}
Archive read_image(const char* path) {
    std::ifstream file(path, std::ios::binary | std::ios::ate);
    REQUIRE(file.good());
    const std::streamoff n = file.tellg();
    REQUIRE(n >= 0);
    REQUIRE(n <= static_cast<std::streamoff>(storage.bytes));
    Archive result(static_cast<std::size_t>(n));
    file.seekg(0);
    file.read(reinterpret_cast<char*>(result.data()), static_cast<std::streamsize>(n));
    REQUIRE(file.good());
    return result;
}
Archive next_image(Trial& t, const j1::ParentHistory& previous, Budget& running,
                   const j1::EndpointPolicy& replay) {
    second_trial(t);
    const auto a = advance(t, &running);
    return take(j1::save_endpoint(t.model, std::cref(previous), forcing(t), a, replay, storage));
}
namespace io = uvlas::io;
constexpr io::ManifestLimits manifest_limits{
    {200000, 64, 12000, 12000, 4096, 128, 200000, io::Admission::EstimateAdmission, 1ULL << 32},
    32ULL << 20,
    256,
    4,
    10000000,
    32000000};
constexpr io::EndpointChunkLimits chunk_limits{256, 10000000, 32000000, cap};
struct PreparedRun {
    const Trial& trial;
    const j1::EndpointPolicy& replay;
    j1::AdvanceLimits controls = settings(replay);
    std::array<j1::EndpointForcing, 2> samples;
    PreparedRun(const Trial& t, const PgValues& future, const j1::EndpointPolicy& p)
        : trial(t),
          replay(p),
          samples{forcing(t), j1::EndpointForcing{{t.id, future}, xyz(0, -2, .25), {}}} {}
    io::J1RunView view() const& {
        return {trial.model, initial_forcing(trial), samples, replay, controls};
    }
};
constexpr io::J1ManifestLimits manifest_plan{cap, manifest_limits};
TEST_CASE("J1 fingerprints bind the prepared run including future input", "[IO4-06][J1-D08]") {
    Trial t;
    auto p = policy();
    auto controls = settings(p);
    PgValues future = t.zero;
    std::array samples{forcing(t), j1::EndpointForcing{{t.id, future}, xyz(0, -2, .25), {}}};
    const io::J1RunView run{t.model, initial_forcing(t), samples, p, controls};
    const auto original = take(io::j1_fingerprints(run, cap));
    auto only = [&](std::size_t index) {
        const auto now = take(io::j1_fingerprints(run, cap));
        for (std::size_t i = 0; i < now.size(); ++i)
            REQUIRE((now[i] != original[i]) == (i == index));
    };
    // A different reference thickness changes the actual conditioned
    // basis and the support chart, even for identical dimensions.
    const auto other = make_plate(Q(1, 4));
    const auto id = other.chart.data().id;

    j1::TransientModel changed{
        {other.trial(), 3, Q(1, 2)}, t.model.grid, t.model.growth, t.model.air_density};
    auto start_input = initial_forcing(t);
    start_input.structure.position.id = id;
    start_input.structure.velocity.id = id;
    start_input.structure.load.id = id;
    auto loads = samples;
    for (auto& sample : loads)
        sample.external.id = id;
    const auto revised = take(io::j1_fingerprints({changed, start_input, loads, p, controls}, cap));
    for (std::size_t i = 0; i < original.size(); ++i)
        REQUIRE((original[i] != revised[i]) == (i == 0 || i == 1 || i == 3));
    ++t.model.grid.key.generation;
    ++t.model.growth.input_revision;
    REQUIRE(take(io::j1_fingerprints(run, cap)) == original);
    future.back()[2] = Q(1, 1000000000);
    only(0);
    future.back()[2] = 0;
    samples[1].wind[0].lo = -0.;
    only(0);
    samples[1].wind[0].lo = 0.;
    t.model.plate.trial.material.young += 1;
    only(2);
    t.model.plate.trial.material.young -= 1;
    t.model.growth.transport = flow::Transport::Free;
    only(4);
    t.model.growth.transport = flow::Transport::Prescribed;
    ++controls.solve.linear.restart;
    only(4);
    --controls.solve.linear.restart;
    p.initial.scales.flow *= 2;
    only(5);
    p.initial.scales.flow /= 2;
    auto& axes = controls.solve.endpoint.flow.growth.transport;
    axes.emplace();
    only(5);
    const auto strict = take(io::j1_fingerprints(run, cap));
    for (auto* axis : {&axes->trapezoid, &axes->bdf2})
        for (double& x : *axis) {
            x = 0x1p-50;
            REQUIRE(take(io::j1_fingerprints(run, cap))[5] != strict[5]);
            x = 0.;
        }
    axes.reset();
    controls.solve.endpoint.flow.growth.scatter.local.basis_width *= 2;
    only(5);
    auto limited = cap;
    limited.bytes = 1;
    const auto rejected = io::j1_fingerprints(run, limited);
    REQUIRE_FALSE(rejected);
    REQUIRE(rejected.error().code == Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    const auto cancelled = io::j1_fingerprints(run, cap, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    samples[1].external.values = {};
    REQUIRE_FALSE(io::j1_fingerprints(run, cap));
}
constexpr io::StencilLimits stencil_plan{storage, chunk_limits};
constexpr io::checkpoint_detail::DirectoryLimits directory_plan{manifest_limits, 256, 8, 64000000,
                                                                128000000};
constexpr io::J1CheckpointLimits checkpoint_plan{stencil_plan, cap, directory_plan};
constexpr io::checkpoint_detail::RequirementLimits si_limits{
    10000, 10000000, 100000000, {16384, 100000}};
io::SiRows match_request(const io::CheckedCase& source, const std::string& name) {
    constexpr auto token = uvlas::app::acquisition.catalog.token;
    constexpr io::SiMapLimits rows{token,     10000,    4096,     uvlas::app::source_bytes,
                                   100000000, 10000000, 10000000, 512};
    io::DocumentBudget memory{uvlas::app::memory_bytes};
    std::optional<io::SiMapIssue> detail;
    constexpr io::SiFileLimits file_plan{uvlas::app::acquisition.input,
                                         uvlas::app::acquisition.manifest, rows, 65536};
    auto matched =
        take(source.input().match_requirements(name + ".si", {2}, file_plan, memory, detail));
    return std::move(matched.rows);
}
struct CaseConditions {
    io::CheckedCase source;
    io::SiRows matched;
    io::J1Requirements si;
    explicit CaseConditions(const std::string& name)
        : source(take(uvlas::app::load_case(name + ".json"))),
          matched(match_request(source, name)),
          si{source.input().catalog(), matched, uvlas::app::acquisition.catalog.token, si_limits} {}
    io::J1RunView bind(io::J1RunView view) const& {
        view.requirements = &si;
        return view;
    }
};
void check_initial_fields(const CaseConditions& input) {
    constexpr io::InitialShellLimits cfg{
        {uvlas::app::acquisition.catalog.token, {16384, 100000}, 100000}, 1000000, cap};
    std::optional<std::int64_t> node;
    io::DocumentBudget memory{uvlas::app::memory_bytes};
    const auto pg = make_plate(Q(1, 8), false, 1);
    const std::array patches{pg.trial().patch};
    auto read = [&](const CaseConditions& source) {
        return io::read_initial_shells(source.source.input().catalog(), source.matched, patches,
                                       cfg, memory, node);
    };
    PgPolynomialField d, v;
    d.r.push_back({{2, 0}, {0, 0, Q(1, 100)}});
    v.r.push_back({{2, 0}, {0, 0, Q(1, 50)}});
    const auto expected = take(initial_increment(pg.t, d, v, cap));
    const auto id = pg.chart.data().id;
    const auto r = pg.free(pg.reference);
    const PgValues u(r.size());
    for (const auto& changes : {take(read(input)), take(read(CaseConditions("initial-cells")))}) {
        REQUIRE(changes.fields.size() == 1);
        REQUIRE(changes.points.size() == 2);
        REQUIRE(changes.fields.front().field.displacement == expected.displacement);
        REQUIRE(changes.fields.front().field.velocity == expected.velocity);
        const auto state = take(checked_initial(pg.chart, {id, r}, {id, u}, patches, changes.fields,
                                                changes.points, cap));
        REQUIRE(state.velocity == expected.velocity);
        REQUIRE(state.chart == id);
        REQUIRE(state.position.size() == pg.reference.size());
        for (std::size_t j = 0; j < pg.reference.size(); ++j)
            for (unsigned k = 0; k < 3; ++k)
                REQUIRE(state.position[j][k] - pg.reference[j][k] == expected.displacement[j][k]);
        REQUIRE(take(pg.chart.position({id, state.free_position}, cap)) == state.position);
        REQUIRE(take(pg.chart.tangent({id, state.free_velocity}, cap)) == state.velocity);
    }
    const std::array pair{patches.front(), PgGlobalPatch{2, pg.t, pg.p, pg.frame}};
    auto both = [&](const CaseConditions& source) {
        return io::read_initial_shells(source.source.input().catalog(), source.matched, pair, cfg,
                                       memory, node);
    };
    const CaseConditions reversed("initial-reversed");
    const auto ordered = take(both(reversed)).fields;
    REQUIRE(ordered.size() == 2);
    REQUIRE(ordered[0].physical == 1);
    REQUIRE(ordered[1].physical == 2);
    REQUIRE(ordered[0].field.displacement == expected.displacement);
    REQUIRE(ordered[1].field.displacement == expected.velocity);
    REQUIRE(ordered[0].field.velocity == expected.velocity);
    REQUIRE(ordered[1].field.velocity == expected.displacement);
    for (const auto& invalid :
         {both(input), read(reversed), both(CaseConditions("initial-duplicate"))}) {
        REQUIRE_FALSE(invalid);
        REQUIRE(invalid.error().code == Code::InvalidInput);
    }
    for (const auto* name : {"initial-units", "initial-exact", "initial-within"}) {
        const auto source = take(read(CaseConditions(name)));
        REQUIRE(checked_initial(pg.chart, {id, r}, {id, u}, patches, source.fields, source.points,
                                cap));
    }
    for (const auto* name : {"initial-outside", "initial-duplicate-point", "initial-wrong-side",
                             "initial-negative", "initial-wrong-speed"}) {
        CAPTURE(name);
        const auto source = take(read(CaseConditions(name)));
        const auto refused =
            checked_initial(pg.chart, {id, r}, {id, u}, patches, source.fields, source.points, cap);
        REQUIRE_FALSE(refused);
        REQUIRE(refused.error().code == Code::InvalidInput);
    }
    const auto scaled = take(read(CaseConditions("initial-units"))).fields.at(0).field;
    auto small = expected.displacement;
    for (auto& xyz_value : small)
        for (auto& component : xyz_value)
            component /= 1000;
    REQUIRE(scaled.displacement == small);
    REQUIRE(scaled.velocity == expected.velocity);
    REQUIRE_FALSE(node);
    const auto missing = read(CaseConditions("initial-missing"));
    REQUIRE_FALSE(missing);
    REQUIRE(missing.error().code == Code::InvalidInput);
    REQUIRE(node.has_value());
    const auto narrow = read(CaseConditions("zero-width"));
    REQUIRE_FALSE(narrow);
    REQUIRE(narrow.error().code == Code::PrecisionUnresolved);
    const auto stale = io::read_initial_shells(input.source.input().catalog(),
                                               CaseConditions("initial-units").matched, patches,
                                               cfg, memory, node);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
}
void write_outputs(const Trial& t, Bytes image, const Budget& run, const PgValues& future,
                   const j1::EndpointPolicy& p) {
    const PreparedRun inputs(t, future, p);
    const CaseConditions conditions("original");
    const auto& si = conditions.si;
    const auto table =
        take(io::checkpoint_detail::si_requirements(si.catalog, si.rows, si.tokens, si.limits));
    write_image("conditions.bin",
                Bytes(reinterpret_cast<const unsigned char*>(table.data()), table.size()));
    const auto chunks =
        take(io::j1_chunks(conditions.bind(inputs.view()), t.key, {1}, image, run, stencil_plan));
    REQUIRE(std::ranges::is_sorted(chunks, {}, &io::CheckpointChunk::name));
    const auto& binding = chunks.front();
    const auto pos = std::ranges::find(chunks, "resume-budget-v1", &io::CheckpointChunk::name);
    REQUIRE(pos != chunks.end());
    const auto& saved = *pos;
    REQUIRE(saved.bytes.size() == 32);
    REQUIRE(saved.shape == std::vector<std::int64_t>{4});
    constexpr uvlas::numeric::ExecutionLimit current{7200000000000ULL, 30};
    const auto validated = Budget::Clock::now();
    REQUIRE_FALSE(io::resume_execution(saved, binding, image, validated, {1, 30}));
    REQUIRE_FALSE(
        io::resume_execution(saved, binding, image.first(image.size() - 1), validated, current));
    auto invalid = saved;
    invalid.bytes[24] ^= 1;
    boost::hash2::sha2_256 h;
    h.update(invalid.bytes.data(), invalid.bytes.size());
    std::ranges::copy(h.result(), invalid.sha256.begin());
    REQUIRE_FALSE(io::resume_execution(invalid, binding, image, validated, current));
    for (auto index : {0U, 1U, 3U}) {
        CAPTURE(index);
        invalid = saved;
        std::fill_n(invalid.bytes.begin() + 8 * index, 8,
                    static_cast<unsigned char>(index ? 0xff : 0));
        const auto digest = [](Bytes data) {
            boost::hash2::sha2_256 hash;
            hash.update(data.data(), data.size());
            io::SourceDigest result{};
            std::ranges::copy(hash.result(), result.begin());
            return result;
        };
        invalid.sha256 = digest(invalid.bytes);
        Archive joined(image.begin(), image.end());
        joined.insert(joined.end(), invalid.bytes.begin(), invalid.bytes.end());
        auto rebound = binding;
        const auto sum = digest(joined);
        rebound.bytes.assign(sum.begin(), sum.end());
        rebound.sha256 = digest(rebound.bytes);
        const auto refused = io::resume_execution(invalid, rebound, image, validated, current);
        REQUIRE_FALSE(refused);
        REQUIRE(refused.error().code == Code::CheckpointCorrupt);
    }
    invalid = saved;
    invalid.shape = {3, 3};
    REQUIRE_FALSE(io::resume_execution(invalid, binding, image, validated, current));
    std::stop_source cancelled;
    cancelled.request_stop();
    REQUIRE_FALSE(
        io::resume_execution(saved, binding, image, validated, current, {}, cancelled.get_token()));
    const auto manifest =
        take(io::encode_j1_manifest(conditions.bind(inputs.view()), chunks, manifest_plan));
    const auto ids = take(io::j1_fingerprints(conditions.bind(inputs.view()), cap));
    const auto committed = take(io::checkpoint_detail::commit(".", 1, ids, chunks, directory_plan));
    const CaseConditions nonzero("nonzero");
    const auto alternate = take(io::j1_fingerprints(nonzero.bind(inputs.view()), cap));
    REQUIRE(io::checkpoint_detail::commit(".", 3, alternate, chunks, directory_plan));
    REQUIRE(io::check_declaration(std::as_bytes(std::span(manifest)), committed.manifest,
                                  manifest_limits));
}
std::vector<io::CheckpointChunk> read_outputs(const Trial& t, const PgValues& future,
                                              const j1::EndpointPolicy& p) {
    const auto manifest = read_image("checkpoint-1/manifest.json");
    const auto declaration = read_image("declared.bin");
    io::SourceDigest digest{};
    REQUIRE(declaration.size() == digest.size());
    std::ranges::copy(declaration, digest.begin());
    const PreparedRun inputs(t, future, p);
    const CaseConditions conditions("restart");
    const auto bytes = std::as_bytes(std::span(manifest));
    const auto specs =
        take(io::decode_j1_manifest(conditions.bind(inputs.view()), bytes, digest, manifest_plan));
    auto altered = manifest;
    altered.push_back(' ');
    auto restricted = manifest_plan;
    restricted.manifest.json.nodes = 0;
    restricted.fields.actions = 0;
    const auto corrupt = io::decode_j1_manifest(
        conditions.bind(inputs.view()), std::as_bytes(std::span(altered)), digest, restricted);
    REQUIRE_FALSE(corrupt);
    REQUIRE(corrupt.error().code == Code::CheckpointCorrupt);
    auto changed = future;
    changed.back()[2] += 1;
    const PreparedRun other(t, changed, p);
    const auto mismatch =
        io::decode_j1_manifest(conditions.bind(other.view()), bytes, digest, manifest_plan);
    REQUIRE_FALSE(mismatch);
    REQUIRE(mismatch.error().code == Code::CheckpointIncompatible);
    const auto ids = take(io::j1_fingerprints(conditions.bind(inputs.view()), cap));
    auto stored = take(io::checkpoint_detail::acquire(".", {1, digest}, ids, directory_plan));
    auto chunks = std::move(stored.chunks);
    REQUIRE(io::verify_chunks(specs, chunks, manifest_limits));
    return chunks;
}
void write_continuous(bool material) {
    constexpr uvlas::numeric::ExecutionRecord prior{{3600000000000ULL, 20}, {6000000000ULL, 19}};
    auto run = take(Budget::start(Budget::Clock::now(), prior.limit, prior));
    Trial t;
    const auto p = prepared_policy(t, material);
    const auto initial = start(t, p);
    const auto a = balanced(t, &run);
    const auto image = take(j1::save_endpoint(t.model, Bytes(initial), forcing(t), a, p, storage));

    auto second = t;
    second.parent = a.candidate;
    second_trial(second);
    manufacture(second);
    write_outputs(t, image, run, second.f, p);
    const std::stop_token stop;
    trace_detail::Work work{cap, stop};
    Archive load;
    shell::history_detail::Writer w{work, storage.bytes, &load};
    w.values(t.f);
    w.values(second.f);
    write_image("forcing.bin", load);
    const auto previous =
        take(j1::save_transient_parent(t.model, a, p.recovery.transient, storage.start.blocks));
    t.parent = a.candidate;
    t.f = std::move(second.f);
    write_image("continuous.bin", next_image(t, previous, run, p));
}
io::RestartedJ1 case_replay(const io::J1RunView& view, const Trial& trial, const PgValues& future) {
    constexpr auto token = uvlas::app::acquisition.catalog.token;
    constexpr io::CaseReplayLimits replay_plan{stencil_plan,
                                               cap,
                                               {512, 512, 8, directory_plan},
                                               {token, {16384, 100000}, 100000},
                                               si_limits};
    std::optional<io::checkpoint_detail::RestartIssue> issue;
    auto load = [&](const std::string& name, std::optional<std::uint64_t> host = {}) {
        auto source = take(uvlas::app::load_case(name + ".json"));
        const auto validated = Budget::Clock::now();
        auto matched = match_request(source, name);
        return io::resume_j1_case(source, matched, view, validated, host, replay_plan, issue);
    };
    for (const auto* name : {"limited", "expired"}) {
        CAPTURE(name);
        auto limited = load(name);
        REQUIRE_FALSE(limited);
        REQUIRE(limited.error().code == Code::ResourceExceeded);
        REQUIRE(limited.error().resource);
        const auto& data = *limited.error().resource;
        if (std::string_view(name) == "limited") {
            REQUIRE(data.kind == uvlas::numeric::ResourceKind::Iterations);
            REQUIRE(data.required == 18);
            REQUIRE(data.observed == 19);
        } else {
            REQUIRE(data.kind == uvlas::numeric::ResourceKind::Nanoseconds);
            REQUIRE(data.required == 6000000000ULL);
            REQUIRE(data.observed >= 6000000000ULL);
        }
    }
    const CaseConditions accepted("restart");
    const auto expected = take(io::j1_fingerprints(accepted.bind(view), cap));
    const auto unbound = take(io::j1_fingerprints(view, cap));
    REQUIRE(unbound[5] != expected[5]);
    const CaseConditions nonzero("nonzero");
    check_initial_fields(nonzero);
    REQUIRE(nonzero.matched.rows().size() == accepted.matched.rows().size() + 24);
    const auto initial_ids = take(io::j1_fingerprints(nonzero.bind(view), cap));
    REQUIRE(initial_ids[5] != expected[5]);
    auto insufficient = accepted.si;
    insufficient.limits.rows = 278;
    auto restricted = view;
    restricted.requirements = &insufficient;
    auto failed = io::j1_fingerprints(restricted, cap);
    REQUIRE_FALSE(failed);
    REQUIRE(failed.error().code == Code::ResourceExceeded);
    const CaseConditions cross_case("cross");
    REQUIRE(take(io::j1_fingerprints(cross_case.bind(view), cap)) == expected);
    for (const auto* name : {"si_scale", "absolute", "relative"}) {
        const CaseConditions modified(name);
        auto compared = take(io::j1_fingerprints(modified.bind(view), cap));
        REQUIRE(compared[5] != expected[5]);
        compared[5] = expected[5];
        REQUIRE(compared == expected);
        CAPTURE(name);
        auto rejected = load(name);
        REQUIRE_FALSE(rejected);
        REQUIRE(rejected.error().code == Code::CheckpointIncompatible);
        REQUIRE(issue);
    }
    const auto direct = [&](const char* checkpoint, const CaseConditions& input,
                            const io::J1RunView& prepared) {
        return io::resume_j1_standalone(checkpoint, input.source, input.matched, prepared,
                                        Budget::Clock::now(), {}, replay_plan);
    };
    const auto duplicate = direct("checkpoint-1", accepted, view);
    REQUIRE_FALSE(duplicate);
    REQUIRE(duplicate.error().code == Code::InvalidInput);
    const auto wrong = direct("moved/checkpoint-3", CaseConditions("original"), view);
    REQUIRE_FALSE(wrong);
    REQUIRE(wrong.error().code == Code::CheckpointIncompatible);
    const auto unresolved = direct("moved/checkpoint-3", CaseConditions("zero-width"), view);
    REQUIRE_FALSE(unresolved);
    REQUIRE(unresolved.error().code == Code::PrecisionUnresolved);
    const auto raw = read_image("nonzero.json");
    io::DocumentBudget memory{uvlas::app::memory_bytes};
    std::optional<io::ReferenceIssue> why;
    auto embedded = take(uvlas::app::capture(
        io::ReferenceInput::memory(std::as_bytes(std::span(raw)), {1}, std::filesystem::path("."),
                                   uvlas::app::acquisition, memory, {}, why),
        memory, {}, why));
    const auto bad_origin =
        io::resume_j1_standalone("moved/checkpoint-3", embedded, nonzero.matched, view,
                                 Budget::Clock::now(), {}, replay_plan);
    REQUIRE_FALSE(bad_origin);
    REQUIRE(bad_origin.error().code == Code::InvalidInput);
    auto changed = view;
    changed.start.wind_rate[0].lo = 1e-30;
    const auto mismatch = direct("moved/checkpoint-3", nonzero, changed);
    REQUIRE_FALSE(mismatch);
    REQUIRE(mismatch.error().code == Code::CheckpointIncompatible);
    auto standalone = take(direct("moved/checkpoint-3", nonzero, view));
    REQUIRE(take(standalone.execution.inspect({})).spent.iterations == 19);
    Trial next = trial;
    next.parent = standalone.endpoint.recovered.candidate;
    next.f = future;
    const auto continued =
        next_image(next, standalone.endpoint.current, standalone.execution, view.replay);
    REQUIRE(continued == read_image("continuous.bin"));
    auto cross = load("cross");
    REQUIRE_FALSE(cross);
    REQUIRE(cross.error().code == Code::CheckpointIncompatible);
    REQUIRE(issue);
    REQUIRE(issue->node);
    auto host = load("restart", 1);
    REQUIRE_FALSE(host);
    REQUIRE(host.error().code == Code::ResourceExceeded);
    auto result = take(load("restart"));
    REQUIRE(result.endpoint.recovered.candidate->current().position ==
            standalone.endpoint.recovered.candidate->current().position);
    REQUIRE(result.endpoint.recovered.candidate->current().velocity ==
            standalone.endpoint.recovered.candidate->current().velocity);
    REQUIRE_FALSE(issue);
    return result;
}
void resume_images(bool material) {
    Trial t;
    const auto validated = Budget::Clock::now();
    t.parent.reset();
    const auto p = prepared_policy(t, material);
    const std::stop_token stop;
    trace_detail::Work work{cap, stop};
    const auto load = read_image("forcing.bin");
    shell::history_detail::Reader reader{work, load};
    t.f = reader.values(t.f.size());
    auto future = reader.values(t.f.size());
    REQUIRE(reader.bytes.empty());
    auto chunks = read_outputs(t, future, p);
    REQUIRE(chunks.size() == 118);
    const PreparedRun inputs(t, future, p);
    const io::ResumeBudget resume{validated, {7200000000000ULL, 30}};
    auto resumed = case_replay(inputs.view(), t, future);
    auto missing = chunks;
    auto position = std::ranges::find(missing, "resume-budget-v1", &io::CheckpointChunk::name);
    REQUIRE(position != missing.end());
    missing.erase(position);
    auto absent = io::resume_j1_chunks(inputs.view(), missing, resume, stencil_plan);
    REQUIRE_FALSE(absent);
    REQUIRE(absent.error().code == Code::CheckpointCorrupt);
    auto& environment = chunks.at(1);
    REQUIRE(environment.name == "execution_environment_v1");
    const auto original = environment;
    const std::string json(environment.bytes.begin() + 16, environment.bytes.end());
    auto kernel = json.find("\"kernel");
    REQUIRE(kernel != std::string::npos);
    auto value = json.find(":\"", kernel);
    REQUIRE(value != std::string::npos);
    environment.bytes.at(16 + value + 2) ^= 1;
    environment.sha256 = shell::history_detail::checksum(environment.bytes, work);
    auto incompatible = io::resume_j1_chunks(inputs.view(), chunks, resume, stencil_plan);
    REQUIRE_FALSE(incompatible);
    REQUIRE(incompatible.error().code == Code::CheckpointIncompatible);
    environment = original;
    auto changed_start = inputs.view();
    changed_start.start.wind_rate[2].lo = 1e-30;
    auto mismatch = io::resume_j1_chunks(changed_start, chunks, resume, stencil_plan);
    REQUIRE_FALSE(mismatch);
    REQUIRE(mismatch.error().code == Code::CheckpointIncompatible);
    auto& first = resumed.endpoint;
    auto& run = resumed.execution;
    auto limited = stencil_plan;
    limited.history.bytes = 12;
    const auto exhausted = io::resume_j1_chunks(inputs.view(), chunks, resume, limited);
    REQUIRE_FALSE(exhausted);
    REQUIRE(exhausted.error().code == Code::ResourceExceeded);
    std::stop_source cancelled;
    cancelled.request_stop();
    const auto stopped =
        io::resume_j1_chunks(inputs.view(), chunks, resume, stencil_plan, cancelled.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    auto mutate = [&](const char* name, std::size_t offset) {
        auto it = std::ranges::find(chunks, name, &io::CheckpointChunk::name);
        REQUIRE(it != chunks.end());
        const auto backup = *it;
        it->bytes.at(offset) ^= 1;
        it->sha256 = shell::history_detail::checksum(it->bytes, work);
        const auto result = io::resume_j1_chunks(inputs.view(), chunks, resume, stencil_plan);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::CheckpointCorrupt);
        *it = backup;
    };
    mutate("stencil_lo", 0);
    mutate("stencil_layout", 64);
    mutate("stencil_1_prior_plate", 0);
    mutate("stencil_5_wake", 0);
    const auto record = take(run.inspect({}));
    REQUIRE(record.limit.iterations == 20);
    REQUIRE(record.limit.nanoseconds == 1800125000000ULL);
    REQUIRE(record.spent.iterations == 19);
    REQUIRE(record.spent.nanoseconds >= 6000000000ULL);
    t.parent = first.recovered.candidate;
    Trial next = t;
    next.f = future;
    const auto second = next_image(next, first.current, run, p);
    write_image("resumed.bin", second);
    const CaseConditions conditions("restart");
    const auto bound = conditions.bind(inputs.view());
    // The second checkpoint carries a regular prior stencil, not the startup block.
    const auto checkpoint =
        take(io::save_j1_checkpoint(".", 2, bound, next.key, {2}, second, run, checkpoint_plan));
    const auto again = take(io::resume_j1_checkpoint(
        ".", checkpoint, bound, {Budget::Clock::now(), resume.current}, checkpoint_plan));
    auto wrong = checkpoint;
    wrong.number = 1;
    const auto refused = io::resume_j1_checkpoint(".", wrong, bound, resume, checkpoint_plan);
    REQUIRE_FALSE(refused);
    REQUIRE(refused.error().code == Code::CheckpointCorrupt);
    REQUIRE(again.endpoint.recovered.candidate->wake()->epoch().value == 2);
    REQUIRE(again.endpoint.action.parent->wake()->epoch().value == 1);
    REQUIRE(again.endpoint.action.parent->current().position ==
            first.recovered.candidate->current().position);
    if (material) {
        const auto& prior = *first.action.parent->wake();
        const auto& current = *first.recovered.candidate->wake();
        const auto& later = *again.endpoint.recovered.candidate->wake();
        REQUIRE(prior.epoch().value == 0);
        REQUIRE(prior.material_epoch().value == 1);
        REQUIRE(prior.rows().size() == 2);
        REQUIRE(current.rows().size() == 4);
        REQUIRE(later.rows().size() == 6);
        REQUIRE(later.bands().size() == 4);
        REQUIRE(current.bands().size() == 3);
        REQUIRE(current.bands()[2].mu.hi != 0.);
        REQUIRE(later.bands()[2].mu.hi == current.bands()[2].mu.hi);
        REQUIRE(later.bands()[2].mu.lo == current.bands()[2].mu.lo);
        for (std::size_t i = 0; i < 4; ++i) {
            const auto& a = current.rows()[i];
            const auto& b = later.rows()[i];
            REQUIRE(a.id == b.id);
            REQUIRE(a.id.epoch.value == i / 2);
            REQUIRE_FALSE(a.previous);
            REQUIRE(b.previous);
            REQUIRE(b.stencil == flow::Stencil::Bdf2);
            REQUIRE(a.stencil == (i < 2 ? flow::Stencil::Trapezoid : flow::Stencil::Birth));
            const auto& initial = i < 2 ? prior.rows()[i].position : prior.front()[i - 2].position;
            for (unsigned k = 0; k < 3; ++k) {
                REQUIRE((*b.previous)[k].hi == initial[k].hi);
                REQUIRE((*b.previous)[k].lo == initial[k].lo);
                REQUIRE(a.position[k].hi == initial[k].hi - (k == 1 ? 1. : 0.));
                REQUIRE(b.position[k].hi == initial[k].hi - (k == 1 ? 2. : 0.));
            }
        }
    }
    REQUIRE(run.begin_iteration({}));
    REQUIRE_FALSE(run.begin_iteration({}));
}
TEST_CASE("Write continuous J1 images", "[.process][IO4-06][J1-D08]") {
    write_continuous(false);
}
TEST_CASE("Resume J1 from the first image", "[.process][IO4-06][J1-D08]") {
    resume_images(false);
}
TEST_CASE("Write inherited J1 images", "[.process][IO4-06][J1-D08][UW-D03]") {
    write_continuous(true);
}
TEST_CASE("Resume inherited J1 from the first image", "[.process][IO4-06][J1-D08][UW-D03]") {
    resume_images(true);
}
} // namespace
