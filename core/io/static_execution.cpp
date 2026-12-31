#include "io/static_execution.hpp"

#include "coupled/material_history.hpp"
#include "coupled/static_rank.hpp"
#include "coupled/steady_parent.hpp"
#include "io/branch_metric.hpp"
#include "io/case_history.hpp"
#include "io/checkpoint_native.hpp"
#include "io/external_detail.hpp"
#include "io/prescribed_checkpoint.hpp"
#include "io/transport_policy.hpp"
#include "structure/pg_chart_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <utility>

namespace uvlas::io {
namespace {
using numeric::Code;
using numeric::Failure;
template <class T>
T take(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}
reference_detail::Handle output_parent(const PrescribedCheckpoint& disk) {
    try {
        const auto& root = reference_detail::RestartAccess::root(disk.source.input());
        const auto name = disk.save->parent.string();
        try {
            return checkpoint_native::directory(root, name, true);
        } catch (Code code) {
            if (!disk.resume || code != Code::InvalidInput)
                throw;
            // The interrupted run may already have committed earlier checkpoints.
            // Native publication still rejects duplicate destination numbers.
            return checkpoint_native::directory(root, name, false);
        }
    } catch (Code code) {
        throw Failure(code, "interval.checkpoint_parent");
    } catch (const reference_detail::Stop& error) {
        throw Failure(error.code, "interval.checkpoint_parent");
    }
}
struct SolvedPlate {
    coupled::j1::Conditions flow;
    StaticRun::Solution solution;
};
SolvedPlate equilibrium(const StaticInput& input, coupled::transfer::Key key,
                        const Rational& age_step, const StaticRunLimits& limits,
                        numeric::ExecutionBudget& execution, const std::stop_token& stop,
                        const CaseHistory::Anchor* prior = nullptr,
                        std::optional<CaseHistory::Tangent>* tangent = nullptr,
                        const BranchCorrection* arc = nullptr) {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "static.start");
    const auto& plate = input.plate();
    const auto& policy = input.numerics();
    const auto source = input.catalog().identity();
    if (!source || source->digest != policy.source.digest ||
        source->source.value != policy.source.source.value ||
        policy.requirements.digest != plate.input().data().requirements.digest)
        throw Failure(Code::StaleGeneration, "static.source");
    (void)take(execution.inspect(stop));
    auto flow = take(plate.input().conditions(key, age_step, limits.wake_intervals));
    const auto options = take(apply_static_policy(policy, limits.solver));
    namespace j1 = coupled::j1;
    StaticRun::Solution parent;
    if (plate.input().data().free_transport) {
        const auto criteria = take(transport_criteria(policy));
        if (prior) {
            const auto& speed = plate.input().data().speed;
            if (!tangent || prior->speed() <= 0 || speed <= prior->speed())
                throw Failure(Code::InvalidInput, "history.increment");
            if (arc && (prior->speed() < arc->lower || prior->speed() > arc->upper))
                throw Failure(Code::InvalidInput, "history.arc_parent");
            const Rational increment = (speed - prior->speed()) / prior->speed();
            const auto metric = take(BranchMetric::prepare(input, {16384, 100000}, stop));
            auto predicted = take(j1::predict_free(plate.trial(), prior->equilibrium(), flow,
                                                   increment, criteria, options, stop, &execution));
            const BranchDirection current{predicted.increment.value, predicted.increment.low,
                                          speed - prior->speed()};
            std::optional<Rational> alignment;
            if (const auto& previous = prior->tangent()) {
                alignment = take(metric.product({previous->high, previous->low, previous->speed},
                                                current, stop));
                if (*alignment <= 0)
                    throw Failure(Code::EigenCoverageUnresolved, "history.tangent_orientation");
            }
            const auto id = plate.seed().id;
            std::optional<j1::ArcResult> intermediate;
            if (arc) {
                const BranchPlane plane{{input, {id, predicted.free}, predicted.wake}, current};
                intermediate.emplace(
                    take(correct_branch(plane, key, *arc, limits.solver, stop, &execution)));
            }
            const auto& seed = intermediate ? intermediate->corrected.branch.free : predicted.free;
            const auto& wake = intermediate ? intermediate->corrected.wake : predicted.wake;
            auto corrected = take(j1::solve_free(plate.trial(), {id, seed}, flow, wake, criteria,
                                                 options, stop, &execution));
            // Measure the actual displacement, including the prescribed
            // speed increment, against the oriented predictor.
            const auto& origin = prior->equilibrium();
            const auto reverse = take(metric.offset(
                current, {input, {id, origin.branch.free}, origin.wake},
                {input, {id, corrected.branch.free}, corrected.wake}, stop, &prior->speed()));
            if (reverse >= 0)
                throw Failure(Code::EigenCoverageUnresolved, "history.branch_direction");
            tangent->emplace(CaseHistory::Tangent{std::move(predicted.increment.value),
                                                  std::move(predicted.increment.low), current.speed,
                                                  std::move(alignment), std::move(intermediate)});
            parent = std::move(corrected);
        } else {
            auto seed =
                take(j1::seed_free(plate.trial(), plate.seed(), flow, options.tangent.value, stop));
            parent = take(j1::solve_free(plate.trial(), plate.seed(), flow, seed, criteria, options,
                                         stop, &execution));
        }
    } else
        parent = take(j1::solve(plate.trial(), plate.seed(), flow, options, stop, &execution));
    (void)take(execution.inspect(stop));
    return {std::move(flow), std::move(parent)};
}
StaticRun solve_plate(const StaticInput& input, coupled::transfer::Key key,
                      const Rational& age_step, const StaticRunLimits& limits,
                      numeric::ExecutionBudget& execution, const std::stop_token& stop) {
    namespace j1 = coupled::j1;
    const auto& plate = input.plate();
    if (plate.input().data().window)
        throw Failure(Code::Unsupported, "static.flutter");
    auto [flow, parent] = equilibrium(input, key, age_step, limits, execution, stop);
    const auto* free = std::get_if<j1::FreeEquilibrium>(&parent);
    const j1::EquilibriumState& result = free ? free->branch : std::get<j1::Equilibrium>(parent);
    const auto& state = result.solution;
    const StaticSolutionView view{state.key,           {plate.seed().id, result.free},
                                  state.position,      state.residual,
                                  state.applied_width, state.wing};
    auto rows =
        take(observe_static_plate(input.catalog(), plate, flow, view, limits.observations, stop));
    return StaticRun{std::move(flow.step), std::move(parent), std::move(rows),
                     take(execution.inspect(stop))};
}
template <class T, class Operation>
numeric::Result<T> execute(const StaticInput& input, const StaticRunLimits& limits,
                           const std::stop_token& stop, Operation op) noexcept try {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "static.start");
    auto execution = take(numeric::ExecutionBudget::start(
        input.validated_at(), input.numerics().execution, {}, limits.host_nanoseconds));
    return op(execution);
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (Code code) {
    return std::unexpected(Failure(code, "static.policy"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "static.allocation"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "static.arithmetic"));
}
} // namespace
numeric::Result<StaticRun> run_static_plate(const StaticInput& input, coupled::transfer::Key key,
                                            const Rational& age_step, const StaticRunLimits& limits,
                                            const std::stop_token& stop) noexcept {
    return execute<StaticRun>(input, limits, stop, [&](auto& execution) {
        return solve_plate(input, key, age_step, limits, execution, stop);
    });
}
namespace {
numeric::WordPair material_step(const Rational& age_step) {
    const auto hi = age_step.convert_to<double>();
    if (!std::isfinite(hi))
        throw Failure(Code::PrecisionUnresolved, "initial.age");
    const auto lo = (age_step - Rational(hi)).convert_to<double>();
    if (!std::isfinite(lo) || Rational(hi) + Rational(lo) != age_step)
        throw Failure(Code::PrecisionUnresolved, "initial.age");
    return {hi, lo};
}
coupled::j1::TransientModel
material_model(const StaticInput& input, const coupled::j1::Conditions& a, numeric::WordPair step) {
    auto next = a.key;
    if (next.trial == std::numeric_limits<std::uint64_t>::max())
        throw Failure(Code::ResourceExceeded, "initial.trial");
    ++next.trial;
    const auto& plate = input.plate();
    return {{plate.trial(), plate.input().data().density, a.step},
            {next, a.chordwise, a.spanwise},
            {{next.model},
             next.generation,
             step,
             a.core_radius,
             plate.input().data().free_transport ? aero::detail::Transport::Free
                                                 : aero::detail::Transport::Prescribed},
            a.density};
}
template <class T, class Finish>
numeric::Result<T> with_initial(const PrescribedInput& source, coupled::transfer::Key key,
                                const StaticRunLimits& limits,
                                const coupled::j1::InitialLimits& initial_limits,
                                const std::stop_token& stop, Finish finish) noexcept {
    const auto& input = source.equilibrium();
    const auto& perturbation = source.perturbation();
    const auto& age_step = source.interval().step;
    return execute<T>(input, limits, stop, [&](auto& execution) {
        if (limits.wake_intervals == 0 || age_step <= 0)
            throw Failure(Code::InvalidInput, "initial.age");
        const auto step = material_step(age_step);
        auto steady = solve_plate(input, key, age_step, limits, execution, stop);
        const auto model = material_model(input, steady.branch().conditions, step);
        const auto& plate = input.plate();
        // Coupled static input admits no applied structural loads.
        const structure::PgValues load(plate.reference().size());
        const auto options = take(apply_static_policy(input.numerics(), limits.solver));
        namespace j1 = coupled::j1;
        const auto* free = std::get_if<j1::FreeEquilibrium>(&steady.equilibrium);
        auto initial = take(
            free ? j1::initialize_free_material(model, *free, perturbation.fields,
                                                perturbation.points, {plate.seed().id, load}, {},
                                                options.tangent.value, initial_limits, stop)
                 : j1::initialize_material(model, std::get<j1::Equilibrium>(steady.equilibrium),
                                           perturbation.fields, perturbation.points,
                                           {plate.seed().id, load}, {}, options.tangent.value,
                                           initial_limits, stop));
        return finish(
            PrescribedStart{std::move(steady), std::move(initial), take(execution.inspect(stop))},
            model, load, execution);
    });
}
} // namespace
CaseHistory::CaseHistory(std::unique_ptr<const StaticInput> source,
                         coupled::j1::TransientModel model, coupled::j1::TransientControls controls,
                         coupled::j1::TransientParent::Owner parent,
                         const coupled::j1::Conditions& a, numeric::ExecutionBudget&& clock,
                         std::size_t order)
    : source_(std::move(source)),
      model_(std::move(model)),
      controls_(std::move(controls)),
      velocity_(parent->current().position.size()),
      load_(source_->plate().reference().size()),
      endpoint_{parent,
                model_.grid.key,
                parent->current().time + model_.plate.step,
                {{parent->current().id, parent->current().position},
                 {parent->current().id, velocity_},
                 {parent->current().id, load_}},
                {},
                a.wind,
                a.origin},
      clock_(std::move(clock)),
      order_(order) {
    if (endpoint_.key.trial == std::numeric_limits<std::uint64_t>::max())
        throw Failure(Code::ResourceExceeded, "history.trial");
    ++endpoint_.key.trial;
    // Retire the oldest material row and label the new one at the
    // trailing edge. A fixed point retains the same positions by age.
    const auto rows = parent->wake()->rows();
    positions_.reserve(rows.size());
    for (const auto& row : rows) {
        auto id = row.id;
        ++id.epoch.value;
        positions_.push_back({id, row.position});
    }
    endpoint_.positions = positions_;
}
numeric::Result<CaseHistory::Owner>
CaseHistory::prepare(PrescribedInput&& raw, coupled::transfer::Key key,
                     const StaticRunLimits& limits, const coupled::j1::TransientControls& controls,
                     const std::stop_token& stop) noexcept {
    if (raw.interval().physical)
        return std::unexpected(Failure(Code::Unsupported, "history.equilibrium"));
    return prepare_equilibrium(std::move(raw.equilibrium_), &raw.interval().step, key, limits,
                               controls, stop);
}
numeric::Result<CaseHistory::Owner> CaseHistory::prepare_flutter(
    StaticInput&& raw, coupled::transfer::Key key, const StaticRunLimits& limits,
    const coupled::j1::TransientControls& controls, const std::stop_token& stop) noexcept {
    const auto& window = raw.plate().input().data().window;
    if (!window || window->intervals != limits.wake_intervals)
        return std::unexpected(Failure(Code::InvalidInput, "history.flutter_window"));
    return prepare_equilibrium(std::move(raw), nullptr, key, limits, controls, stop);
}
CaseHistory::Anchor::Anchor(const StaticInput& input, numeric::ExecutionRecord record,
                            coupled::j1::FreeEquilibrium&& equilibrium,
                            std::optional<Tangent>&& tangent,
                            std::optional<Regularity>&& regularity)
    : source_(input.numerics().source.digest),
      requirements_(input.numerics().requirements.digest),
      branch_(input.plate().input().data().branch),
      remaining_(record.limit.iterations - record.spent.iterations),
      start_(input.validated_at()),
      speed_(input.plate().input().data().speed),
      equilibrium_(std::move(equilibrium)),
      tangent_(std::move(tangent)),
      regularity_(std::move(regularity)) {}
numeric::Result<CaseHistory::Owner>
CaseHistory::continue_flutter(StaticInput&& raw, coupled::transfer::Key key,
                              const StaticRunLimits& limits,
                              const coupled::j1::TransientControls& controls, const Anchor& prior,
                              const std::stop_token& stop, const BranchCorrection* arc) noexcept {
    const auto& data = raw.plate().input().data();
    if (stop.stop_requested())
        return std::unexpected(Failure(Code::Cancelled, "history.continue"));
    if (!data.window || data.window->intervals != limits.wake_intervals ||
        data.branch != prior.branch_ || raw.numerics().source.digest != prior.source_ ||
        raw.numerics().requirements.digest != prior.requirements_ ||
        raw.validated_at() != prior.start_ ||
        limits.flutter_rank.has_value() != prior.regularity().has_value() ||
        raw.numerics().execution.iterations > prior.remaining_)
        return std::unexpected(Failure(Code::StaleGeneration, "history.continue"));
    return prepare_equilibrium(std::move(raw), nullptr, key, limits, controls, stop, &prior, arc);
}
CaseHistory::Regularity
CaseHistory::verify_point(const StaticInput& input, const coupled::j1::FreeEquilibrium& eq,
                          const coupled::j1::NewtonLimits& options, numeric::ComparisonLimits cap,
                          const std::stop_token& stop, const numeric::ExecutionBudget& clock) {
    using namespace schema_detail;
    const auto& fields = input.plate().input().data();
    if (!fields.projected_wind_gap)
        throw Failure(Code::StaleGeneration, "history.rank");
    const auto root = ExternalAccess::root(input.catalog());
    const auto bytes = integer(field(field(root, "resources"), "maximum_memory_bytes"));
    if (bytes <= 0)
        throw Failure(Code::ResourceExceeded, "history.rank");
    cap.bytes = std::min(cap.bytes, static_cast<std::uint64_t>(bytes));
    auto proof = take(coupled::j1::static_rank(input.plate().trial(), eq, fields.speed, options,
                                               cap, stop, &clock, *fields.projected_wind_gap));
    (void)take(clock.inspect(stop));
    return {std::move(proof.rank), proof.comparison_bytes, proof.comparison_actions};
}
numeric::Result<CaseHistory::Regularity>
CaseHistory::verify_regularity(const coupled::j1::NewtonLimits& solver,
                               numeric::ComparisonLimits cap,
                               const std::stop_token& stop) const noexcept try {
    (void)take(clock_.inspect(stop));
    if (!anchor_)
        throw Failure(Code::Unsupported, "history.rank");
    const auto options = take(apply_static_policy(source_->numerics(), solver));
    return verify_point(*source_, anchor_->equilibrium(), options, cap, stop, clock_);
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (Code code) {
    return std::unexpected(Failure(code, "history.rank"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "history.rank"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "history.rank"));
}
numeric::Result<std::unique_ptr<const CaseHistory>>
CaseHistory::replay_flutter(StaticInput&& raw, coupled::transfer::Key key,
                            const StaticRunLimits& limits,
                            const coupled::j1::TransientControls& controls, Parent restored,
                            const std::stop_token& stop) noexcept {
    const auto& data = raw.plate().input().data();
    if (!restored || !data.window || data.window->intervals != limits.wake_intervals ||
        !restored->matches(data.source.digest, data.requirements.digest, data.branch,
                           raw.validated_at(), raw.numerics().execution.iterations) ||
        restored->speed() != data.speed || restored->equilibrium().branch.conditions.key != key)
        return std::unexpected(Failure(Code::StaleGeneration, "history.replay"));
    return prepare_equilibrium(std::move(raw), nullptr, key, limits, controls, stop, nullptr,
                               nullptr, std::move(restored));
}
numeric::Result<CaseHistory::Owner>
CaseHistory::prepare_equilibrium(StaticInput&& raw, const Rational* transient_step,
                                 coupled::transfer::Key key, const StaticRunLimits& limits,
                                 const coupled::j1::TransientControls& controls,
                                 const std::stop_token& stop, const Anchor* prior,
                                 const BranchCorrection* arc, Parent restored) noexcept {
    namespace j1 = coupled::j1;
    return execute<Owner>(raw, limits, stop, [&](auto& clock) {
        if (!raw.plate().input().data().free_transport)
            throw Failure(Code::Unsupported, "history.equilibrium");
        auto source = std::make_unique<const StaticInput>(std::move(raw));
        const auto& input = *source;
        const auto& h =
            transient_step ? *transient_step : input.plate().input().data().window->step;
        const auto step = material_step(h);
        const auto& policy = input.numerics();
        const auto options = take(apply_static_policy(policy, limits.solver));
        auto c = controls;
        auto& g = c.endpoint.flow.growth;
        if (!std::isfinite(c.force_tolerance) || c.force_tolerance < 0 ||
            !std::isfinite(c.linear_fraction) || c.linear_fraction <= 0 || c.linear_fraction >= 1)
            throw Failure(Code::InvalidInput, "history.policy");
        const auto transport = take(material_transport(policy, h));
        if (g.transport) {
            auto tighten = [](double& limit, double bound) {
                if (!std::isfinite(limit) || limit < 0)
                    throw Failure(Code::InvalidInput, "history.transport");
                limit = std::min(limit, bound);
            };
            for (unsigned k = 0; k < 3; ++k) {
                tighten(g.transport->trapezoid[k], transport.trapezoid[k]);
                tighten(g.transport->bdf2[k], transport.bdf2[k]);
            }
        } else
            g.transport = transport;
        const Rational force =
            policy.absolute * *std::ranges::min_element(policy.scales.force_balance);
        if (Rational(c.force_tolerance) > force)
            c.force_tolerance = transport_detail::lower(force);
        auto& flow = c.endpoint.flow.velocity_scale;
        if (!std::isfinite(flow) || flow <= 0)
            throw Failure(Code::InvalidInput, "history.velocity");
        flow = std::min(flow, options.tangent.value.wing.velocity_scale);
        c.endpoint.plate.determinant_splits =
            std::min(c.endpoint.plate.determinant_splits, policy.maximum_subdivisions);
        const auto& plate = input.plate();
        const auto& fields = plate.input().data();
        const auto width = std::uint64_t{fields.spanwise} + 1;
        if (!limits.wake_intervals)
            throw Failure(Code::InvalidInput, "history.age");
        if (limits.wake_intervals > g.material_points / width ||
            limits.wake_intervals > fields.wake_capacity)
            throw Failure(Code::ResourceExceeded, "history.rows");
        structure::chart_detail::Work work{c.endpoint.plate.integration, stop};
        structure::chart_detail::storage<structure::PgTriple>(work, plate.seed().values.size(), 3);
        structure::chart_detail::storage<structure::PgTriple>(work, plate.reference().size(), 3);
        structure::chart_detail::storage<aero::detail::MaterialPosition>(
            work, width * limits.wake_intervals);
        work.charge(width * limits.wake_intervals);
        // Modal observations belong to the eigen packet. Do not try
        // to emit a flutter mode as a static point, force or reaction.
        std::optional<Tangent> tangent;
        std::optional<StaticRun::Solution> steady;
        if (!restored)
            steady.emplace(
                transient_step
                    ? solve_plate(input, key, h, limits, clock, stop).equilibrium
                    : equilibrium(input, key, h, limits, clock, stop, prior, &tangent, arc)
                          .solution);
        const auto& eq =
            restored ? restored->equilibrium() : std::get<j1::FreeEquilibrium>(*steady);
        std::optional<Regularity> regularity;
        if (!restored && !transient_step && limits.flutter_rank)
            regularity.emplace(verify_point(input, eq, options, *limits.flutter_rank, stop, clock));
        auto model = material_model(input, eq.branch.conditions, step);
        auto parent = take(j1::steady_free_parent(model, eq, options, c.endpoint, stop, &clock));
        const auto order = take(j1::history_dimension(model, parent));
        Owner result(new CaseHistory(std::move(source), std::move(model), std::move(c),
                                     std::move(parent), eq.branch.conditions, std::move(clock),
                                     order));
        const auto record = take(result->execution(stop));
        if (restored)
            result->anchor_ = std::move(restored);
        else if (!transient_step)
            result->anchor_ =
                Parent(new Anchor(input, record, std::get<j1::FreeEquilibrium>(std::move(*steady)),
                                  std::move(tangent), std::move(regularity)));
        return result;
    });
}
std::expected<numeric::ArnoldiCandidates, numeric::ArnoldiFailure>
CaseHistory::extract(const coupled::j1::HistoryScaling& scales, double projection_limit,
                     const numeric::ArnoldiRequest& request, numeric::ArnoldiLimits limits,
                     numeric::ActionQuota& quota, const std::stop_token& stop) noexcept {
    const numeric::ArnoldiDiagnostics empty{request.nev, request.ncv, {}, {}, {}, 0, 0, 0, 0};
    if (auto start = clock_.inspect(stop); !start)
        return std::unexpected(numeric::ArnoldiFailure{start.error(), empty});
    const auto& k = endpoint_.key;
    const auto& stamp = request.stamp;
    if (stamp.model != k.model || stamp.generation != k.generation || stamp.trial != k.trial)
        return std::unexpected(
            numeric::ArnoldiFailure{Failure(Code::StaleGeneration, "history.extract"), empty});
    if (scales.diagonal.size() != order_ || !std::isfinite(projection_limit) ||
        projection_limit < 0)
        return std::unexpected(
            numeric::ArnoldiFailure{Failure(Code::InvalidInput, "history.extract"), empty});
    const coupled::j1::RitzHistory op({model_,
                                       endpoint_,
                                       {endpoint_.parent->wake()->material_epoch().value},
                                       scales,
                                       controls_,
                                       stamp,
                                       &clock_,
                                       &workspace_},
                                      projection_limit);
    auto result = numeric::largest_magnitude(op, request, limits, quota, stop);
    if (result) {
        if (auto end = clock_.inspect(stop); !end)
            return std::unexpected(numeric::ArnoldiFailure{end.error(), result->diagnostics});
    }
    return result;
}
numeric::Result<coupled::j1::HistoryProduct>
CaseHistory::apply(std::span<const numeric::WordPair> values, const Rational& conversion,
                   const std::stop_token& stop,
                   const coupled::j1::HistoryVerification* comparison) noexcept {
    if (auto start = clock_.inspect(stop); !start)
        return std::unexpected(start.error());
    auto result = coupled::j1::apply_history_vector(
        model_, endpoint_, {endpoint_.parent->wake()->material_epoch().value}, values, conversion,
        controls_, stop, &clock_, &workspace_, comparison);
    if (auto end = clock_.inspect(stop); !end)
        return std::unexpected(end.error());
    return result;
}
numeric::Result<PrescribedStart> start_prescribed_plate(
    const PrescribedInput& source, coupled::transfer::Key key, const StaticRunLimits& limits,
    const coupled::j1::InitialLimits& initial_limits, const std::stop_token& stop) noexcept {
    return with_initial<PrescribedStart>(
        source, key, limits, initial_limits, stop,
        [](PrescribedStart start, const auto&, const auto&, auto&) { return start; });
}
numeric::Result<PrescribedRun>
run_prescribed_plate(const PrescribedInput& source, coupled::transfer::Key key,
                     const StaticRunLimits& limits,
                     const coupled::j1::InitialLimits& initial_limits,
                     const coupled::j1::AdvanceLimits& advance, const std::stop_token& stop,
                     PrescribedRecorder* recorder, const PrescribedCheckpoint* disk) noexcept try {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "interval.start");
    const auto& interval = source.interval();
    const auto& input = source.equilibrium();
    const auto capacity = input.plate().input().data().wake_capacity;
    const Rational count = interval.end / interval.step;
    if (count > interval.maximum_steps)
        throw Failure(Code::ResourceExceeded, "interval.steps");
    if (limits.wake_intervals > capacity || count > capacity - limits.wake_intervals)
        throw Failure(Code::ResourceExceeded, "interval.wake_rows");
    const auto steps = count.convert_to<std::uint64_t>();
    return with_initial<PrescribedRun>(
        source, key, limits, initial_limits, stop,
        [&](PrescribedStart start, const auto& model, const auto& load, auto& clock) {
            auto controls = advance;
            auto& solve = controls.solve;
            const auto& policy = input.numerics();
            solve.iterations = std::min({solve.iterations, policy.maximum_iterations, 30U});
            solve.line_trials = std::min({solve.line_trials, policy.maximum_line_searches, 12U});
            Rational fraction = 1;
            for (unsigned j = 1; j < solve.line_trials; ++j) {
                fraction /= 2;
                if (fraction < policy.minimum_step) {
                    solve.line_trials = j;
                    break;
                }
            }
            const auto& a = start.steady.branch().conditions;
            coupled::j1::AdvanceInput x{
                start.initial.parent, {input.plate().seed().id, load}, a.wind, a.origin};
            namespace j1 = coupled::j1;
            std::optional<j1::EndpointPolicy> replay;
            std::optional<J1Requirements> requirements;
            std::vector<j1::EndpointForcing> samples;
            std::optional<J1RunView> view;
            std::optional<j1::ParentHistory> prior;
            std::optional<reference_detail::Handle> directory;
            std::uint64_t first = 0;
            if (disk) {
                const auto& plan = disk->limits;
                const auto& rows = input.matched();
                const auto id = disk->source.input().catalog().identity();
                if (!rows || !id || id->digest != policy.source.digest ||
                    id->source.value != policy.source.source.value ||
                    (disk->save && !disk->save->every) || (!disk->save && !disk->resume))
                    throw Failure(Code::InvalidInput, "interval.checkpoint");
                if (steps > disk->forcing_bytes / sizeof(j1::EndpointForcing) ||
                    steps > samples.max_size())
                    throw Failure(Code::ResourceExceeded, "interval.forcing");
                requirements.emplace(J1Requirements{input.catalog(), *rows, plan.conversion.token,
                                                    plan.requirements});
                const auto& perturbation = source.perturbation();
                replay.emplace(j1::EndpointPolicy{
                    initial_limits,
                    {solve.endpoint, controls.max_unknowns, controls.work, 0,
                     Rational(solve.force_tolerance), controls.acceleration_gap},
                    std::make_shared<const j1::MaterialReplay>(j1::MaterialReplay{
                        start.steady.equilibrium, perturbation.fields, perturbation.points,
                        take(apply_static_policy(policy, limits.solver)).tangent.value})});
                const auto& state = start.initial.inherited.state;
                const j1::InitialForcing forcing{{{state.chart, state.free_position},
                                                  {state.chart, state.free_velocity},
                                                  x.load},
                                                 a.wind,
                                                 {}};
                samples.assign(static_cast<std::size_t>(steps),
                               j1::EndpointForcing{x.load, a.wind, a.origin});
                view.emplace(J1RunView{model, forcing, samples, *replay, controls, &*requirements});
                if (disk->resume) {
                    auto restored = take(resume_j1_standalone(*disk->resume, disk->source, *rows,
                                                              *view, input.validated_at(),
                                                              limits.host_nanoseconds, plan, stop));
                    clock = std::move(restored.execution);
                    x.parent = std::move(restored.endpoint.recovered.candidate);
                    prior.emplace(std::move(restored.endpoint.current));
                    first = x.parent->wake()->epoch().value;
                    if (!first || first >= steps ||
                        x.parent->current().time != interval.step * first ||
                        x.parent->wake()->material_epoch().value != limits.wake_intervals + first)
                        throw Failure(Code::InvalidInput, "interval.resume_range");
                }
                if (disk->save && disk->save->root == PrescribedCheckpoint::Root::Case)
                    directory.emplace(output_parent(*disk));
            }
            if (recorder && !first) {
                auto status = recorder->begin(model, start);
                if (!status)
                    throw status.error();
            }
            std::optional<coupled::j1::AcceptedStep> last;
            for (std::uint64_t n = first; n < steps; ++n) {
                auto next = coupled::j1::advance_transient(model, x, controls, stop, &clock);
                if (!next) {
                    auto failure = next.error();
                    failure.accepted = numeric::AcceptedId{n};
                    throw failure;
                }
                last.emplace(std::move(*next));
                x.parent = last->recovered.candidate;
                if (!x.parent || x.parent->current().time != interval.step * (n + 1) ||
                    x.parent->wake()->epoch().value != n + 1 ||
                    x.parent->wake()->material_epoch().value != limits.wake_intervals + n + 1)
                    throw Failure(Code::StaleGeneration, "interval.epoch");
                if (disk && disk->save)
                    try {
                        const auto& plan = disk->limits;
                        const auto& history = plan.stencil.history;
                        const auto stride = disk->save->every;
                        const auto index = n + 1;
                        if (index % stride == 0) {
                            j1::InitialHistory initial;
                            if (n == 0)
                                initial = take(j1::save_material_history(
                                    model, view->start, start.initial, *replay->material,
                                    initial_limits, history.start, stop));
                            if (n && !prior)
                                throw Failure(Code::StaleGeneration, "interval.predecessor");
                            const auto pred =
                                n ? j1::Predecessor{std::cref(*prior)}
                                  : j1::Predecessor{std::span<const unsigned char>(initial)};
                            const auto image = take(
                                j1::save_endpoint(model, pred, samples[static_cast<std::size_t>(n)],
                                                  last->step.endpoint, *replay, history, stop));
                            (void)take(save_j1_checkpoint(
                                disk->save->parent, index, *view, x.parent->grid().key, {index},
                                image, clock,
                                {plan.stencil, plan.fields, plan.acquisition.directory,
                                 directory ? &*directory : nullptr},
                                stop));
                        }
                        prior.reset();
                        if (index < steps && (index + 1) % stride == 0)
                            prior.emplace(take(j1::save_transient_parent(
                                model, last->step.endpoint, solve.endpoint, history.start.blocks,
                                stop)));
                    } catch (Failure& failure) {
                        failure.accepted = numeric::AcceptedId{n + 1};
                        throw;
                    }
                if (recorder) {
                    auto status = recorder->accept(model, *last, take(clock.inspect(stop)));
                    if (!status) {
                        auto failure = status.error();
                        failure.accepted = numeric::AcceptedId{n + 1};
                        throw failure;
                    }
                }
            }
            return PrescribedRun{std::move(start), std::move(last.value()),
                                 take(clock.inspect(stop))};
        });
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "interval.allocation"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "interval.arithmetic"));
}
} // namespace uvlas::io
