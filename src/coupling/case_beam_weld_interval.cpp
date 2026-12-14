#include "case_beam_weld_interval.hpp"

#include "case_beam_newton_private.hpp"
#include "case_pg_interval_private.hpp"
#include "enclosed_linear_private.hpp"
#include "io/si_case_detail.hpp"
#include "structure/pg_rank_storage.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace uvlas::coupling::detail {
namespace {
namespace p = aero::detail::p1;
namespace a = aero::detail;
namespace sd = structure::detail;
namespace bn = beam_newton;
namespace en = enclosed_linear;
using core::FailureCode;
using sd::partition_fail;
using sd::partition_index;
using sd::partition_take;
using I = BeamMassInterval;
using R = structure::ExactRational;
using Chain = std::span<const CaseBeamWeldMember>;
using Frame = CaseBeamWeldFrame;
using Clock = case_clock_detail::Grid;
using Coordinates = CaseBeamFirstChartCoordinates;
constexpr auto operation = core::Operation::AdvanceTrial;

template <class T>
T& require_value(std::optional<T>& slot) {
    if (!slot)
        partition_fail(FailureCode::StaleGeneration);
    return *slot;
}
template <class T>
const T& require_value(const std::optional<T>& slot) {
    if (!slot)
        partition_fail(FailureCode::StaleGeneration);
    return *slot;
}

struct Candidate {
    core::PlannedBuffer<std::optional<bn::Evaluated>> members;
    core::PlannedBuffer<I> residual;
    core::PlannedBuffer<CaseBeamWorldAccelerationBounds> physical;
    I merit{};
};

void require_coincident(const CaseBeamCurrentPlacement& first,
                        const CaseBeamCurrentPlacement& second) {
    if (first.ends[1].rotation != second.ends[0].rotation ||
        first.ends[1].origin_metres != second.ends[0].origin_metres ||
        first.chart_anchors[1] != second.chart_anchors[0])
        partition_fail(FailureCode::Unsupported);
}

core::EvaluationReport measure(const CaseBeamStepTrial& step, const std::array<double, 4>& bounds) {
    const auto& trial = step.trial();
    const auto& model = trial.model();
    const auto target = trial.target();
    const auto assess = [&](std::size_t i) {
        const auto req = model.requirements()[i];
        if (req.budget != 1.)
            partition_fail(FailureCode::InvalidInput);
        return partition_take(core::ErrorCertificate::assess(
            {req.observation, req.scope, target.numerical_generation, req.representation},
            req.budget, bounds[i]));
    };
    return partition_take(core::EvaluationReport::create(
        model, target, {assess(0), assess(1), assess(2), assess(3)}));
}
} // namespace

struct CaseBeamWeldIntegrator {
    const io::SiCase& source;
    Chain chain;
    CaseBeamMassGenerations generations;
    const Clock& clock;
    const CaseFlowClockLimits& clock_limits;
    const sd::BeamLogPrecision& log;
    const structure::PgReferenceLimits& geometry;
    const CaseBeamMassLimits& mass;
    const CaseBeamInitialStateAccuracy& accuracy;
    const CaseBeamEndpointBalanceRequest& correction;
    CaseBeamInertiaWorkspace& workspace;
    core::ResourcePlan& plan;
    const io::schema::Case& root;
    sd::ReferenceArithmetic& math;
    p::Work& work;
    const std::chrono::steady_clock::time_point start;
    const std::size_t order;
    core::Precision rep;
    core::PlannedBuffer<bn::Scales> scales{};
    std::uint64_t trial_id{}, generation{}, frame_count{1};
    std::size_t segment{};
    I tolerance{}, balance{}, projection{}, minimum{}, correction_bound{}, slope{}, wall{};
    double declared_absolute{}, declared_relative{};
    a::LocalRootScratch rounding{};

    template <class T>
    auto buffer(std::size_t n) {
        return partition_take(plan.allocate<T>(partition_index(n), operation));
    }
    void check() {
        math.cancel();
        const auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(
                            std::chrono::steady_clock::now() - start)
                            .count();
        if (p::compare(p::integer(ns).upper, wall.lower) >= 0)
            partition_fail(FailureCode::ResourceExceeded);
    }
    I from(const R& x) {
        return case_pg_intervals::rational(x, geometry.algebra.maximum_value_bits, work);
    }
    I parameter(const auto& field, io::SchemaDimension units = {}) {
        const auto recipe = partition_take(source.quantity(field)).recipe;
        if (recipe.pi_power != 0 || recipe.dimensions.exponents != units.exponents)
            partition_fail(FailureCode::Unsupported);
        return from(partition_take(io::materialize_rational(recipe, math.leaf_limits, plan)));
    }
    double norm(const I& value, const I& cap) {
        if (p::compare(cap.lower, {}) <= 0)
            partition_fail(FailureCode::InvalidInput);
        return en::outward_word(p::divide(p::absolute(value), cap, work).upper);
    }
    [[nodiscard]] const bn::Scales& scale(std::size_t i) const {
        return scales.values()[i / 6];
    }
    double force_norm(std::span<const I> values) {
        double result{};
        for (std::size_t j = 0; j < order; ++j)
            result = std::max(result,
                              norm(values[j], p::multiply(balance, scale(j).force[j % 6], work)));
        return result;
    }
    [[nodiscard]] const Clock::Interval& grid() const {
        return clock.intervals.values()[segment];
    }
    void prepare() {
        const auto limits = root.resources.record();
        const auto intervals = clock.intervals.values();
        if (chain.empty() || intervals.empty() || grid().begin.sign() != 0 ||
            grid().restart != CaseClockRestart::ItemInitial)
            partition_fail(FailureCode::Unsupported);
        if (intervals.size() > clock_limits.maximum_intervals ||
            plan.byte_limit() > limits.maximum_memory_bytes.unsigned_value())
            partition_fail(FailureCode::ResourceExceeded);
        // Grid owns writable buffers. Reconstruct the Case grid before using
        // it as both the requested and the current clock at individual stages.
        const auto expected = partition_take(prepare_case_reference_clock(
            source, clock.stamp, clock_limits, geometry.maximum_scalar_operations, plan,
            mass.cancellation));
        if (expected.intervals.size() != intervals.size() ||
            !io::detail::same_identity(expected.source, clock.source))
            partition_fail(FailureCode::StaleGeneration);
        std::uint64_t steps{};
        for (std::size_t i = 0; i < intervals.size(); ++i) {
            const auto& current = intervals[i];
            const auto& required = expected.intervals.values()[i];
            if (current.begin != required.begin || current.end != required.end ||
                current.step != required.step || current.steps != required.steps ||
                current.restart != required.restart)
                partition_fail(FailureCode::StaleGeneration);
            if (i && current.restart == CaseClockRestart::ItemChartChange) {
                if (current.step != intervals[i - 1].step)
                    partition_fail(FailureCode::InvalidInput);
            } else if (i) {
                if (current.restart != CaseClockRestart::ItemStepChange &&
                    current.restart != CaseClockRestart::ItemEvent)
                    partition_fail(FailureCode::Unsupported);
                frame_count = sd::partition_add(frame_count, 1);
            }
            steps = sd::partition_add(steps, current.steps);
            if (current.steps > clock_limits.maximum_steps_per_interval ||
                steps > limits.maximum_steps.unsigned_value() ||
                steps > limits.maximum_total_iterations.unsigned_value())
                partition_fail(FailureCode::ResourceExceeded);
        }
        frame_count = sd::partition_add(frame_count, steps);
        const auto& declared = correction.scales;
        if (declared.unknown.size() != order || declared.residual.size() != order ||
            declared.unknown_units.size() != order || declared.residual_units.size() != order)
            partition_fail(FailureCode::InvalidInput);
        const auto settings = root.numerics.record();
        const auto newton = settings.newton.record();
        wall = p::multiply(parameter(limits.maximum_wall_seconds, {{0, 0, 1, 0}}),
                           p::integer(1000000000), work);
        tolerance = parameter(newton.absolute);
        balance = en::finite_word(case_beam_force_balance_fraction);
        if (p::compare(tolerance.lower, balance.lower) < 0)
            balance = tolerance;
        correction_bound = parameter(newton.correction);
        minimum = parameter(newton.minimum_step);
        projection = parameter(settings.precision.record().projection_absolute);
        declared_absolute = std::nextafter(en::outward_word(projection.lower), 0.);
        declared_relative = std::nextafter(
            en::outward_word(parameter(settings.precision.record().projection_relative).lower), 0.);
        scales = buffer<bn::Scales>(chain.size());
        for (std::size_t i = 0; i < chain.size(); ++i) {
            const auto& member = chain[i];
            const auto& state = member.trial;
            const auto& model = state.trial().model();
            if (model.requirements()[0].representation != rep)
                partition_fail(FailureCode::StaleGeneration);
            if (i)
                require_coincident(chain[i - 1].trial.placement(), state.placement());
            trial_id = std::max(trial_id, state.trial().target().trial.value());
            generation = std::max(generation, state.trial().target().numerical_generation.value());
            scales.values()[i] = bn::case_scales(source, root, state.placement().beam, math, work);
        }
        check();
    }

    void initialize(Frame& frame) {
        auto initial = partition_take(
            recover_case_weld_acceleration(source, chain, generations, clock, clock_limits, log,
                                           geometry, mass, accuracy, workspace, plan));
        frame.physical = std::move(initial.world);
        auto residual = buffer<I>(order);
        for (std::size_t i = 0; i <= chain.size(); ++i) {
            const auto& row = initial.balance.nodes.values()[i ? 2 * i - 1 : 0];
            for (std::size_t k = 0; k < 6; ++k)
                (i ? residual.values()[6 * (i - 1) + k] : frame.reaction[k]) =
                    k < 3 ? row.force_newtons[k] : row.moment_newton_metres[k - 3];
        }
        frame.qualification[0] = force_norm(residual.values());
        frame.states = buffer<std::optional<CaseBeamStepState>>(chain.size());
        for (std::size_t i = 0; i < chain.size(); ++i) {
            const auto& member = chain[i];
            const auto& original = member.trial.trial();
            auto nodes = partition_take(
                prepare_case_weld_member_nodes(source, member.reference, geometry, plan));
            auto step = partition_take(CaseBeamStepTrial::initial(
                original.model(), original.target().trial, original.target().numerical_generation,
                member.reference, generations, member.trial.velocity().time, std::move(nodes), rep,
                geometry, plan));
            if (step.trial().target() != original.target())
                partition_fail(FailureCode::StaleGeneration);
            auto report = measure(step, frame.qualification);
            const auto id = sd::partition_add(1, sd::partition_mul(i, frame_count));
            frame.states.values()[i].emplace(partition_take(
                step.commit_initial(report, core::AcceptedStateId{id}, mass.cancellation)));
        }
        check();
    }
    Candidate evaluate(std::span<const Coordinates> coordinates, const Frame& parent,
                       const Frame* older, std::uint64_t step) {
        Candidate out{buffer<std::optional<bn::Evaluated>>(chain.size()), buffer<I>(order + 6), {}};
        const auto angular = [&](const auto& values) {
            const auto first = values.begin() + 3;
            return p::multiply(projection,
                               *std::min_element(first, first + 3,
                                                 [](const auto& x, const auto& y) {
                                                     return p::compare(x.lower, y.lower) < 0;
                                                 }),
                               work);
        };
        for (std::size_t i = 0; i < chain.size(); ++i) {
            check();
            const auto& member = chain[i];
            const auto& ref = member.reference;
            const auto& prev = require_value(parent.states.values()[i]);
            const auto& old = older ? require_value(older->states.values()[i]) : prev;
            const auto& s = scales.values()[i];
            const CaseBeamFirstProjectionLimits budget{angular(s.placement), angular(s.velocity)};
            std::array<Coordinates, 2> local;
            for (std::size_t n = 0; n < 2; ++n)
                for (std::size_t j = 0; j < 3; ++j) {
                    local[n].translation_metres[j] =
                        math.copy(coordinates[i + n].translation_metres[j]);
                    local[n].right_increment_radians[j] =
                        math.copy(coordinates[i + n].right_increment_radians[j]);
                }
            auto nodes = partition_take(
                older ? resolve_case_beam_bdf2_candidate(prev, old, grid().step, local, rep, budget,
                                                         geometry, mass, plan)
                      : resolve_case_beam_first_candidate(prev, grid().step, local, rep, budget,
                                                          geometry, mass, plan));
            trial_id = sd::partition_add(trial_id, 1);
            generation = sd::partition_add(generation, 1);
            using Side = a::pchip::RequestedSide;
            auto trial = partition_take(CaseBeamStepTrial::begin(
                prev, core::TrialId{trial_id}, core::NumericalGeneration{generation}, ref,
                generations,
                {clock.stamp, segment, step, step == grid().steps ? Side::Left : Side::Automatic},
                std::move(nodes), rep, geometry, plan, &clock));
            if (i)
                require_coincident(require_value(out.members.values()[i - 1]).trial.placement(),
                                   trial.placement());
            const std::array poses{prev.history(), old.history()};
            const std::array velocities{poses[0].velocity, poses[1].velocity};
            auto stage = partition_take(
                older ? CaseBeamInertiaNewton::prepare(ref, trial.placement(), generations, clock,
                                                       trial.trial(), trial.velocity(), velocities,
                                                       clock_limits, log, geometry, mass, plan,
                                                       &source)
                      : CaseBeamInertiaNewton::prepare_first_with_history(
                            ref, trial.placement(), generations, clock, trial.trial(),
                            trial.velocity(), prev.placement(), prev.velocity(),
                            poses[0].velocity.accepted, grid().begin,
                            {parent.physical.values()[2 * i], parent.physical.values()[2 * i + 1]},
                            clock_limits, log, geometry, mass, plan, source));
            auto kinematic = partition_take(older ? evaluate_case_beam_bdf2_kinematics(
                                                        ref, trial.placement(), generations, clock,
                                                        trial.trial(), trial.velocity(), poses,
                                                        clock_limits, log, geometry, mass, plan)
                                                  : stage.first_kinematics(trial.trial()));
            auto action = partition_take(
                stage.apply_structure(trial.trial(), generations, member.law, {}, mass, workspace));
            for (std::size_t k = 0; k < 12; ++k) {
                auto& entry = out.residual.values()[6 * i + k];
                entry = p::add(entry, bn::force_row(action.ends, k), work);
            }
            out.members.values()[i].emplace(std::move(trial), std::move(stage),
                                            std::move(kinematic), std::move(action));
        }
        for (std::size_t j = 0; j < order; ++j) {
            const auto scaled =
                p::divide(out.residual.values()[6 + j], scale(j).force[j % 6], work);
            out.merit = p::add(out.merit, p::scale(p::multiply(scaled, scaled, work), -1), work);
        }
        return out;
    }

    struct Correction {
        core::PlannedBuffer<I> values;
        double maximum{};
        I descent{};
    };

    Correction solve(const Candidate& state, const R& seconds) {
        using Slot = std::optional<a::ScaledEnclosure>;
        auto matrix = buffer<Slot>(sd::partition_mul(order, order));
        auto load = buffer<Slot>(order);
        auto assembled = buffer<I>(sd::partition_mul(order, order));
        for (std::size_t i = 0; i < chain.size(); ++i) {
            const auto& item = require_value(state.members.values()[i]);
            const std::size_t first = i == 0 ? 6 : 0;
            for (std::size_t k = first; k < 12; ++k) {
                check();
                std::array<I, 12> basis{};
                basis[k] = p::integer(1);
                const auto action =
                    bn::eliminated_action(item.stage, item.trial.trial(), generations, chain[i].law,
                                          basis, slope, mass, workspace, work);
                for (std::size_t j = first; j < 12; ++j) {
                    auto& coefficient = assembled.values()[(6 * i + j - 6) * order + 6 * i + k - 6];
                    coefficient = p::add(coefficient, bn::force_row(action.direction, j), work);
                }
            }
        }
        for (std::size_t i = 0; i < assembled.size(); ++i)
            matrix.values()[i].emplace(
                a::enclose_p1_value(assembled.values()[i], core::Precision::TwoWord, rounding));
        for (std::size_t j = 0; j < order; ++j)
            load.values()[j].emplace(
                a::enclose_p1_value(p::negate(state.residual.values()[6 + j], work),
                                    core::Precision::TwoWord, rounding));
        J1InitialRows system;
        system.layout = {order, 0, 0};
        system.mass = matrix.values();
        system.force = load.values();
        const auto time = a::enclose_p1_value(from(seconds), core::Precision::Binary64, rounding);
        const auto target = require_value(state.members.values().back()).trial.trial().target();
        auto policy = correction;
        policy.original.matrix_projection =
            std::min(policy.original.matrix_projection, declared_absolute);
        policy.original.rhs_projection =
            std::min(policy.original.rhs_projection, declared_absolute);
        auto& context = policy.scales.context;
        context.time = std::scalbn(std::get<a::SingleWord>(time.center()).value, time.exponent());
        context.trial = target.trial;
        context.cache.fingerprint = target.model;
        context.cache.model = target.model_generation;
        context.cache.matrix = target.numerical_generation;
        context.cache.chart = generations.chart;
        context.cache.interval = core::TimeIntervalGeneration{
            sd::partition_add(context.cache.interval.value(), segment)};
        context.cache.precision = generations.precision;
        auto solved = partition_take(solve_j1_endpoint_balance(
            system, policy.scales, policy.precision, policy.algebraic, policy.linear_limits,
            policy.original, policy.rhs, work.limit - work.used, plan, mass.cancellation,
            policy.refinement, {declared_relative, declared_relative}));
        work.used += solved.interval_steps;
        Correction result{buffer<I>(order)};
        auto delta = result.values.values();
        std::visit(
            [&](const auto& values) {
                for (std::size_t j = 0; j < order; ++j)
                    if constexpr (requires { values.lo; })
                        delta[j] = en::word_enclosure(
                            a::DoubleWord{values.hi.values()[j], values.lo.values()[j]}, work);
                    else
                        delta[j] = en::finite_word(values.values.values()[j]);
            },
            solved.acceleration_and_multipliers.values().storage());
        for (std::size_t j = 0; j < order; ++j) {
            const auto& s = scale(j);
            result.maximum =
                std::max(result.maximum,
                         norm(delta[j], p::multiply(correction_bound, s.placement[j % 6], work)));
            I action{};
            for (std::size_t k = 0; k < order; ++k)
                action = p::add(
                    action, p::multiply(assembled.values()[j * order + k], delta[k], work), work);
            const auto effort = s.force[j % 6];
            result.descent =
                p::add(result.descent,
                       p::multiply(p::divide(state.residual.values()[6 + j], effort, work),
                                   p::divide(action, effort, work), work),
                       work);
        }
        return result;
    }
    // At a moving endpoint angular acceleration is not the BDF derivative.
    // Solve in the *shared chart* then restore the bias in the world frame.
    double recover(Candidate& state, std::array<I, 6>& reaction) {
        return recover(state.physical, reaction, [&](std::size_t i) -> const CaseBeamStepTrial& {
            return require_value(state.members.values()[i]).trial;
        });
    }
    double recover(core::PlannedBuffer<CaseBeamWorldAccelerationBounds>& physical,
                   std::array<I, 6>& reaction, const auto& trial) {
        auto matrix = buffer<I>(sd::partition_mul(order, order));
        auto rhs = buffer<I>(order);
        auto original = buffer<I>(order + 6);
        physical = buffer<CaseBeamWorldAccelerationBounds>(2 * chain.size());
        const auto evaluate_mass =
            [&](std::size_t i, const std::array<CaseBeamAccelerationDirection, 2>& direction,
                const CaseBeamInitialDenseScales* dense) {
                check();
                const auto& candidate = trial(i);
                auto out = partition_take(CaseBeamInertiaNewton::evaluate_initial(
                    source, chain[i].reference, chain[i].law, candidate.placement(), generations,
                    clock, candidate.trial(), candidate.velocity(), direction, clock_limits, log,
                    geometry, mass, workspace, plan, dense));
                if (i == 0)
                    bn::check_clamp(out.constraints, work);
                else if (out.constraints.rows.size() != 0)
                    partition_fail(FailureCode::Unsupported);
                return out;
            };
        for (std::size_t i = 0; i < chain.size(); ++i) {
            std::array<I, 6> clamp;
            clamp.fill(p::integer(1));
            CaseBeamInitialDenseScales dense{
                {}, i == 0 ? std::span<const I>{clamp} : std::span<const I>{}};
            dense.acceleration.fill(p::integer(1));
            const auto response = evaluate_mass(i, {}, &dense);
            if (!response.dense_mass)
                partition_fail(FailureCode::InvalidInput);
            const auto block = response.dense_mass->row_major.values();
            const std::size_t first = i == 0 ? 6 : 0;
            for (std::size_t j = first; j < 12; ++j) {
                const auto row = 6 * i + j - 6;
                rhs.values()[row] =
                    p::subtract(rhs.values()[row],
                                bn::force_row(response.residual_at_zero_acceleration, j), work);
                for (std::size_t k = first; k < 12; ++k) {
                    auto& entry = matrix.values()[row * order + 6 * i + k - 6];
                    entry = p::add(entry, block[12 * j + k], work);
                }
            }
        }
        bn::solve_weld_mass(matrix.values(), rhs.values(), work);
        for (std::size_t i = 0; i < chain.size(); ++i) {
            std::array<CaseBeamAccelerationDirection, 2> direction{};
            const std::size_t first = i == 0 ? 6 : 0;
            int exponent{};
            for (std::size_t j = first; j < 12; ++j) {
                const auto v = en::outward_word(p::absolute(rhs.values()[6 * i + j - 6]).upper);
                if (!std::isfinite(v))
                    partition_fail(FailureCode::PrecisionUnresolved);
                int power{};
                static_cast<void>(std::frexp(v, &power));
                exponent = std::max(exponent, power);
            }
            for (std::size_t j = first; j < 12; ++j) {
                const auto& value = rhs.values()[6 * i + j - 6];
                auto& end = direction[j / 6];
                (j % 6 < 3 ? end.world_metres_per_second_squared
                           : end.right_chart_radians_per_second_squared)[j % 3] =
                    p::scale(value, -exponent);
            }
            const auto response = evaluate_mass(i, direction, nullptr);
            for (std::size_t j = 0; j < 12; ++j) {
                auto& row = original.values()[6 * i + j];
                row =
                    p::add(row,
                           p::add(bn::force_row(response.residual_at_zero_acceleration, j),
                                  p::scale(bn::force_row(response.mass_action, j), exponent), work),
                           work);
                if (j % 6 < 3) {
                    auto& out = physical.values()[2 * i + j / 6];
                    const auto& angular = response.angular_acceleration[j / 6];
                    out.translation_metres_per_second_squared[j % 3] =
                        p::scale(direction[j / 6].world_metres_per_second_squared[j % 3], exponent);
                    out.spatial_rotation_radians_per_second_squared[j % 3] =
                        p::add(angular.world_bias[j % 3],
                               p::scale(angular.world_direction[j % 3], exponent), work);
                }
            }
        }
        // At theta=0 the right chart torque transforms by the clamp rotation.
        const auto& rotation = trial(0).placement().ends[0].rotation;
        for (std::size_t j = 0; j < 3; ++j) {
            reaction[j] = original.values()[j];
            reaction[j + 3] = {};
            for (std::size_t k = 0; k < 3; ++k)
                reaction[j + 3] = p::add(
                    reaction[j + 3],
                    p::multiply(from(rotation[3 * j + k]), original.values()[k + 3], work), work);
        }
        return force_norm(original.values().subspan(6));
    }
    double kinematics(const Candidate& state) {
        double bound{};
        for (std::size_t i = 0; i < chain.size(); ++i) {
            const auto& item = require_value(state.members.values()[i]);
            if (item.trial.trial().target() != item.kinematic.target ||
                item.momentum.target != item.kinematic.target)
                partition_fail(FailureCode::StaleGeneration);
            for (std::size_t j = 0; j < 12; ++j) {
                const auto& end = item.kinematic.ends[j / 6];
                const auto& v = j % 6 < 3 ? end.world_metres_per_second[j % 3]
                                          : end.right_chart_radians_per_second[j % 3];
                bound = std::max(
                    bound, norm(v, p::multiply(tolerance, scales.values()[i].velocity[j], work)));
            }
        }
        return bound;
    }
    [[nodiscard]] bool split_after() const {
        return segment + 1 < clock.intervals.size() &&
               clock.intervals.values()[segment + 1].restart != CaseClockRestart::ItemChartChange;
    }

    void observe(Candidate& state, Candidate* previous, const R& time, Frame& frame, bool exact) {
        frame.observations = buffer<std::optional<CaseBeamFirstPoint>>(root.observations.size());
        const auto sample = [](const Candidate& c, std::size_t i) {
            return CaseBeamPhysicalSample{
                require_value(c.members.values()[i]).trial.trial().target(),
                {c.physical.values()[2 * i], c.physical.values()[2 * i + 1]}};
        };
        for (std::size_t i = 0; i < chain.size(); ++i) {
            const auto& ref = partition_take(chain[i].reference.view()).get();
            const auto& now = require_value(state.members.values()[i]);
            const auto* before = previous ? &require_value(previous->members.values()[i]) : nullptr;
            std::optional<CaseBeamPhysicalSample> old;
            if (previous && previous->physical.size())
                old.emplace(sample(*previous, i));
            auto result = bn::assess_member_points(
                source, root, ref, time, now.trial, now.stage, before, generations, mass, workspace,
                exact, rep, geometry, math, work, plan, sample(state, i), old ? &*old : nullptr,
                split_after() && now.trial.velocity().time.step == grid().steps);
            frame.qualification[3] = std::max(frame.qualification[3], result.maximum);
            for (std::size_t j = 0; j < result.points.size(); ++j)
                if (result.points.values()[j])
                    frame.observations.values()[j] = result.points.values()[j];
        }
    }
    void advance(Frame& out, const Frame& parent, const Frame* older, std::uint64_t step,
                 std::uint64_t& spent) {
        const auto newton = root.numerics.record().newton.record();
        const auto total = root.resources.record().maximum_total_iterations.unsigned_value();
        if (spent >= total)
            partition_fail(FailureCode::ResourceExceeded);
        auto x = buffer<Coordinates>(chain.size() + 1);
        auto state = evaluate(x.values(), parent, older, step);
        const auto time = partition_take(evaluate_case_reference_clock(
            clock, clock, require_value(state.members.values()[0]).trial.velocity().time,
            clock_limits, plan, mass.cancellation));
        std::optional<Candidate> previous;
        const auto limit = std::min(newton.maximum_iterations.unsigned_value(), total - spent);
        for (std::uint64_t iteration = 0; iteration < limit; ++iteration) {
            check();
            ++spent;
            const auto delta = solve(state, time.seconds);
            auto& upper = out.qualification;
            upper = {force_norm(state.residual.values().subspan(6)), 0., kinematics(state),
                     delta.maximum};
            if (*std::ranges::max_element(upper) <= 1.) {
                upper[0] = std::max(upper[0], recover(state, out.reaction));
                if (upper[0] > 1.)
                    partition_fail(FailureCode::LinearUnconverged);
                if (previous && previous->physical.size() == 0) {
                    for (std::size_t k = 0; k < root.observations.size(); ++k) {
                        const auto entry =
                            partition_take(root.observations.at(partition_index(k))).record();
                        const auto* point = std::get_if<io::schema::ObservationPoint>(&entry);
                        if (point && point->quantity.text() == "acceleration") {
                            if (step == grid().steps && split_after() &&
                                point->comparison.record().side.text() == "right")
                                continue;
                            const auto window = point->comparison.record().window;
                            const auto field = partition_take(window.at(0));
                            const auto recipe = partition_take(source.quantity(field)).recipe;
                            const io::SchemaDimension seconds{{0, 0, 1, 0}};
                            if (recipe.pi_power != 0 ||
                                recipe.dimensions.exponents != seconds.exponents)
                                partition_fail(FailureCode::Unsupported);
                            const auto instant = partition_take(
                                io::materialize_rational(recipe, math.leaf_limits, plan));
                            if (instant != time.seconds)
                                continue;
                            std::array<I, 6> unused;
                            if (recover(*previous, unused) > 1.)
                                partition_fail(FailureCode::LinearUnconverged);
                            break;
                        }
                    }
                }
                observe(state, previous ? &*previous : nullptr, time.seconds, out,
                        delta.maximum == 0.);
                if (upper[3] <= 1.) {
                    out.states = buffer<std::optional<CaseBeamStepState>>(chain.size());
                    out.physical = std::move(state.physical);
                    out.iterations = iteration + 1;
                    for (std::size_t i = 0; i < chain.size(); ++i) {
                        auto& trial = require_value(state.members.values()[i]).trial;
                        auto report = measure(trial, upper);
                        out.states.values()[i].emplace(partition_take(trial.commit(
                            require_value(parent.states.values()[i]), report, mass.cancellation)));
                    }
                    check();
                    return;
                }
            }
            if (p::compare(delta.descent.upper, {}) >= 0)
                partition_fail(FailureCode::NonlinearUnconverged);
            bool accepted{};
            for (std::uint64_t line = 0;
                 line < newton.maximum_line_searches.unsigned_value() && line <= 1074; ++line) {
                const auto alpha = p::scale(p::integer(1), -static_cast<int>(line));
                if (p::compare(alpha.lower, minimum.lower) < 0)
                    break;
                auto next = buffer<Coordinates>(chain.size() + 1);
                for (std::size_t j = 0; j < order; ++j) {
                    const auto entry = [&](Coordinates& c) -> R& {
                        return (j % 6 < 3 ? c.translation_metres
                                          : c.right_increment_radians)[j % 3];
                    };
                    entry(next.values()[j / 6 + 1]) =
                        math.add(entry(x.values()[j / 6 + 1]),
                                 bn::retained(p::multiply(alpha, delta.values.values()[j], work),
                                              rep, rounding, math));
                }
                try {
                    auto candidate = evaluate(next.values(), parent, older, step);
                    const auto armijo =
                        p::add(state.merit,
                               p::multiply(p::multiply(en::finite_word(1e-4), alpha, work),
                                           delta.descent, work),
                               work);
                    if (p::compare(candidate.merit.upper, armijo.lower) > 0)
                        continue;
                    previous.emplace(std::move(state));
                    state = std::move(candidate);
                    x = std::move(next);
                    accepted = true;
                    break;
                } catch (const sd::PartitionAbort& error) {
                    if (error.failure.code != FailureCode::GeometryInvalid &&
                        error.failure.code != FailureCode::ChartSingular)
                        throw;
                }
            }
            if (!accepted)
                partition_fail(FailureCode::NonlinearUnconverged);
        }
        partition_fail(spent == total ? FailureCode::ResourceExceeded
                                      : FailureCode::NonlinearUnconverged);
    }

    // A physical restart keeps poses and world twists, but the new
    // interval owns the right-hand load, acceleration and reaction.
    void restart(Frame& right, const Frame& left) {
        auto trials = buffer<std::optional<CaseBeamStepTrial>>(chain.size());
        const auto current = [&](std::size_t i) -> CaseBeamStepTrial& {
            return require_value(trials.values()[i]);
        };
        for (std::size_t i = 0; i < chain.size(); ++i) {
            check();
            const auto& parent = require_value(left.states.values()[i]);
            const auto copy = [&](const auto& value) -> CaseBeamPhysicalInterval {
                return {math.copy(value.lower), math.copy(value.upper)};
            };
            std::array<CaseBeamPhysicalNode, 2> nodes;
            for (std::size_t n = 0; n < 2; ++n) {
                const auto& pose = parent.placement().ends[n];
                const auto& speed = parent.velocity().ends[n];
                auto& node = nodes[n];
                for (std::size_t k = 0; k < 3; ++k) {
                    node.pose.origin_metres[k] = math.copy(pose.origin_metres[k]);
                    node.velocity.translation_metres_per_second[k] =
                        copy(speed.translation_metres_per_second[k]);
                    node.velocity.spatial_rotation_radians_per_second[k] =
                        copy(speed.spatial_rotation_radians_per_second[k]);
                }
                for (std::size_t k = 0; k < 9; ++k) {
                    node.pose.rotation[k] = math.copy(pose.rotation[k]);
                    node.anchor[k] = math.copy(pose.rotation[k]);
                }
            }
            trial_id = sd::partition_add(trial_id, 1);
            generation = sd::partition_add(generation, 1);
            trials.values()[i].emplace(partition_take(CaseBeamStepTrial::make(
                parent.accepted().model(), &parent, core::TrialId{trial_id},
                core::NumericalGeneration{generation}, chain[i].reference, generations,
                {clock.stamp, segment, 0, a::pchip::RequestedSide::Right}, std::move(nodes), rep,
                geometry, plan, true, &clock)));
            if (i)
                require_coincident(current(i - 1).placement(), current(i).placement());
        }
        right.qualification[0] = recover(right.physical, right.reaction, current);
        right.states = buffer<std::optional<CaseBeamStepState>>(chain.size());
        right.observations = buffer<std::optional<CaseBeamFirstPoint>>(root.observations.size());
        for (std::size_t i = 0; i < chain.size(); ++i) {
            const auto& candidate = current(i);
            const CaseBeamPhysicalSample sample{
                candidate.trial().target(),
                {right.physical.values()[2 * i], right.physical.values()[2 * i + 1]}};
            const auto& reference = chain[i].reference;
            const auto stage = partition_take(CaseBeamInertiaNewton::prepare_at_acceleration(
                reference, candidate.placement(), generations, clock, candidate.trial(),
                candidate.velocity(), sample.world, clock_limits, log, geometry, mass, plan,
                &source));
            const auto points = bn::assess_member_points(
                source, root, partition_take(reference.view()).get(), grid().begin, candidate,
                stage, nullptr, generations, mass, workspace, true, rep, geometry, math, work, plan,
                sample, nullptr, true);
            right.qualification[3] = std::max(right.qualification[3], points.maximum);
            for (std::size_t j = 0; j < points.points.size(); ++j)
                if (points.points.values()[j])
                    right.observations.values()[j] = points.points.values()[j];
        }
        for (std::size_t i = 0; i < chain.size(); ++i) {
            auto& trial = current(i);
            const auto report = measure(trial, right.qualification);
            right.states.values()[i].emplace(partition_take(
                trial.commit(require_value(left.states.values()[i]), report, mass.cancellation)));
        }
        check();
    }
    CaseBeamWeldInterval run() {
        prepare();
        CaseBeamWeldInterval result{buffer<Frame>(frame_count)};
        auto frames = result.frames.values();
        initialize(frames.front());
        std::size_t n = 1;
        for (segment = 0; segment < clock.intervals.size(); ++segment) {
            const bool chart = grid().restart == CaseClockRestart::ItemChartChange;
            if (chart)
                generations.chart =
                    core::ChartGeneration{sd::partition_add(generations.chart.value(), 1)};
            else if (segment) {
                restart(frames[n], frames[n - 1]);
                ++n;
            }
            slope = p::divide(p::integer(3), p::scale(from(grid().step), 1), work);
            for (std::uint64_t step = 1; step <= grid().steps; ++step, ++n)
                advance(frames[n], frames[n - 1], chart || step > 1 ? &frames[n - 2] : nullptr,
                        step, result.iterations);
        }
        for (std::size_t j = 0; j < root.observations.size(); ++j) {
            std::size_t found{};
            bool split = false;
            for (std::size_t k = 1; k < frames.size(); ++k) {
                if (!frames[k].observations.values()[j])
                    continue;
                const auto& state = require_value(frames[k].states.values()[0]);
                const auto& time = state.velocity().time;
                if (!time.step || (time.step == clock.intervals.values()[time.interval].steps &&
                                   time.interval + 1 < clock.intervals.size() &&
                                   clock.intervals.values()[time.interval + 1].restart !=
                                       CaseClockRestart::ItemChartChange))
                    split = true;
                ++found;
            }
            const auto entry = partition_take(root.observations.at(partition_index(j))).record();
            const auto* point = std::get_if<io::schema::ObservationPoint>(&entry);
            if (!point ||
                found != (split && point->comparison.record().side.text() == "both" ? 2U : 1U))
                partition_fail(FailureCode::Unsupported);
        }
        check();
        return result;
    }
};

core::Result<CaseBeamWeldInterval> run_case_beam_weld_interval(
    const io::SiCase& source, Chain chain, CaseBeamMassGenerations generations, const Clock& clock,
    const CaseFlowClockLimits& clock_limits, const sd::BeamLogPrecision& log,
    const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& mass,
    const CaseBeamInitialStateAccuracy& accuracy, const CaseBeamEndpointBalanceRequest& correction,
    CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan) noexcept {
    auto result = sd::partition_entry([&]() -> core::Result<CaseBeamWeldInterval> {
        try {
            if (chain.empty())
                partition_fail(FailureCode::InvalidInput);
            const auto start = std::chrono::steady_clock::now();
            const auto root = partition_take(partition_take(source.source_case()).get().root());
            sd::ReferenceArithmetic math{geometry, plan};
            math.admit(512);
            p::Work work{0, correction.maximum_interval_steps, mass.cancellation};
            CaseBeamWeldIntegrator solve{
                source,
                chain,
                generations,
                clock,
                clock_limits,
                log,
                geometry,
                mass,
                accuracy,
                correction,
                workspace,
                plan,
                root,
                math,
                work,
                start,
                sd::partition_mul(chain.size(), 6),
                chain.front().trial.trial().model().requirements()[0].representation};
            return solve.run();
        } catch (const p::ArithmeticFailure& error) {
            partition_fail(error.code);
        }
    });
    if (!result)
        result.error().operation = operation;
    return result;
}
} // namespace uvlas::coupling::detail
