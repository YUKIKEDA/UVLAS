#include "case_beam_uniform_translation.hpp"

#include "case_pg_interval_private.hpp"
#include "enclosed_linear_private.hpp"
#include "io/si_case_detail.hpp"
#include "structure/pg_reference_polynomials.hpp"
#include "structure/pg_reference_projection.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace uvlas::coupling::detail {

struct CaseBeamUniformTranslationCommit {
    [[nodiscard]] static core::Result<CaseBeamStepState>
    initial(CaseBeamStepTrial& trial, const core::EvaluationReport& report,
            const std::stop_token& stop) noexcept {
        return trial.commit_initial(report, core::AcceptedStateId{1}, stop);
    }

    [[nodiscard]] static core::Result<CaseBeamStepState>
    next(CaseBeamStepTrial& trial, const CaseBeamStepState& parent,
         const core::EvaluationReport& report, const std::stop_token& stop) noexcept {
        return trial.commit(parent, report, stop);
    }
};

namespace {
namespace sd = structure::detail;
namespace schema = io::schema;
namespace p = aero::detail::p1;
namespace en = enclosed_linear;
using core::FailureCode;
using sd::partition_fail;
using sd::partition_index;
using sd::partition_take;
constexpr auto operation = core::Operation::AdvanceTrial;
constexpr io::SchemaDimension metres{{1, 0, 0, 0}}, speed{{1, 0, -1, 0}};
constexpr io::SchemaDimension spin{{0, 0, -1, 1}}, seconds{{0, 0, 1, 0}}, unitless{{0, 0, 0, 0}};
constexpr io::SchemaDimension newtons{{1, 1, -2, 0}}, moments{{2, 1, -2, 0}};
using Side = aero::detail::pchip::RequestedSide;

template <class Field>
structure::ExactRational number(const io::SiCase& source, Field field, io::SchemaDimension units,
                                sd::ReferenceArithmetic& math) {
    math.visit(1);
    const auto recipe = partition_take(source.quantity(field)).recipe;
    if (recipe.dimensions.exponents != units.exponents || recipe.pi_power != 0)
        partition_fail(FailureCode::Unsupported);
    return partition_take(io::materialize_rational(recipe, math.leaf_limits, math.plan));
}

struct Motion {
    std::array<CaseBeamReferenceEndpoint, 2> start;
    structure::detail::BeamVector velocity;
};

Motion admit_motion(const io::SiCase& source, const schema::Case& root,
                    const CaseBeamReferenceData& reference, sd::ReferenceArithmetic& math) {
    const auto model = root.model.record();
    const auto mode = root.analysis.record();
    const auto* transient = std::get_if<schema::AnalysisTransient>(&mode);
    if (!transient ||
        transient->physics.selected() != decltype(transient->physics.selected())::ItemStructural ||
        transient->loads.size() != 0 || reference.applicable_load_count != 0 ||
        model.beams.size() != 1 || model.shells.size() != 0 || model.supports.size() != 0 ||
        model.masses.size() != 0 || model.joints.size() != 0 || model.aero_surfaces.size() != 0 ||
        !root.initial || std::ranges::any_of(reference.initial_strain, [](const auto& value) {
            return value.sign() != 0;
        }))
        partition_fail(FailureCode::Unsupported);
    const auto initial = root.initial->record();
    const auto* cold = std::get_if<schema::InitialCold>(&initial);
    if (!cold || cold->circulation.size() != 0)
        partition_fail(FailureCode::Unsupported);
    const auto state = cold->state.record();
    if (state.beams.size() != 1 || state.shells.size() != 0 || state.rigids.size() != 0)
        partition_fail(FailureCode::Unsupported);
    const auto beam = partition_take(state.beams.at(0)).record();
    if (beam.beam.unsigned_value() != reference.beam)
        partition_fail(FailureCode::StaleGeneration);

    Motion motion{};
    auto start_translation = structure::detail::BeamVector{};
    for (std::size_t n = 0; n < motion.start.size(); ++n) {
        const auto node = partition_take(beam.nodes.at(partition_index(n))).record();
        auto& start = motion.start[n];
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto i = partition_index(axis);
            start.origin_metres[axis] =
                number(source, partition_take(node.position.at(i)), metres, math);
            auto displacement =
                math.sub(start.origin_metres[axis], reference.endpoints[n].origin_metres[axis]);
            auto velocity = number(source, partition_take(node.linear_velocity.at(i)), speed, math);
            const auto angular =
                number(source, partition_take(node.angular_velocity.at(i)), spin, math);
            if (angular.sign() != 0)
                partition_fail(FailureCode::Unsupported);
            if (n == 0) {
                start_translation[axis] = std::move(displacement);
                motion.velocity[axis] = std::move(velocity);
            } else if (displacement != start_translation[axis] ||
                       velocity != motion.velocity[axis]) {
                partition_fail(FailureCode::Unsupported);
            }
            const auto row = partition_take(node.rotation.at(i));
            for (std::size_t j = 0; j < 3; ++j) {
                const auto k = 3 * axis + j;
                start.rotation[k] =
                    number(source, partition_take(row.at(partition_index(j))), unitless, math);
                if (start.rotation[k] != reference.endpoints[n].rotation[k])
                    partition_fail(FailureCode::Unsupported);
            }
        }
    }
    return motion;
}

std::array<CaseBeamPhysicalNode, 2>
at_time(const Motion& motion, const structure::ExactRational& time, sd::ReferenceArithmetic& math) {
    std::array<CaseBeamPhysicalNode, 2> nodes;
    for (std::size_t n = 0; n < nodes.size(); ++n) {
        auto& out = nodes[n];
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto& velocity = motion.velocity[axis];
            out.pose.origin_metres[axis] =
                math.add(motion.start[n].origin_metres[axis], math.mul(velocity, time));
            out.velocity.translation_metres_per_second[axis] = {math.copy(velocity),
                                                                math.copy(velocity)};
        }
        for (std::size_t k = 0; k < 9; ++k) {
            out.pose.rotation[k] = math.copy(motion.start[n].rotation[k]);
            out.anchor[k] = math.copy(motion.start[n].rotation[k]);
        }
    }
    return nodes;
}

using Scales = std::array<p::Interval, 6>;
struct PhysicalScales {
    Scales force, velocity;
};

PhysicalScales used_scales(const io::SiCase& source, const schema::Case& root, std::uint64_t beam,
                           sd::ReferenceArithmetic& math) {
    using Field = decltype(std::declval<schema::ScaleUniformComponents>().field.selected());
    const auto declared = root.numerics.record().scales;
    constexpr std::array tags{Field::ItemForceBalance, Field::ItemMomentBalance,
                              Field::ItemStructuralVelocity, Field::ItemStructuralAngularVelocity};
    constexpr std::array units{newtons, moments, speed, spin};
    PhysicalScales out{};
    for (std::size_t i = 0; i < declared.size(); ++i) {
        const auto item = partition_take(declared.at(partition_index(i))).record();
        const auto* uniform = std::get_if<schema::ScaleUniformComponents>(&item);
        if (!uniform)
            continue;
        const auto tag = std::ranges::find(tags, uniform->field.selected());
        if (tag == tags.end())
            continue;
        bool selects = uniform->targets.size() == 0;
        for (std::size_t j = 0; !selects && j < uniform->targets.size(); ++j)
            selects = case_beam_matches_target(
                partition_take(uniform->targets.at(partition_index(j))).record(), beam);
        if (!selects)
            continue;
        const auto field = static_cast<std::size_t>(tag - tags.begin());
        auto& scales = field < 2 ? out.force : out.velocity;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto value =
                number(source, partition_take(uniform->values.at(partition_index(axis))),
                       units[field], math);
            if (value.sign() <= 0)
                partition_fail(FailureCode::InvalidInput);
            const structure::ExactRational zero;
            const sd::PgProjectionComparator comparator{math, zero, 0};
            const auto words =
                sd::pg_project_words(comparator, value, zero, core::Precision::Binary64);
            scales[(field % 2) * 3 + axis] = en::finite_word(words.high);
        }
    }
    for (std::size_t i = 0; i < 6; ++i)
        if (out.force[i].lower.mantissa == 0 || out.velocity[i].lower.mantissa == 0)
            partition_fail(FailureCode::Unsupported);
    return out;
}

double original_ratio(const std::array<CaseBeamMassRow, 2>& original,
                      const CaseBeamBdf2Kinematics* kinematic, const PhysicalScales& scale,
                      const p::Interval& force_limit, const p::Interval& kinematic_limit,
                      p::Work& work) {
    const auto bound = [&](const auto& value, const auto& physical, const p::Interval& limit) {
        return en::outward_word(
            p::divide(p::absolute(value), p::multiply(physical, limit, work), work).upper);
    };
    double upper{};
    for (std::size_t n = 0; n < original.size(); ++n)
        for (std::size_t axis = 0; axis < 3; ++axis) {
            upper = std::max(
                upper, bound(original[n].world_newtons[axis], scale.force[axis], force_limit));
            upper = std::max(upper, bound(original[n].right_chart_newton_metres[axis],
                                          scale.force[3 + axis], force_limit));
            if (kinematic) {
                upper = std::max(upper, bound(kinematic->ends[n].world_metres_per_second[axis],
                                              scale.velocity[axis], kinematic_limit));
                upper =
                    std::max(upper, bound(kinematic->ends[n].right_chart_radians_per_second[axis],
                                          scale.velocity[3 + axis], kinematic_limit));
            }
        }
    return upper;
}

void qualify_first_kinematic_rows(const CaseBeamStepState& initial, const CaseBeamStepTrial& first,
                                  const structure::ExactRational& h,
                                  sd::ReferenceArithmetic& math) {
    const auto three = math.constant("3"), two = math.constant("2");
    // r[-1] is the algorithmic Taylor value. It is never passed as an
    // accepted physical predecessor to either core or the second step.
    for (std::size_t n = 0; n < initial.placement().ends.size(); ++n) {
        const auto& old = initial.placement().ends[n];
        const auto& next = first.placement().ends[n];
        if (old.rotation != next.rotation)
            partition_fail(FailureCode::NonlinearUnconverged);
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto& u0 = initial.velocity().ends[n].translation_metres_per_second[axis].lower;
            const auto& u1 = first.velocity().ends[n].translation_metres_per_second[axis].lower;
            const auto step_change = math.sub(next.origin_metres[axis], old.origin_metres[axis]);
            const auto taylor_change = math.mul(h, u0);
            const auto derivative =
                math.div(math.sub(math.mul(three, step_change), taylor_change), math.mul(two, h));
            if (derivative != u1 ||
                first.velocity().ends[n].spatial_rotation_radians_per_second[axis].lower.sign() !=
                    0 ||
                initial.velocity().ends[n].spatial_rotation_radians_per_second[axis].lower.sign() !=
                    0)
                partition_fail(FailureCode::NonlinearUnconverged);
        }
    }
}

double recovery_ratio(const CaseBeamEndpointBalance& recovered, const PhysicalScales& scales,
                      const p::Interval& tolerance, p::Work& work) {
    if (recovered.physical.original_residual.size() != 12)
        partition_fail(FailureCode::StaleGeneration);
    double upper{};
    for (std::size_t i = 0; i < recovered.physical.original_residual.size(); ++i) {
        const auto& residual = recovered.physical.original_residual.values()[i];
        if (!residual)
            partition_fail(FailureCode::PrecisionUnresolved);
        const auto row = p::absolute(en::physical_enclosure(*residual, work));
        const auto admissible = p::multiply(scales.force[i % 6], tolerance, work);
        upper = std::max(upper, en::outward_word(p::divide(row, admissible, work).upper));
    }
    return upper;
}

core::EvaluationReport report(const CaseBeamStepTrial& step, double residual) {
    const auto& trial = step.trial();
    const auto target = trial.target();
    const auto& model = trial.model();
    const auto assess = [&](std::size_t row, double bound) {
        const auto req = model.requirements()[row];
        if (req.budget != 1.)
            partition_fail(FailureCode::InvalidInput);
        return partition_take(core::ErrorCertificate::assess(
            {req.observation, req.scope, target.numerical_generation, req.representation},
            req.budget, bound));
    };
    // This branch is exact under the admitted common translation: material
    // geometry and strain are unchanged, position is affine in exact Case time,
    // and the retained state and observations admit only exact projections.
    return partition_take(core::EvaluationReport::create(
        model, target, {assess(0, residual), assess(1, 0.), assess(2, 0.), assess(3, 0.)}));
}

core::PlannedBuffer<std::optional<CaseBeamUniformObservation>>
observations(const io::SiCase& source, const schema::Case& root,
             const CaseBeamReferenceData& reference, const CaseBeamStepTrial& step,
             const structure::ExactRational& time, core::Precision representation,
             sd::ReferenceArithmetic& math) {
    if (root.observations.size() == 0)
        partition_fail(FailureCode::Unsupported);
    auto result = partition_take(math.plan.allocate<std::optional<CaseBeamUniformObservation>>(
        partition_index(root.observations.size()), operation));
    const structure::ExactRational zero;
    const sd::PgProjectionComparator comparator{math, zero, 0};
    for (std::size_t i = 0; i < result.size(); ++i) {
        const auto input = partition_take(root.observations.at(partition_index(i))).record();
        const auto* position = std::get_if<schema::ObservationPoint>(&input);
        if (!position ||
            position->quantity.selected() != decltype(position->quantity.selected())::ItemPosition)
            partition_fail(FailureCode::Unsupported);
        const auto basis = position->basis.record();
        const auto* axes = std::get_if<schema::BasisWorldMaterial>(&basis);
        const auto compare = position->comparison.record();
        if (!axes || axes->kind.selected() != decltype(axes->kind.selected())::ItemWorld ||
            compare.statistic.selected() !=
                decltype(compare.statistic.selected())::ItemInstantaneous ||
            !std::holds_alternative<schema::ComparisonReferenceNone>(compare.reference.record()))
            partition_fail(FailureCode::Unsupported);
        for (std::size_t j = 0; j < 2; ++j)
            if (number(source, partition_take(compare.window.at(partition_index(j))), seconds,
                       math) != time)
                partition_fail(FailureCode::Unsupported);
        const auto point = position->point.record();
        if (!case_beam_matches_target(point.target.record(), reference.beam) ||
            point.side.selected() != decltype(point.side.selected())::ItemInterior)
            partition_fail(FailureCode::Unsupported);
        for (std::size_t axis = 1; axis < 3; ++axis)
            if (partition_take(point.coordinates.at(partition_index(axis))).number().sign != 0)
                partition_fail(FailureCode::Unsupported);
        const auto station = number(source, partition_take(point.coordinates.at(0)), metres, math);
        if (station.sign() != 0 && station != reference.material_length_metres)
            partition_fail(FailureCode::Unsupported);
        const auto n = station.sign() == 0 ? std::size_t{0} : std::size_t{1};
        CaseBeamUniformObservation value{core::ObservationId{position->id.unsigned_value()}, {}};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto& x = step.placement().ends[n].origin_metres[axis];
            const auto words = sd::pg_project_words(comparator, x, zero, representation);
            int exponent{};
            const auto high = std::frexp(words.high, &exponent);
            if (representation == core::Precision::Binary64)
                value.world_position[axis] = io::ScaledBinary64{high, 0., exponent};
            else {
                const auto low = std::scalbn(words.low, -exponent);
                if (std::scalbn(low, exponent) != words.low)
                    partition_fail(FailureCode::PrecisionUnresolved);
                value.world_position[axis] = io::ScaledTwoWord{high, low, 0., exponent};
            }
        }
        result.values()[i].emplace(std::move(value));
    }
    return result;
}
} // namespace

core::Result<CaseBeamUniformTranslation> run_case_beam_uniform_translation(
    const io::SiCase& source, const CaseBeamReference& owner,
    const CaseBeamConstitutiveReference& law, const case_clock_detail::Grid& clock,
    CaseBeamMassGenerations generations, const core::Model& model,
    const CaseFlowClockLimits& clock_limits, const sd::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& exact_limits, const CaseBeamMassLimits& mass_limits,
    const CaseBeamEndpointBalanceRequest& endpoint_policy, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan) noexcept {
    const auto started = std::chrono::steady_clock::now();
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CaseBeamUniformTranslation> {
            try {
                sd::ReferenceArithmetic math{exact_limits, plan};
                math.admit();
                math.cancel();
                const auto& reference = partition_take(owner.view()).get();
                const auto& checked = partition_take(source.source_case()).get();
                const auto root = partition_take(checked.root());
                if (!io::detail::same_identity(partition_take(checked.identity()),
                                               reference.case_source) ||
                    !io::detail::same_identity(clock.source, reference.case_source))
                    partition_fail(FailureCode::StaleGeneration);
                if (clock.intervals.size() != 1 || clock.intervals.values()[0].steps != 2 ||
                    clock.intervals.values()[0].restart != CaseClockRestart::ItemInitial)
                    partition_fail(FailureCode::Unsupported);
                const auto& interval = clock.intervals.values()[0];
                const auto resources = root.resources.record();
                const auto maximum_bytes = resources.maximum_memory_bytes.unsigned_value();
                if (resources.maximum_steps.unsigned_value() < interval.steps ||
                    plan.byte_limit() > maximum_bytes)
                    partition_fail(FailureCode::ResourceExceeded);
                if (exact_limits.cancellation != mass_limits.cancellation)
                    partition_fail(FailureCode::StaleGeneration);
                const auto total_wall =
                    number(source, resources.maximum_wall_seconds, seconds, math);
                if (total_wall.sign() <= 0)
                    partition_fail(FailureCode::InvalidInput);
                const auto wall_nanoseconds = math.mul(total_wall, math.constant("1000000000"));
                p::Work work{0, endpoint_policy.maximum_interval_steps, mass_limits.cancellation};
                const auto wall = case_pg_intervals::rational(
                    wall_nanoseconds, exact_limits.algebra.maximum_value_bits, work);
                const auto check_budget = [&] {
                    math.cancel();
                    const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                             std::chrono::steady_clock::now() - started)
                                             .count();
                    if (p::compare(p::integer(elapsed).upper, wall.lower) >= 0)
                        partition_fail(FailureCode::ResourceExceeded);
                };
                const auto numerics = root.numerics.record();
                const auto linear = numerics.linear.record();
                const auto* direct = std::get_if<schema::LinearPolicyDirect>(&linear);
                if (!direct ||
                    direct->backend.selected() != decltype(direct->backend.selected())::ItemDenseLu)
                    partition_fail(FailureCode::Unsupported);
                const auto input_memory = direct->backend_memory.record();
                const auto memory = endpoint_policy.linear_limits.backend_memory.selection();
                const auto memory_bytes =
                    std::visit([](auto value) { return value.bytes; }, memory);
                const auto refinements = endpoint_policy.linear_limits.maximum_refinements;
                const std::uint64_t solves = endpoint_policy.refinement ? 2 : 1;
                if (memory_bytes >
                        std::min(maximum_bytes, input_memory.maximum_bytes.unsigned_value()) ||
                    refinements > direct->maximum_refinements.unsigned_value() ||
                    solves * (static_cast<std::uint64_t>(refinements) + 1) >
                        resources.maximum_total_iterations.unsigned_value() ||
                    endpoint_policy.linear_limits.dense_residual_workers >
                        resources.threads.unsigned_value())
                    partition_fail(FailureCode::ResourceExceeded);
                if (input_memory.admission.selected() ==
                        decltype(input_memory.admission.selected())::ItemRequireProvenBound &&
                    !std::holds_alternative<numerics::linear::RequireProvenBound>(memory))
                    partition_fail(FailureCode::ResourceExceeded);
                check_budget();
                const auto motion = admit_motion(source, root, reference, math);
                const auto scales = used_scales(source, root, reference.beam, math);
                const auto rep = model.requirements()[0].representation;
                const auto newton = root.numerics.record().newton.record();
                const auto newton_tolerance = number(source, newton.absolute, unitless, math);
                if (newton_tolerance.sign() <= 0)
                    partition_fail(FailureCode::Unsupported);
                const structure::ExactRational zero;
                const auto cap =
                    case_pg_intervals::rational(newton_tolerance,
                                                exact_limits.algebra.maximum_value_bits, work)
                        .lower;
                const auto tolerance = [&](double maximum) {
                    const auto allowed = en::finite_word(maximum).lower;
                    const auto limit = p::compare(cap, allowed) <= 0 ? cap : allowed;
                    return p::Interval{limit, limit};
                };
                const auto force_tolerance = tolerance(case_beam_force_balance_fraction);
                // D_h r-u is a kinematic equation, separate from fixed-support
                // motion. Use the selected Case Newton tolerance in its own units.
                const p::Interval kinematic_tolerance{cap, cap};
                if (p::compare(en::finite_word(endpoint_policy.original.original_absolute).upper,
                               force_tolerance.lower) > 0)
                    partition_fail(FailureCode::InvalidInput);
                const auto check_start = [&](const CaseBeamStepTrial& step) {
                    auto physical = partition_take(CaseBeamInertiaNewton::evaluate_initial(
                        source, owner, law, step.placement(), generations, clock, step.trial(),
                        step.velocity(), {}, clock_limits, precision, exact_limits, mass_limits,
                        workspace, plan));
                    return report(step, original_ratio(physical.residual_at_zero_acceleration,
                                                       nullptr, scales, force_tolerance,
                                                       kinematic_tolerance, work));
                };
                // The affine exact solution is also the adopted Taylor startup:
                // a=0, u[-1]=u[0], and r[-1]=r[0]-h u[0]. No artificial
                // predecessor is stored as a physical accepted state.
                auto initial_trial = partition_take(CaseBeamStepTrial::initial(
                    model, core::TrialId{1}, core::NumericalGeneration{1}, owner, generations,
                    {clock.stamp, 0, 0, Side::Right}, at_time(motion, zero, math), rep,
                    exact_limits, plan));
                const auto initial_report = check_start(initial_trial);
                check_budget();
                auto initial = partition_take(CaseBeamUniformTranslationCommit::initial(
                    initial_trial, initial_report, mass_limits.cancellation));
                auto first_trial = partition_take(CaseBeamStepTrial::begin(
                    initial, core::TrialId{2}, core::NumericalGeneration{2}, owner, generations,
                    {clock.stamp, 0, 1, Side::Automatic}, at_time(motion, interval.step, math), rep,
                    exact_limits, plan));
                qualify_first_kinematic_rows(initial, first_trial, interval.step, math);
                const auto first_report = check_start(first_trial);
                check_budget();
                auto first = partition_take(CaseBeamUniformTranslationCommit::next(
                    first_trial, initial, first_report, mass_limits.cancellation));
                auto second_trial = partition_take(CaseBeamStepTrial::begin(
                    first, core::TrialId{3}, core::NumericalGeneration{3}, owner, generations,
                    {clock.stamp, 0, 2, Side::Left},
                    at_time(motion, math.sub(interval.end, interval.begin), math), rep,
                    exact_limits, plan));
                const std::array poses{first.history(), initial.history()};
                const std::array velocity{poses[0].velocity, poses[1].velocity};
                const auto& placement = second_trial.placement();
                const auto& trial = second_trial.trial();
                const auto& current = second_trial.velocity();
                const auto kinematic = partition_take(evaluate_case_beam_bdf2_kinematics(
                    owner, placement, generations, clock, trial, current, poses, clock_limits,
                    precision, exact_limits, mass_limits, plan));
                const auto stage = partition_take(CaseBeamInertiaNewton::prepare(
                    owner, placement, generations, clock, trial, current, velocity, clock_limits,
                    precision, exact_limits, mass_limits, plan, &source));
                const auto dynamic = partition_take(
                    stage.apply_structure(trial, generations, law, {}, mass_limits, workspace));
                check_budget();
                auto policy = endpoint_policy;
                const auto target = trial.target();
                policy.scales.context.trial = target.trial;
                policy.scales.context.cache.fingerprint = target.model;
                policy.scales.context.cache.model = target.model_generation;
                policy.scales.context.cache.matrix = target.numerical_generation;
                policy.scales.context.cache.chart = generations.chart;
                policy.scales.context.cache.precision = generations.precision;
                auto recovered = partition_take(CaseBeamInertiaNewton::recover_endpoint(
                    source, owner, law, placement, generations, clock, trial, current, velocity,
                    clock_limits, precision, exact_limits, mass_limits, policy, workspace, plan));
                const auto measured_residual = original_ratio(
                    dynamic.ends, &kinematic, scales, force_tolerance, kinematic_tolerance, work);
                const auto physical_residual =
                    recovery_ratio(recovered, scales, force_tolerance, work);
                const auto proof =
                    report(second_trial, std::max(measured_residual, physical_residual));
                auto measured =
                    observations(source, root, reference, second_trial, interval.end, rep, math);
                check_budget();
                auto second = partition_take(CaseBeamUniformTranslationCommit::next(
                    second_trial, first, proof, mass_limits.cancellation));
                return CaseBeamUniformTranslation{std::move(initial), std::move(first),
                                                  std::move(second), std::move(recovered),
                                                  std::move(measured)};
            } catch (const p::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            } catch (const sd::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace uvlas::coupling::detail
