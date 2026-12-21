#include "case_beam_first_newton.hpp"

#include "case_beam_newton_private.hpp"
#include "case_pg_interval_private.hpp"
#include "enclosed_linear_private.hpp"
#include "io/si_case_detail.hpp"
#include "structure/pg_reference_polynomials.hpp"
#include "structure/pg_reference_projection.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <concepts>
#include <limits>

namespace uvlas::coupling::detail {

struct CaseBeamFirstNewtonCommit {
    [[nodiscard]] static core::Result<CaseBeamStepState>
    commit(CaseBeamStepTrial& trial, const CaseBeamStepState& initial,
           const core::EvaluationReport& report, const std::stop_token& stop) noexcept {
        return trial.commit(initial, report, stop);
    }
};

using beam_newton::case_scales;
using beam_newton::eliminated_action;
using beam_newton::Evaluated;
using beam_newton::force_row;
using beam_newton::PointAssessment;
using beam_newton::retained;
using beam_newton::Scales;
namespace {
namespace sd = structure::detail;
namespace p = aero::detail::p1;
namespace a = aero::detail;
namespace en = enclosed_linear;
namespace schema = io::schema;
using core::FailureCode;
using sd::partition_fail;
using sd::partition_take;
constexpr auto operation = core::Operation::AdvanceTrial;
constexpr std::size_t original_rows = 12;
constexpr io::SchemaDimension unitless{{0, 0, 0, 0}}, seconds{{0, 0, 1, 0}};

template <class Field>
structure::ExactRational exact_si(const io::SiCase& source, Field field, io::SchemaDimension units,
                                  sd::ReferenceArithmetic& math) {
    const auto recipe = partition_take(source.quantity(field)).recipe;
    if (recipe.pi_power != 0 || recipe.dimensions.exponents != units.exponents)
        partition_fail(FailureCode::Unsupported);
    return partition_take(io::materialize_rational(recipe, math.leaf_limits, math.plan));
}

} // namespace
namespace beam_newton {
Scales case_scales(const io::SiCase& source, const schema::Case& root, std::uint64_t beam,
                   sd::ReferenceArithmetic& math, p::Work& work) {
    using Tag = decltype(std::declval<schema::ScaleUniformComponents>().field.selected());
    constexpr std::array fields{Tag::ItemBeamTranslation,    Tag::ItemBeamRotation,
                                Tag::ItemStructuralVelocity, Tag::ItemStructuralAngularVelocity,
                                Tag::ItemForceBalance,       Tag::ItemMomentBalance};
    constexpr std::array<io::SchemaDimension, fields.size()> units{{{{1, 0, 0, 0}},
                                                                    {{0, 0, 0, 1}},
                                                                    {{1, 0, -1, 0}},
                                                                    {{0, 0, -1, 1}},
                                                                    {{1, 1, -2, 0}},
                                                                    {{2, 1, -2, 0}}}};
    Scales out{};
    std::array<std::array<p::Interval, original_rows>*, 3> groups{&out.placement, &out.velocity,
                                                                  &out.force};
    const auto declarations = root.numerics.record().scales;
    for (std::size_t i = 0; i < declarations.size(); ++i) {
        math.visit(1);
        const auto decoded = partition_take(declarations.at(sd::partition_index(i))).record();
        const auto* entry = std::get_if<schema::ScaleUniformComponents>(&decoded);
        if (!entry)
            continue;
        const auto match = std::ranges::find(fields, entry->field.selected());
        if (match == fields.end())
            continue;
        bool applies = entry->targets.size() == 0;
        for (std::size_t j = 0; !applies && j < entry->targets.size(); ++j)
            applies = case_beam_matches_target(
                partition_take(entry->targets.at(sd::partition_index(j))).record(), beam);
        if (!applies)
            continue;
        const auto index = static_cast<std::size_t>(match - fields.begin());
        auto& group = *groups[index / 2];
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto value =
                exact_si(source, partition_take(entry->values.at(sd::partition_index(axis))),
                         units[index], math);
            const auto exact =
                case_pg_intervals::rational(value, math.limits.algebra.maximum_value_bits, work);
            if (p::compare(exact.lower, {}) <= 0)
                partition_fail(FailureCode::InvalidInput);
            const auto component = (index % 2) * 3 + axis;
            group[component] = group[component + 6] = {exact.lower, exact.lower};
        }
    }
    for (const auto* group : groups)
        for (const auto& value : *group)
            if (p::compare(value.lower, {}) <= 0)
                partition_fail(FailureCode::Unsupported);
    return out;
}

const p::Interval& force_row(const std::array<CaseBeamMassRow, 2>& rows, std::size_t i) {
    return i % 6 < 3 ? rows[i / 6].world_newtons[i % 6]
                     : rows[i / 6].right_chart_newton_metres[i % 6 - 3];
}
} // namespace beam_newton
namespace {

struct FreeBeamRows {
    std::array<bool, original_rows> fixed{};
    std::array<std::size_t, original_rows> indices{};
    std::size_t size{};
};

FreeBeamRows free_beam_rows(const CaseBeamLoadedInitial& initial) {
    FreeBeamRows layout;
    for (const auto& support : initial.physical().supports.rows.values()) {
        if (!initial.physical().qualified_initial_support || support.endpoint >= 2 ||
            support.component >= 3 || !p::exact_zero(support.position) ||
            !p::exact_zero(support.velocity) || !p::exact_zero(support.acceleration_rhs))
            partition_fail(FailureCode::Unsupported);
        const auto i = 6 * static_cast<std::size_t>(support.endpoint) + support.component;
        if (layout.fixed[i])
            partition_fail(FailureCode::RankUnresolved);
        layout.fixed[i] = true;
        for (std::size_t j = 0; j < original_rows; ++j) {
            const auto expected = p::integer(i == j ? 1 : 0);
            if (p::compare(support.chart_gradient[j].lower, expected.lower) != 0 ||
                p::compare(support.chart_gradient[j].upper, expected.upper) != 0)
                partition_fail(FailureCode::Unsupported);
        }
    }
    for (std::size_t i = 0; i < original_rows; ++i)
        if (!layout.fixed[i])
            layout.indices[layout.size++] = i;
    return layout;
}

p::Interval effective_merit(const CaseBeamStructuralAction& action, const Scales& scales,
                            const FreeBeamRows& layout, p::Work& work) {
    p::Interval merit;
    for (const auto i : std::span{layout.indices}.first(layout.size)) {
        const auto norm = p::divide(force_row(action.ends, i), scales.force[i], work);
        merit = p::add(merit, p::multiply(norm, norm, work), work);
    }
    return p::scale(merit, -1);
}

bool original_converged(const CaseBeamStructuralAction& action,
                        const CaseBeamBdf2Kinematics& kinematic, const Scales& scales,
                        const p::Interval& newton, const FreeBeamRows& layout, p::Work& work) {
    const auto cap = en::finite_word(case_beam_force_balance_fraction);
    const auto lower = p::compare(newton.lower, cap.lower) <= 0 ? newton.lower : cap.lower;
    const p::Interval force_tolerance{lower, lower};
    for (std::size_t i = 0; i < original_rows; ++i) {
        const auto& v = kinematic.ends[i / 6];
        const auto& row = i % 6 < 3 ? v.world_metres_per_second[i % 6]
                                    : v.right_chart_radians_per_second[i % 6 - 3];
        if (p::compare(p::absolute(row).upper,
                       p::multiply(scales.velocity[i], newton, work).lower) > 0 ||
            (!layout.fixed[i] &&
             p::compare(p::absolute(force_row(action.ends, i)).upper,
                        p::multiply(scales.force[i], force_tolerance, work).lower) > 0))
            return false;
    }
    return true;
}

} // namespace
namespace beam_newton {
structure::ExactRational retained(const p::Interval& word, core::Precision rep,
                                  a::LocalRootScratch& scratch, sd::ReferenceArithmetic& math) {
    const auto scaled = a::enclose_p1_value(word, rep, scratch);
    const auto widen = [&](double v) {
        const auto physical = std::scalbn(v, scaled.exponent());
        if (!std::isfinite(physical) || std::scalbn(physical, -scaled.exponent()) != v)
            partition_fail(FailureCode::PrecisionUnresolved);
        return sd::reference_binary64(math, physical);
    };
    const auto center = scaled.center();
    if (const auto* value = std::get_if<a::SingleWord>(&center))
        return widen(value->value);
    const auto pair = std::get<a::DoubleWord>(center);
    return math.add(widen(pair.high), widen(pair.low));
}

CaseBeamStructuralAction eliminated_action(const CaseBeamInertiaNewton& stage,
                                           const core::TrialState& trial,
                                           CaseBeamMassGenerations generations,
                                           const CaseBeamConstitutiveReference& law,
                                           std::span<const p::Interval, original_rows> values,
                                           const p::Interval& slope, const CaseBeamMassLimits& mass,
                                           CaseBeamInertiaWorkspace& workspace, p::Work& work) {
    CaseBeamInertiaDirection direction;
    p::Bound upper{};
    for (std::size_t i = 0; i < original_rows; ++i) {
        direction.placement[i] = values[i];
        direction.chart_velocity[i] = p::multiply(slope, values[i], work);
        for (const auto& value : {direction.placement[i], direction.chart_velocity[i]}) {
            const auto magnitude = p::absolute(value).upper;
            if (p::compare(magnitude, upper) > 0)
                upper = magnitude;
        }
    }
    // Keep the seeds of the shared positional/velocity jet within unit
    // magnitude. First-step velocity elimination scales a unit position seed
    // by 3/(2h). This exact dyadic rescaling preserves the original JVP.
    const auto magnitude = en::outward_word(upper);
    if (!std::isfinite(magnitude))
        partition_fail(FailureCode::PrecisionUnresolved);
    int exponent{};
    if (magnitude > 1.) {
        static_cast<void>(std::frexp(magnitude, &exponent));
        for (auto& value : direction.placement)
            value = p::scale(value, -exponent);
        for (auto& value : direction.chart_velocity)
            value = p::scale(value, -exponent);
    }
    auto result =
        partition_take(stage.apply_structure(trial, generations, law, direction, mass, workspace));
    for (auto& end : result.direction) {
        for (auto& row : end.world_newtons)
            row = p::scale(row, exponent);
        for (auto& row : end.right_chart_newton_metres)
            row = p::scale(row, exponent);
    }
    return result;
}
} // namespace beam_newton
namespace {

struct PriorObservationState {
    CaseBeamStepTrial trial;
    CaseBeamInertiaNewton stage;
};

PointAssessment assess_first_points(
    const io::SiCase& source, const schema::Case& root, const CaseBeamReferenceData& reference,
    const structure::ExactRational& time, const CaseBeamStepTrial& candidate,
    const CaseBeamInertiaNewton& stage, CaseBeamMassGenerations generations,
    const CaseBeamMassLimits& mass, CaseBeamInertiaWorkspace& workspace, const auto& preceding,
    bool exact_zero_correction, core::Precision rep, const structure::PgReferenceLimits& geometry,
    sd::ReferenceArithmetic& math, p::Work& work, core::ResourcePlan& plan, const auto& recover,
    double context_time, bool per_member = false, bool boundary = false) {
    std::optional<CaseBeamPhysicalSample> now_physical, previous_physical;
    a::LocalRootScratch scratch;
    double upper{};
    const auto exact_interval = [&](const structure::ExactRational& value) {
        return case_pg_intervals::rational(value, geometry.algebra.maximum_value_bits, work);
    };
    const auto normalize = [&](const p::Interval& value, const p::Interval& bound) {
        if (p::compare(bound.lower, {}) <= 0)
            partition_fail(FailureCode::InvalidInput);
        return en::outward_word(p::divide(p::absolute(value), bound, work).upper);
    };
    constexpr io::SchemaDimension metres{{1, 0, 0, 0}};
    auto observations = partition_take(plan.allocate<std::optional<CaseBeamFirstPoint>>(
        sd::partition_index(root.observations.size()), operation));
    for (std::size_t i = 0; i < root.observations.size(); ++i) {
        const auto observation =
            partition_take(root.observations.at(sd::partition_index(i))).record();
        const auto* point = std::get_if<schema::ObservationPoint>(&observation);
        if (!point)
            partition_fail(FailureCode::Unsupported);
        const auto comparison = point->comparison.record();
        const auto begin = exact_si(source, partition_take(comparison.window.at(0)), seconds, math);
        const auto end = exact_si(source, partition_take(comparison.window.at(1)), seconds, math);
        if (math.compare(time, begin) < 0 || math.compare(time, end) > 0)
            continue;
        if (boundary) {
            const bool right = candidate.velocity().time.side == a::pchip::RequestedSide::Right;
            if (comparison.side.text() == (right ? "left" : "right"))
                continue;
        }
        const auto basis = point->basis.record();
        const auto* world = std::get_if<schema::BasisWorldMaterial>(&basis);
        const auto material = point->point.record();
        if (per_member && !case_beam_matches_target(material.target.record(), reference.beam))
            continue;
        const bool velocity =
            point->quantity.selected() == decltype(point->quantity.selected())::ItemVelocity;
        const bool acceleration =
            point->quantity.selected() == decltype(point->quantity.selected())::ItemAcceleration;
        if (begin != end || !world ||
            world->kind.selected() != decltype(world->kind.selected())::ItemWorld ||
            (!acceleration && !velocity &&
             point->quantity.selected() != decltype(point->quantity.selected())::ItemPosition) ||
            comparison.statistic.selected() !=
                decltype(comparison.statistic.selected())::ItemInstantaneous ||
            !std::holds_alternative<schema::ComparisonReferenceNone>(
                comparison.reference.record()) ||
            !case_beam_matches_target(material.target.record(), reference.beam) ||
            material.side.selected() != decltype(material.side.selected())::ItemInterior)
            partition_fail(FailureCode::Unsupported);
        for (std::size_t axis = 1; axis < 3; ++axis)
            if (partition_take(material.coordinates.at(sd::partition_index(axis))).number().sign !=
                0)
                partition_fail(FailureCode::Unsupported);
        const auto station =
            exact_si(source, partition_take(material.coordinates.at(0)), metres, math);
        if (station.sign() < 0 || math.compare(station, reference.material_length_metres) > 0)
            partition_fail(FailureCode::InvalidInput);
        const auto budget = point->budget.record();
        std::optional<schema::ErrorGroupRequired> observable_newton;
        for (std::size_t group = 0; group < budget.groups.size(); ++group) {
            const auto declared =
                partition_take(budget.groups.at(sd::partition_index(group))).record();
            if (const auto* required = std::get_if<schema::ErrorGroupRequired>(&declared);
                required &&
                required->kind.selected() == decltype(required->kind.selected())::ItemNewton)
                observable_newton = *required;
        }
        if (!observable_newton)
            partition_fail(FailureCode::PrecisionUnresolved);
        if (!preceding && !exact_zero_correction) {
            upper = std::numeric_limits<double>::infinity();
            continue;
        }
        // Recover physical acceleration only for requested instants. All points
        // on a trial share its balance. Keep the newest one for final acceptance.
        if (acceleration && !now_physical) {
            if (preceding)
                previous_physical = recover(preceding->trial, preceding->stage, context_time);
            now_physical = recover(candidate, stage, context_time);
        }
        auto& output =
            observations.values()[i].emplace(core::ObservationId{point->id.unsigned_value()},
                                             acceleration ? CaseBeamPointQuantity::Acceleration
                                             : velocity   ? CaseBeamPointQuantity::Velocity
                                                          : CaseBeamPointQuantity::Position);
        const bool interior = station.sign() != 0 && station != reference.material_length_metres;
        const auto n =
            station == reference.material_length_metres ? std::size_t{1} : std::size_t{0};
        CaseBeamCenterlineMotion current{}, previous{};
        if (interior) {
            const auto fraction = math.div(station, reference.material_length_metres);
            current = partition_take(
                stage.centerline_motion(candidate.trial(), generations, fraction, mass, workspace,
                                        acceleration ? &*now_physical : nullptr));
            if (preceding)
                previous = partition_take(preceding->stage.centerline_motion(
                    preceding->trial.trial(), generations, fraction, mass, workspace,
                    acceleration ? &*previous_physical : nullptr));
        }
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto k = sd::partition_index(axis);
            const auto& endpoint = candidate.placement().ends[n].origin_metres[axis];
            // The inertia stage removes the first node's world translation.
            // Restore it for output and difference the two origins exactly.
            const auto position = [&](const auto& value) {
                const auto origin = exact_interval(endpoint);
                return interior ? p::add(origin, value.offset_metres[axis], work) : origin;
            };
            const auto speed = [&](const CaseBeamStepTrial& trial,
                                   const CaseBeamCenterlineMotion& value) {
                if (interior)
                    return value.world_metres_per_second[axis];
                const auto& v = trial.velocity().ends[n].translation_metres_per_second[axis];
                return p::Interval{exact_interval(v.lower).lower, exact_interval(v.upper).upper};
            };
            const auto physical_component = [&](const CaseBeamCenterlineMotion& motion,
                                                const CaseBeamPhysicalSample& sample) {
                if (!interior)
                    return sample.world[n].translation_metres_per_second_squared[axis];
                if (!motion.physical_metres_per_second_squared)
                    partition_fail(FailureCode::StaleGeneration);
                return (*motion.physical_metres_per_second_squared)[axis];
            };
            const auto now = acceleration ? physical_component(current, *now_physical)
                             : velocity   ? speed(candidate, current)
                                          : position(current);
            auto change = p::integer(0);
            if (preceding && acceleration)
                change = p::subtract(now, physical_component(previous, *previous_physical), work);
            else if (preceding && velocity)
                change = p::subtract(now, speed(preceding->trial, previous), work);
            else if (preceding) {
                change = exact_interval(
                    math.sub(endpoint, preceding->trial.placement().ends[n].origin_metres[axis]));
                if (interior)
                    change = p::add(change,
                                    p::subtract(current.offset_metres[axis],
                                                previous.offset_metres[axis], work),
                                    work);
            }
            constexpr io::SchemaDimension acceleration_units{{1, 0, -2, 0}};
            constexpr io::SchemaDimension metres_per_second{{1, 0, -1, 0}};
            const auto permitted =
                exact_interval(exact_si(source, partition_take(observable_newton->absolute.at(k)),
                                        acceleration ? acceleration_units
                                        : velocity   ? metres_per_second
                                                     : metres,
                                        math));
            const auto projected = a::enclose_p1_value(now, rep, scratch);
            const auto projection =
                p::scale(en::finite_word(projected.radius()), projected.exponent());
            upper = std::max(upper,
                             normalize(p::add(p::absolute(change), projection, work), permitted));
            const auto center = projected.center();
            if (const auto* high = std::get_if<a::SingleWord>(&center))
                output.world_components[axis] =
                    io::ScaledBinary64{high->value, projected.radius(), projected.exponent()};
            else {
                const auto pair = std::get<a::DoubleWord>(center);
                output.world_components[axis] = io::ScaledTwoWord{
                    pair.high, pair.low, projected.radius(), projected.exponent()};
            }
        }
    }
    return {std::move(observations), upper};
}

} // namespace

namespace beam_newton {
PointAssessment assess_member_points(
    const io::SiCase& source, const io::schema::Case& root, const CaseBeamReferenceData& reference,
    const structure::ExactRational& time, const CaseBeamStepTrial& candidate,
    const CaseBeamInertiaNewton& stage, const Evaluated* previous,
    CaseBeamMassGenerations generations, const CaseBeamMassLimits& mass,
    CaseBeamInertiaWorkspace& workspace, bool exact_zero_correction, core::Precision rep,
    const structure::PgReferenceLimits& geometry, structure::detail::ReferenceArithmetic& math,
    aero::detail::p1::Work& work, core::ResourcePlan& plan, const CaseBeamPhysicalSample& now,
    const CaseBeamPhysicalSample* before, bool boundary) {
    const auto recover = [&](const CaseBeamStepTrial& step, const CaseBeamInertiaNewton&, double) {
        if (step.trial().target() == now.target)
            return now;
        if (before && before->target == step.trial().target())
            return *before;
        partition_fail(FailureCode::StaleGeneration);
    };
    return assess_first_points(source, root, reference, time, candidate, stage, generations, mass,
                               workspace, previous, exact_zero_correction, rep, geometry, math,
                               work, plan, recover, 0., true, boundary);
}
} // namespace beam_newton

namespace {
struct BeamHistory {
    const CaseBeamStepState& older;
    const CaseBeamStepState& parent;
    const CaseBeamFixedSupportRows& supports;
    const std::array<CaseBeamWorldAccelerationBounds, 2>& acceleration;
    std::uint64_t iterations;
};

core::Result<CaseBeamFirstNewtonResult> solve_loaded_beam_step(
    const io::SiCase& source, const CaseBeamReference& reference,
    const CaseBeamConstitutiveReference& law, const case_clock_detail::Grid& clock,
    CaseBeamMassGenerations generations, const CaseBeamLoadedInitial& initial,
    const BeamHistory* history, core::TrialId first_id, core::NumericalGeneration first_generation,
    const CaseFlowClockLimits& clock_limits, const structure::detail::BeamLogPrecision& log,
    const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& mass,
    const CaseBeamEndpointBalanceRequest& correction, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan, const auto& recover) noexcept {
    const auto started = std::chrono::steady_clock::now();
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CaseBeamFirstNewtonResult> {
            try {
                sd::ReferenceArithmetic math{geometry, plan};
                math.admit();
                math.cancel();
                const auto root = partition_take(partition_take(source.source_case()).get().root());
                const auto settings = root.numerics.record();
                const auto newton = settings.newton.record();
                const auto resources = root.resources.record();
                const auto& parent = history ? history->parent : initial.state();
                const auto& older = history ? history->older : initial.state();
                const auto& at = parent.velocity().time;
                const auto intervals = clock.intervals.values();
                const auto origin = initial.state().velocity().time.interval;
                if (at.interval < origin || at.interval >= intervals.size())
                    partition_fail(FailureCode::StaleGeneration);
                const bool crossing = at.step == intervals[at.interval].steps;
                const auto segment = sd::partition_add(at.interval, crossing ? 1 : 0);
                const auto step = crossing ? std::uint64_t{1} : sd::partition_add(at.step, 1);
                const auto layout = free_beam_rows(initial);
                const auto free = std::span{layout.indices}.first(layout.size);
                if (correction.scales.unknown.size() != original_rows ||
                    correction.scales.residual.size() != original_rows ||
                    correction.scales.unknown_units.size() != original_rows ||
                    correction.scales.residual_units.size() != original_rows)
                    partition_fail(FailureCode::InvalidInput);
                if (!initial.state().accepted().active() || !parent.accepted().active() ||
                    !older.accepted().active() || segment >= clock.intervals.size() ||
                    clock.intervals.values()[segment].steps < step)
                    partition_fail(FailureCode::StaleGeneration);
                auto elapsed_steps = step;
                for (auto i = origin; i < segment; ++i) {
                    math.cancel();
                    if (intervals[i + 1].restart != CaseClockRestart::ItemChartChange ||
                        intervals[i].step != intervals[i + 1].step ||
                        intervals[i].end != intervals[i + 1].begin)
                        partition_fail(FailureCode::StaleGeneration);
                    elapsed_steps = sd::partition_add(elapsed_steps, intervals[i].steps);
                }
                if (generations.chart.value() !=
                    sd::partition_add(initial.state().placement().generations.chart.value(),
                                      segment - origin))
                    partition_fail(FailureCode::StaleGeneration);
                if (history &&
                    (parent.history().velocity.predecessor != older.history().velocity.accepted ||
                     history->supports.target != parent.placement().target ||
                     at.stamp != clock.stamp ||
                     !case_beam_consecutive(&clock, older.velocity().time, at) ||
                     elapsed_steps < 2 || history->iterations < elapsed_steps - 1))
                    partition_fail(FailureCode::StaleGeneration);
                const std::array poses{parent.history(), older.history()};
                const std::array velocities{poses[0].velocity, poses[1].velocity};
                if (resources.maximum_steps.unsigned_value() <
                        sd::partition_add(initial.prior_steps(), elapsed_steps) ||
                    plan.byte_limit() > resources.maximum_memory_bytes.unsigned_value())
                    partition_fail(FailureCode::ResourceExceeded);
                if (geometry.cancellation != mass.cancellation)
                    partition_fail(FailureCode::StaleGeneration);
                p::Work work{0, correction.maximum_interval_steps, mass.cancellation};
                const auto interval = [&](const structure::ExactRational& x) {
                    return case_pg_intervals::rational(x, geometry.algebra.maximum_value_bits,
                                                       work);
                };
                const auto parameter = [&](const auto& field) {
                    const auto result = interval(exact_si(source, field, unitless, math));
                    return p::Interval{result.lower, result.lower};
                };
                const auto tolerance = parameter(newton.absolute);
                const auto correction_tolerance = parameter(newton.correction);
                const auto minimum_step = parameter(newton.minimum_step);
                const auto precision_policy = settings.precision.record();
                const auto projection_tolerance = parameter(precision_policy.projection_absolute);
                const auto projection_relative = parameter(precision_policy.projection_relative);
                const auto declared_relative =
                    std::nextafter(en::outward_word(projection_relative.lower), 0.);
                const auto declared_absolute =
                    std::nextafter(en::outward_word(projection_tolerance.lower), 0.);
                const auto scales = case_scales(source, root, parent.placement().beam, math, work);
                CaseBeamFirstProjectionLimits projection;
                projection.chart_rotation_radians = p::multiply(
                    projection_tolerance,
                    *std::min_element(scales.placement.begin() + 3, scales.placement.begin() + 6,
                                      [](const auto& lhs, const auto& rhs) {
                                          return p::compare(lhs.lower, rhs.lower) < 0;
                                      }),
                    work);
                projection.world_angular_velocity_radians_per_second = p::multiply(
                    projection_tolerance,
                    *std::min_element(scales.velocity.begin() + 3, scales.velocity.begin() + 6,
                                      [](const auto& lhs, const auto& rhs) {
                                          return p::compare(lhs.lower, rhs.lower) < 0;
                                      }),
                    work);
                const auto duration =
                    exact_si(source, resources.maximum_wall_seconds, seconds, math);
                const auto wall = interval(math.mul(duration, math.constant("1000000000"))).lower;
                const auto check_budget = [&] {
                    math.cancel();
                    const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                             std::chrono::steady_clock::now() - started)
                                             .count();
                    if (p::compare(p::integer(elapsed).upper, wall) >= 0)
                        partition_fail(FailureCode::ResourceExceeded);
                };
                check_budget();
                const auto& grid = clock.intervals.values()[segment];
                const auto h = interval(grid.step);
                const auto slope = p::divide(p::scale(p::integer(3), -1), h, work);
                const auto h2 = p::scale(p::multiply(h, h, work), -1);
                const auto rep = parent.accepted().model().requirements()[0].representation;
                a::LocalRootScratch rounding;
                std::array<CaseBeamFirstChartCoordinates, 2> coordinates;
                const auto& prior = parent.placement();
                const auto& speeds = parent.velocity();
                for (std::size_t n = 0; n < coordinates.size(); ++n)
                    for (std::size_t axis = 0; axis < 3; ++axis) {
                        const auto& acceleration = history ? history->acceleration[n]
                                                           : initial.physical().physical_world[n];
                        const auto& anchor =
                            history ? prior.ends[n].rotation : prior.chart_anchors[n];
                        const auto& velocity = speeds.ends[n];
                        p::Interval body;
                        auto body_accel = p::Interval{};
                        for (std::size_t i = 0; i < 3; ++i) {
                            const auto coefficient = interval(anchor[3 * i + axis]);
                            body = p::add(
                                body,
                                p::multiply(
                                    coefficient,
                                    interval(velocity.spatial_rotation_radians_per_second[i].lower),
                                    work),
                                work);
                            if (history)
                                body_accel = p::add(
                                    body_accel,
                                    p::multiply(
                                        coefficient,
                                        acceleration.spatial_rotation_radians_per_second_squared[i],
                                        work),
                                    work);
                        }
                        if (!history)
                            body_accel = initial.physical()
                                             .physical_chart[n]
                                             .right_chart_radians_per_second_squared[axis];
                        const auto predictor = [&](const p::Interval& u, const p::Interval& ddot) {
                            return retained(
                                p::add(p::multiply(h, u, work), p::multiply(h2, ddot, work), work),
                                rep, rounding, math);
                        };
                        coordinates[n].translation_metres[axis] =
                            layout.fixed[6 * n + axis]
                                ? math.constant("0")
                                : predictor(
                                      interval(velocity.translation_metres_per_second[axis].lower),
                                      acceleration.translation_metres_per_second_squared[axis]);
                        coordinates[n].right_increment_radians[axis] = predictor(body, body_accel);
                    }

                std::uint64_t trials{};
                const auto evaluate = [&](const auto& chart) {
                    check_budget();
                    auto nodes = partition_take(
                        history
                            ? resolve_case_beam_bdf2_candidate(parent, older, grid.step, chart, rep,
                                                               projection, geometry, mass, plan)
                            : resolve_case_beam_first_candidate(initial, grid.step, chart, rep,
                                                                projection, geometry, mass, plan));
                    using Side = aero::detail::pchip::RequestedSide;
                    auto trial = partition_take(CaseBeamStepTrial::begin(
                        parent, core::TrialId{sd::partition_add(first_id.value(), trials)},
                        core::NumericalGeneration{
                            sd::partition_add(first_generation.value(), trials)},
                        reference, generations,
                        {clock.stamp, segment, step,
                         grid.steps == step ? Side::Left : Side::Automatic},
                        std::move(nodes), rep, geometry, plan, &clock));
                    ++trials;
                    auto stage = partition_take(
                        history
                            ? CaseBeamInertiaNewton::prepare(
                                  reference, trial.placement(), generations, clock, trial.trial(),
                                  trial.velocity(), velocities, clock_limits, log, geometry, mass,
                                  plan, &source)
                            : CaseBeamInertiaNewton::prepare_first(
                                  reference, trial.placement(), generations, clock, trial.trial(),
                                  trial.velocity(), initial.state(), initial.physical(),
                                  clock_limits, log, geometry, mass, plan, source));
                    auto kinematic =
                        partition_take(history ? evaluate_case_beam_bdf2_kinematics(
                                                     reference, trial.placement(), generations,
                                                     clock, trial.trial(), trial.velocity(), poses,
                                                     clock_limits, log, geometry, mass, plan)
                                               : stage.first_kinematics(trial.trial()));
                    auto momentum = partition_take(stage.apply_structure(trial.trial(), generations,
                                                                         law, {}, mass, workspace));
                    check_budget();
                    return Evaluated{std::move(trial), std::move(stage), std::move(kinematic),
                                     std::move(momentum)};
                };

                const auto spent = history ? history->iterations : initial.prior_iterations();
                const auto budget = resources.maximum_total_iterations.unsigned_value();
                if (spent >= budget)
                    partition_fail(FailureCode::ResourceExceeded);
                auto iterate = evaluate(coordinates);
                const auto time = partition_take(
                    evaluate_case_reference_clock(clock, clock, iterate.trial.velocity().time,
                                                  clock_limits, plan, mass.cancellation));
                const auto& beam_input = partition_take(reference.view()).get();
                const auto time_word = a::enclose_p1_value(interval(time.seconds),
                                                           core::Precision::Binary64, rounding);
                const auto context_time = std::scalbn(
                    std::get<a::SingleWord>(time_word.center()).value, time_word.exponent());
                std::optional<PriorObservationState> preceding;
                const auto iterations =
                    std::min(newton.maximum_iterations.unsigned_value(), budget - spent);
                for (std::uint64_t iteration = 0; iteration < iterations; ++iteration) {
                    check_budget();
                    using Slot = std::optional<a::ScaledEnclosure>;
                    auto jacobian = partition_take(plan.allocate<Slot>(
                        sd::partition_index(free.size() * free.size()), operation));
                    auto rhs = partition_take(
                        plan.allocate<Slot>(sd::partition_index(free.size()), operation));
                    const auto hold = [&](const p::Interval& value) {
                        return a::enclose_p1_value(value, core::Precision::TwoWord, rounding);
                    };
                    for (std::size_t i = 0; i < free.size(); ++i)
                        rhs.values()[i].emplace(
                            hold(p::negate(force_row(iterate.momentum.ends, free[i]), work)));
                    for (std::size_t column = 0; column < free.size(); ++column) {
                        check_budget();
                        std::array<p::Interval, original_rows> basis{};
                        basis[free[column]] = p::integer(1);
                        const auto action =
                            eliminated_action(iterate.stage, iterate.trial.trial(), generations,
                                              law, basis, slope, mass, workspace, work);
                        for (std::size_t row = 0; row < free.size(); ++row)
                            jacobian.values()[row * free.size() + column].emplace(
                                hold(force_row(action.direction, free[row])));
                    }
                    J1InitialRows system;
                    system.layout = {free.size(), 0, 0};
                    system.mass = jacobian.values();
                    system.force = rhs.values();
                    auto policy = correction;
                    std::array<double, original_rows> unknown_scale{}, residual_scale{};
                    std::array<numerics::linear::UnitDimensions, original_rows> unknown_units{},
                        residual_units{};
                    for (std::size_t i = 0; i < free.size(); ++i) {
                        const auto row = free[i];
                        unknown_scale[i] = correction.scales.unknown[row];
                        residual_scale[i] = correction.scales.residual[row];
                        unknown_units[i] = correction.scales.unknown_units[row];
                        residual_units[i] = correction.scales.residual_units[row];
                    }
                    policy.scales = {std::span{unknown_scale}.first(free.size()),
                                     std::span{residual_scale}.first(free.size()),
                                     std::span{unknown_units}.first(free.size()),
                                     std::span{residual_units}.first(free.size()),
                                     correction.scales.context};
                    policy.original.matrix_projection =
                        std::min(policy.original.matrix_projection, declared_absolute);
                    policy.original.rhs_projection =
                        std::min(policy.original.rhs_projection, declared_absolute);
                    const auto target = iterate.trial.trial().target();
                    policy.scales.context.trial = target.trial;
                    policy.scales.context.time = context_time;
                    policy.scales.context.cache.fingerprint = target.model;
                    policy.scales.context.cache.model = target.model_generation;
                    policy.scales.context.cache.matrix = target.numerical_generation;
                    policy.scales.context.cache.chart = generations.chart;
                    policy.scales.context.cache.precision = generations.precision;
                    auto solved = partition_take(solve_j1_endpoint_balance(
                        system, policy.scales, policy.precision, policy.algebraic,
                        policy.linear_limits, policy.original, policy.rhs, work.limit - work.used,
                        plan, mass.cancellation, policy.refinement,
                        {declared_relative, declared_relative}));
                    work.used += solved.interval_steps;
                    std::array<p::Interval, original_rows> delta{};
                    std::visit(
                        [&](const auto& values) {
                            for (std::size_t i = 0; i < free.size(); ++i)
                                if constexpr (requires { values.lo; })
                                    delta[free[i]] = en::word_enclosure(
                                        a::DoubleWord{values.hi.values()[i], values.lo.values()[i]},
                                        work);
                                else
                                    delta[free[i]] = en::finite_word(values.values.values()[i]);
                        },
                        solved.acceleration_and_multipliers.values().storage());
                    double correction_upper{};
                    for (std::size_t i = 0; i < original_rows; ++i) {
                        const auto ratio = p::divide(
                            p::absolute(delta[i]),
                            p::multiply(correction_tolerance, scales.placement[i], work), work);
                        correction_upper =
                            std::max(correction_upper, en::outward_word(ratio.upper));
                    }
                    if (correction_upper <= 1. &&
                        original_converged(iterate.momentum, iterate.kinematic, scales, tolerance,
                                           layout, work)) {
                        auto observed = assess_first_points(
                            source, root, beam_input, time.seconds, iterate.trial, iterate.stage,
                            generations, mass, workspace, preceding, correction_upper == 0., rep,
                            geometry, math, work, plan, recover, context_time);
                        if (observed.maximum <= 1.)
                            return CaseBeamFirstNewtonResult{
                                std::move(iterate.trial),
                                std::move(iterate.stage),
                                std::move(iterate.kinematic),
                                std::move(iterate.momentum),
                                iteration + 1,
                                std::max(correction_upper, observed.maximum),
                                std::move(observed.points)};
                    }

                    const auto old_merit = effective_merit(iterate.momentum, scales, layout, work);
                    const auto tangent =
                        eliminated_action(iterate.stage, iterate.trial.trial(), generations, law,
                                          delta, slope, mass, workspace, work);
                    p::Interval descent;
                    for (const auto i : free)
                        descent = p::add(descent,
                                         p::multiply(p::divide(force_row(iterate.momentum.ends, i),
                                                               scales.force[i], work),
                                                     p::divide(force_row(tangent.direction, i),
                                                               scales.force[i], work),
                                                     work),
                                         work);
                    if (p::compare(descent.upper, {}) >= 0)
                        partition_fail(FailureCode::NonlinearUnconverged);
                    bool accepted = false;
                    for (std::uint64_t line = 0;
                         line < newton.maximum_line_searches.unsigned_value(); ++line) {
                        check_budget();
                        if (line > 1074)
                            break;
                        const auto alpha = p::scale(p::integer(1), -static_cast<int>(line));
                        if (p::compare(alpha.lower, minimum_step.lower) < 0)
                            break;
                        std::array<CaseBeamFirstChartCoordinates, 2> next;
                        for (std::size_t n = 0; n < next.size(); ++n)
                            for (std::size_t axis = 0; axis < 3; ++axis) {
                                next[n].translation_metres[axis] =
                                    math.add(coordinates[n].translation_metres[axis],
                                             retained(p::multiply(alpha, delta[6 * n + axis], work),
                                                      rep, rounding, math));
                                next[n].right_increment_radians[axis] = math.add(
                                    coordinates[n].right_increment_radians[axis],
                                    retained(p::multiply(alpha, delta[6 * n + axis + 3], work), rep,
                                             rounding, math));
                            }
                        try {
                            auto candidate = evaluate(next);
                            const auto armijo =
                                p::add(old_merit,
                                       p::multiply(p::multiply(en::finite_word(1e-4), alpha, work),
                                                   descent, work),
                                       work);
                            if (p::compare(
                                    effective_merit(candidate.momentum, scales, layout, work).upper,
                                    armijo.lower) > 0)
                                continue;
                            preceding.emplace(PriorObservationState{std::move(iterate.trial),
                                                                    std::move(iterate.stage)});
                            coordinates = std::move(next);
                            iterate = std::move(candidate);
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
                partition_fail(iterations == budget - spent ? FailureCode::ResourceExceeded
                                                            : FailureCode::NonlinearUnconverged);
            } catch (const p::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            } catch (const sd::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace

std::array<BeamMassInterval, 12>
case_beam_force_scales(const io::SiCase& source, const io::schema::Case& root, std::uint64_t beam,
                       structure::detail::ReferenceArithmetic& math, aero::detail::p1::Work& work) {
    return case_scales(source, root, beam, math, work).force;
}

std::array<BeamMassInterval, 12>
case_beam_placement_scales(const io::SiCase& source, const io::schema::Case& root,
                           std::uint64_t beam, structure::detail::ReferenceArithmetic& math,
                           aero::detail::p1::Work& work) {
    return case_scales(source, root, beam, math, work).placement;
}

core::Result<CaseBeamFirstNewtonResult> solve_case_beam_first_newton(
    const io::SiCase& source, const CaseBeamReference& reference,
    const CaseBeamConstitutiveReference& law, const case_clock_detail::Grid& clock,
    CaseBeamMassGenerations generations, const CaseBeamLoadedInitial& initial,
    core::TrialId first_id, core::NumericalGeneration first_generation,
    const CaseFlowClockLimits& clock_limits, const structure::detail::BeamLogPrecision& log,
    const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& mass,
    const CaseBeamEndpointBalanceRequest& correction, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan) noexcept {
    return solve_loaded_beam_step(source, reference, law, clock, generations, initial, nullptr,
                                  first_id, first_generation, clock_limits, log, geometry, mass,
                                  correction, workspace, plan,
                                  [](const CaseBeamStepTrial&, const CaseBeamInertiaNewton&,
                                     double) -> CaseBeamPhysicalSample {
                                      // Standalone Newton has no physical endpoint policy.
                                      partition_fail(FailureCode::Unsupported);
                                  });
}

namespace {
template <class Result>
core::Result<Result> advance_loaded_beam_step(
    const io::SiCase& source, const CaseBeamReference& reference,
    const CaseBeamConstitutiveReference& law, const case_clock_detail::Grid& clock,
    CaseBeamMassGenerations generations, const CaseBeamLoadedInitial& initial,
    const BeamHistory* history, core::TrialId first_id, core::NumericalGeneration first_generation,
    const CaseFlowClockLimits& clock_limits, const structure::detail::BeamLogPrecision& log,
    const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& mass,
    const CaseBeamEndpointBalanceRequest& correction,
    const CaseBeamEndpointBalanceRequest& physical_endpoint, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan) noexcept {
    const auto started = std::chrono::steady_clock::now();
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<Result> {
            try {
                sd::ReferenceArithmetic math{geometry, plan};
                math.admit();
                math.cancel();
                const auto& ref = partition_take(reference.view()).get();
                const auto root = partition_take(partition_take(source.source_case()).get().root());
                const auto& parent = history ? history->parent : initial.state();
                std::optional<decltype(Result::endpoint)> cached;
                const auto recover = [&](const CaseBeamStepTrial& candidate,
                                         const CaseBeamInertiaNewton& stage,
                                         double context_time) -> CaseBeamPhysicalSample {
                    const auto target = candidate.trial().target();
                    auto physical_policy = physical_endpoint;
                    auto& context = physical_policy.scales.context;
                    context.trial = target.trial;
                    context.cache.fingerprint = target.model;
                    context.cache.model = target.model_generation;
                    context.cache.matrix = target.numerical_generation;
                    context.cache.chart = generations.chart;
                    context.cache.precision = generations.precision;
                    context.time = context_time;
                    cached.emplace([&] {
                        if constexpr (std::same_as<Result, CaseBeamLoadedBdf2>) {
                            // BDF2 uses the retained velocities instead of the first-step stage.
                            static_cast<void>(stage);
                            const std::array velocities{parent.history().velocity,
                                                        history->older.history().velocity};
                            return partition_take(CaseBeamInertiaNewton::recover_endpoint(
                                source, reference, law, candidate.placement(), generations, clock,
                                candidate.trial(), candidate.velocity(), velocities, clock_limits,
                                log, geometry, mass, physical_policy, workspace, plan));
                        } else {
                            return partition_take(stage.recover_first_endpoint(
                                source, reference, law, candidate.placement(), generations, clock,
                                candidate.trial(), candidate.velocity(), clock_limits, log,
                                geometry, mass, physical_policy, workspace, plan));
                        }
                    }());
                    if constexpr (std::same_as<Result, CaseBeamLoadedBdf2>)
                        return {cached->supports.target, cached->physical_world};
                    else
                        return {cached->physical.supports.target, cached->physical.physical_world};
                };
                auto converged = partition_take(
                    solve_loaded_beam_step(source, reference, law, clock, generations, initial,
                                           history, first_id, first_generation, clock_limits, log,
                                           geometry, mass, correction, workspace, plan, recover));
                const auto& model = parent.accepted().model();
                const auto& candidate = converged.candidate;
                const auto target = candidate.trial().target();
                if (target != converged.kinematic.target || target != converged.momentum.target)
                    partition_fail(FailureCode::StaleGeneration);

                const auto time = partition_take(
                    evaluate_case_reference_clock(clock, clock, candidate.velocity().time,
                                                  clock_limits, plan, mass.cancellation));
                p::Work work{0, physical_endpoint.maximum_interval_steps, mass.cancellation};
                const auto exact_interval = [&](const structure::ExactRational& exact) {
                    return case_pg_intervals::rational(exact, geometry.algebra.maximum_value_bits,
                                                       work);
                };
                const auto normalize = [&](const p::Interval& value, const p::Interval& bound) {
                    if (p::compare(bound.lower, {}) <= 0)
                        partition_fail(FailureCode::InvalidInput);
                    return en::outward_word(p::divide(p::absolute(value), bound, work).upper);
                };
                const auto newton = root.numerics.record().newton.record();
                const auto absolute =
                    exact_interval(exact_si(source, newton.absolute, unitless, math));
                const auto cap = en::finite_word(case_beam_force_balance_fraction);
                const auto max_force =
                    p::compare(absolute.lower, cap.lower) <= 0 ? absolute.lower : cap.lower;
                const auto force_tolerance = p::Interval{max_force, max_force};
                if (p::compare(en::finite_word(physical_endpoint.original.original_absolute).upper,
                               max_force) > 0)
                    partition_fail(FailureCode::InvalidInput);
                const auto scales = case_scales(source, root, ref.beam, math, work);
                if (!cached) {
                    a::LocalRootScratch scratch;
                    const auto at_time = a::enclose_p1_value(exact_interval(time.seconds),
                                                             core::Precision::Binary64, scratch);
                    const auto context_time = std::scalbn(
                        std::get<a::SingleWord>(at_time.center()).value, at_time.exponent());
                    static_cast<void>(recover(candidate, converged.stage, context_time));
                }
                auto& recovered = *cached;
                const auto& physical_policy = physical_endpoint;
                std::array<double, 4> upper{0., 0., 0., converged.correction_upper};
                const auto physical_rows = [&] {
                    if constexpr (std::same_as<Result, CaseBeamLoadedBdf2>)
                        return recovered.physical.original_residual.values();
                    else
                        return recovered.physical.physical.original_residual.values();
                }();
                const auto layout = free_beam_rows(initial);
                const auto& endpoint_supports = [&]() -> const CaseBeamFixedSupportRows& {
                    if constexpr (std::same_as<Result, CaseBeamLoadedBdf2>)
                        return recovered.supports;
                    else
                        return recovered.physical.supports;
                }();
                if (endpoint_supports.target != target ||
                    endpoint_supports.rows.size() != original_rows - layout.size ||
                    physical_rows.size() != original_rows + endpoint_supports.rows.size() ||
                    physical_policy.scales.residual.size() != physical_rows.size())
                    partition_fail(FailureCode::StaleGeneration);
                for (std::size_t j = original_rows; j < physical_rows.size(); ++j) {
                    if (!physical_rows[j])
                        partition_fail(FailureCode::PrecisionUnresolved);
                    upper[1] = std::max(
                        upper[1],
                        normalize(
                            en::physical_enclosure(*physical_rows[j], work),
                            p::multiply(en::finite_word(physical_policy.scales.residual[j]),
                                        en::finite_word(physical_policy.original.original_absolute),
                                        work)));
                }
                for (std::size_t i = 0; i < original_rows; ++i) {
                    const auto& v = converged.kinematic.ends[i / 6];
                    const auto& row = i % 6 < 3 ? v.world_metres_per_second[i % 6]
                                                : v.right_chart_radians_per_second[i % 6 - 3];
                    if (!physical_rows[i])
                        partition_fail(FailureCode::PrecisionUnresolved);
                    const auto force_limit = p::multiply(scales.force[i], force_tolerance, work);
                    auto momentum = force_row(converged.momentum.ends, i);
                    // The original Cartesian gradient is an exact unit row.
                    if (layout.fixed[i]) {
                        const auto end = i / 6;
                        const auto axis = i % 6;
                        recovered.algorithmic_support_force_newtons[end][axis] = momentum;
                        momentum = p::subtract(
                            momentum, recovered.algorithmic_support_force_newtons[end][axis], work);
                        const auto acceleration = [&]() {
                            if constexpr (std::same_as<Result, CaseBeamLoadedBdf2>) {
                                const auto& retained =
                                    recovered.algorithmic.ends[end]
                                        .translation_metres_per_second_squared[axis];
                                return p::Interval{exact_interval(retained.lower).lower,
                                                   exact_interval(retained.upper).upper};
                            } else {
                                return recovered.algorithmic[end]
                                    .translation_metres_per_second_squared[axis];
                            }
                        }();
                        if (!p::exact_zero(acceleration))
                            partition_fail(FailureCode::LinearUnconverged);
                    }
                    recovered.algorithmic_original_momentum[i] = momentum;
                    upper[0] = std::max(
                        {upper[0], normalize(momentum, force_limit),
                         normalize(en::physical_enclosure(*physical_rows[i], work), force_limit)});
                    upper[2] = std::max(
                        upper[2], normalize(row, p::multiply(scales.velocity[i], absolute, work)));
                }
                // The step geometry and both endpoint charts have already been
                // qualified by the stage. Time and retained correction checks follow the original
                // J1 endpoint assessment categories, separate from a grid study.

                const auto certify = [&](std::size_t i) {
                    const auto req = model.requirements()[i];
                    if (req.budget != 1.)
                        partition_fail(FailureCode::InvalidInput);
                    return partition_take(core::ErrorCertificate::assess(
                        {req.observation, req.scope, target.numerical_generation,
                         req.representation},
                        req.budget, upper[i]));
                };
                const auto report = partition_take(core::EvaluationReport::create(
                    model, target, {certify(0), certify(1), certify(2), certify(3)}));
                const auto resources = root.resources.record();
                const auto limit = exact_si(source, resources.maximum_wall_seconds, seconds, math);
                const auto wall = exact_interval(math.mul(limit, math.constant("1000000000")));
                const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                         std::chrono::steady_clock::now() - started)
                                         .count();
                if (p::compare(p::integer(elapsed).upper, wall.lower) >= 0)
                    partition_fail(FailureCode::ResourceExceeded);
                math.cancel();
                auto accepted = partition_take(CaseBeamFirstNewtonCommit::commit(
                    converged.candidate, parent, report, mass.cancellation));
                if constexpr (std::same_as<Result, CaseBeamLoadedBdf2>)
                    return Result{std::move(accepted),
                                  std::move(recovered),
                                  std::move(converged.observations),
                                  upper,
                                  converged.iterations,
                                  initial.state().history().velocity.accepted,
                                  history->iterations + converged.iterations};
                else
                    return Result{
                        std::move(accepted),
                        std::move(recovered),
                        std::move(converged.observations),
                        upper,
                        converged.iterations,
                        sd::partition_add(initial.prior_iterations(), converged.iterations)};
            } catch (const p::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            } catch (const sd::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace

core::Result<CaseBeamLoadedFirst> advance_case_beam_first_newton(
    const io::SiCase& source, const CaseBeamReference& reference,
    const CaseBeamConstitutiveReference& law, const case_clock_detail::Grid& clock,
    CaseBeamMassGenerations generations, const CaseBeamLoadedInitial& initial,
    core::TrialId first_id, core::NumericalGeneration first_generation,
    const CaseFlowClockLimits& clock_limits, const structure::detail::BeamLogPrecision& log,
    const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& mass,
    const CaseBeamEndpointBalanceRequest& correction,
    const CaseBeamEndpointBalanceRequest& physical_endpoint, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan) noexcept {
    return advance_loaded_beam_step<CaseBeamLoadedFirst>(
        source, reference, law, clock, generations, initial, nullptr, first_id, first_generation,
        clock_limits, log, geometry, mass, correction, physical_endpoint, workspace, plan);
}

core::Result<CaseBeamLoadedBdf2> advance_case_beam_second_newton(
    const io::SiCase& source, const CaseBeamReference& reference,
    const CaseBeamConstitutiveReference& law, const case_clock_detail::Grid& clock,
    CaseBeamMassGenerations generations, const CaseBeamLoadedInitial& initial,
    const CaseBeamLoadedFirst& first, core::TrialId first_id,
    core::NumericalGeneration first_generation, const CaseFlowClockLimits& clock_limits,
    const structure::detail::BeamLogPrecision& log, const structure::PgReferenceLimits& geometry,
    const CaseBeamMassLimits& mass, const CaseBeamEndpointBalanceRequest& correction,
    const CaseBeamEndpointBalanceRequest& physical_endpoint, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan) noexcept {
    const BeamHistory history{initial.state(), first.state, first.endpoint.physical.supports,
                              first.endpoint.physical.physical_world, first.total_iterations};
    return advance_loaded_beam_step<CaseBeamLoadedBdf2>(
        source, reference, law, clock, generations, initial, &history, first_id, first_generation,
        clock_limits, log, geometry, mass, correction, physical_endpoint, workspace, plan);
}

core::Result<CaseBeamLoadedBdf2> advance_case_beam_next_newton(
    const io::SiCase& source, const CaseBeamReference& reference,
    const CaseBeamConstitutiveReference& law, const case_clock_detail::Grid& clock,
    CaseBeamMassGenerations generations, const CaseBeamLoadedInitial& initial,
    const CaseBeamStepState& older, const CaseBeamLoadedBdf2& previous, core::TrialId first_id,
    core::NumericalGeneration first_generation, const CaseFlowClockLimits& clock_limits,
    const structure::detail::BeamLogPrecision& log, const structure::PgReferenceLimits& geometry,
    const CaseBeamMassLimits& mass, const CaseBeamEndpointBalanceRequest& correction,
    const CaseBeamEndpointBalanceRequest& physical_endpoint, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan) noexcept {
    if (!initial.state().accepted().active() || !previous.state.accepted().active() ||
        !older.accepted().active() ||
        previous.start != initial.state().history().velocity.accepted ||
        initial.state().placement().target.model != previous.state.placement().target.model ||
        initial.state().placement().target.model_generation !=
            previous.state.placement().target.model_generation ||
        previous.state.velocity().time.step == 0 || previous.iterations == 0 ||
        previous.iterations >= previous.total_iterations ||
        previous.endpoint.algorithmic.target != previous.state.placement().target)
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation});
    const BeamHistory history{older, previous.state, previous.endpoint.supports,
                              previous.endpoint.physical_world, previous.total_iterations};
    return advance_loaded_beam_step<CaseBeamLoadedBdf2>(
        source, reference, law, clock, generations, initial, &history, first_id, first_generation,
        clock_limits, log, geometry, mass, correction, physical_endpoint, workspace, plan);
}

struct CaseBeamIntervalRestart {
    static CaseBeamLoadedInitial
    prepare(const io::SiCase& source, const CaseBeamReference& reference,
            const CaseBeamConstitutiveReference& law, const case_clock_detail::Grid& clock,
            CaseBeamMassGenerations generations, const CaseBeamLoadedInitial& initial,
            const CaseBeamLoadedStep& final, std::uint64_t completed,
            const CaseFlowClockLimits& clock_limits, const structure::detail::BeamLogPrecision& log,
            const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& mass,
            const CaseBeamEndpointBalanceRequest& policy, CaseBeamInertiaWorkspace& workspace,
            core::ResourcePlan& plan) {
        return std::visit(
            [&](const auto& last) {
                const auto& parent = last.state;
                const auto target = parent.placement().target;
                const CaseBeamStartupIdentity identity{
                    core::TrialId{sd::partition_add(target.trial.value(), 1)},
                    core::NumericalGeneration{
                        sd::partition_add(target.numerical_generation.value(), 1)},
                    parent.accepted().id()};
                return partition_take(CaseBeamLoadedInitial::prepare(
                    source, reference, law, clock, generations, parent.accepted().model(), identity,
                    clock_limits, log, geometry, mass, policy, workspace, plan,
                    initial.accuracy_ ? &*initial.accuracy_ : nullptr, &parent, completed,
                    last.total_iterations));
            },
            final);
    }
};

core::Result<CaseBeamLoadedInterval> run_case_beam_loaded_interval(
    const io::SiCase& source, const CaseBeamReference& reference,
    const CaseBeamConstitutiveReference& law, const case_clock_detail::Grid& clock,
    CaseBeamMassGenerations generations, const CaseBeamLoadedInitial& initial,
    const CaseFlowClockLimits& clock_limits, const structure::detail::BeamLogPrecision& log,
    const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& mass,
    const CaseBeamEndpointBalanceRequest& correction,
    const CaseBeamEndpointBalanceRequest& physical_endpoint, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan) noexcept {
    const auto started = std::chrono::steady_clock::now();
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CaseBeamLoadedInterval> {
            try {
                sd::ReferenceArithmetic math{geometry, plan};
                math.admit();
                math.cancel();
                if (clock.intervals.size() == 0 ||
                    clock.intervals.values().front().restart != CaseClockRestart::ItemInitial)
                    partition_fail(FailureCode::Unsupported);
                if (!initial.state().accepted().active() ||
                    initial.state().velocity().time.stamp != clock.stamp ||
                    initial.state().velocity().time.interval != 0 ||
                    geometry.cancellation != mass.cancellation)
                    partition_fail(FailureCode::StaleGeneration);
                const auto intervals = clock.intervals.values();
                const auto root = partition_take(partition_take(source.source_case()).get().root());
                const auto resources = root.resources.record();
                if (intervals.size() > clock_limits.maximum_intervals ||
                    plan.byte_limit() > resources.maximum_memory_bytes.unsigned_value())
                    partition_fail(FailureCode::ResourceExceeded);
                std::uint64_t total_steps{};
                for (std::size_t segment = 0; segment < intervals.size(); ++segment) {
                    const auto& interval = intervals[segment];
                    if (segment && interval.restart != CaseClockRestart::ItemStepChange &&
                        interval.restart != CaseClockRestart::ItemEvent &&
                        interval.restart != CaseClockRestart::ItemChartChange)
                        partition_fail(FailureCode::Unsupported);
                    if (segment && interval.restart == CaseClockRestart::ItemChartChange &&
                        interval.step != intervals[segment - 1].step)
                        partition_fail(FailureCode::InvalidInput);
                    if (!interval.steps ||
                        (segment && intervals[segment - 1].end != interval.begin))
                        partition_fail(FailureCode::InvalidInput);
                    total_steps = sd::partition_add(total_steps, interval.steps);
                    if (interval.steps > clock_limits.maximum_steps_per_interval ||
                        total_steps > resources.maximum_steps.unsigned_value())
                        partition_fail(FailureCode::ResourceExceeded);
                }
                const auto limit = exact_si(source, resources.maximum_wall_seconds, seconds, math);
                p::Work work{0, correction.maximum_interval_steps, mass.cancellation};
                const auto wall =
                    case_pg_intervals::rational(math.mul(limit, math.constant("1000000000")),
                                                geometry.algebra.maximum_value_bits, work);
                const auto check_budget = [&] {
                    math.cancel();
                    const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                             std::chrono::steady_clock::now() - started)
                                             .count();
                    if (p::compare(p::integer(elapsed).upper, wall.lower) >= 0)
                        partition_fail(FailureCode::ResourceExceeded);
                };
                check_budget();
                CaseBeamLoadedInterval output{
                    partition_take(plan.allocate<std::optional<CaseBeamLoadedBoundary>>(
                        sd::partition_index(intervals.size() - 1), operation)),
                    {},
                    partition_take(plan.allocate<std::optional<CaseBeamFirstPoint>>(
                        sd::partition_index(root.observations.size()), operation))};
                auto samples = output.observations.values();
                const CaseBeamLoadedInitial* start = &initial;
                std::size_t count{};
                std::uint64_t completed{};
                const auto state =
                    [](const CaseBeamLoadedStep& accepted) -> const CaseBeamStepState& {
                    return std::visit(
                        [](const auto& step) -> const CaseBeamStepState& { return step.state; },
                        accepted);
                };
                for (std::size_t segment = 0; segment < intervals.size(); ++segment) {
                    const auto steps = intervals[segment].steps;
                    const bool chart =
                        intervals[segment].restart == CaseClockRestart::ItemChartChange;
                    if (chart) {
                        generations.chart =
                            core::ChartGeneration{sd::partition_add(generations.chart.value(), 1)};
                        const auto previous = output.history.values();
                        if (!count || !previous[count - 1] || (count > 1 && !previous[count - 2]))
                            partition_fail(FailureCode::StaleGeneration);
                        const auto& parent = state(*previous[count - 1]);
                        const auto& older =
                            count == 1 ? start->state() : state(*previous[count - 2]);
                        output.boundaries.values()[segment - 1].emplace(CaseBeamChartChange{
                            older.history().velocity.accepted, parent.history().velocity.accepted,
                            generations.chart});
                    }
                    auto correction_policy = correction;
                    auto endpoint_policy = physical_endpoint;
                    for (auto* policy : {&correction_policy, &endpoint_policy}) {
                        policy->scales.context.cache.chart = generations.chart;
                        auto& generation = policy->scales.context.cache.interval;
                        generation = core::TimeIntervalGeneration{
                            sd::partition_add(generation.value(), segment)};
                    }
                    if (segment && !chart) {
                        auto& left = output.history.values()[count - 1];
                        if (!left)
                            partition_fail(FailureCode::StaleGeneration);
                        auto right = CaseBeamIntervalRestart::prepare(
                            source, reference, law, clock, generations, *start, *left, completed,
                            clock_limits, log, geometry, mass, endpoint_policy, workspace, plan);
                        auto& boundary = output.boundaries.values()[segment - 1].emplace(
                            CaseBeamPhysicalRestart{std::move(*left), std::move(right)});
                        start = &std::get<CaseBeamPhysicalRestart>(boundary).right;
                        check_budget();
                    }
                    if (!chart) {
                        count = 0;
                        auto retained_steps = steps;
                        for (auto i = segment + 1;
                             i < intervals.size() && retained_steps < 3 &&
                             intervals[i].restart == CaseClockRestart::ItemChartChange;
                             ++i)
                            retained_steps = sd::partition_add(retained_steps, intervals[i].steps);
                        output.history =
                            partition_take(plan.allocate<std::optional<CaseBeamLoadedStep>>(
                                sd::partition_index(std::min<std::uint64_t>(retained_steps, 3)),
                                operation));
                    }
                    auto history = output.history.values();
                    const auto retained = [&](std::size_t index) -> const CaseBeamLoadedStep& {
                        const auto& step = history[index];
                        if (!step)
                            partition_fail(FailureCode::StaleGeneration);
                        return *step;
                    };

                    for (std::uint64_t i = 0; i < steps; ++i) {
                        const auto& parent =
                            count == 0 ? start->state() : state(retained(count - 1));
                        const auto target = parent.placement().target;
                        const core::TrialId id{sd::partition_add(target.trial.value(), 1)};
                        const core::NumericalGeneration generation{
                            sd::partition_add(target.numerical_generation.value(), 1)};
                        const auto advance = [&]() -> CaseBeamLoadedStep {
                            if (count == 0)
                                return partition_take(advance_case_beam_first_newton(
                                    source, reference, law, clock, generations, *start, id,
                                    generation, clock_limits, log, geometry, mass,
                                    correction_policy, endpoint_policy, workspace, plan));
                            if (count == 1)
                                return partition_take(advance_case_beam_second_newton(
                                    source, reference, law, clock, generations, *start,
                                    std::get<CaseBeamLoadedFirst>(retained(0)), id, generation,
                                    clock_limits, log, geometry, mass, correction_policy,
                                    endpoint_policy, workspace, plan));
                            return partition_take(advance_case_beam_next_newton(
                                source, reference, law, clock, generations, *start,
                                state(retained(count - 2)),
                                std::get<CaseBeamLoadedBdf2>(retained(count - 1)), id, generation,
                                clock_limits, log, geometry, mass, correction_policy,
                                endpoint_policy, workspace, plan));
                        };
                        auto accepted = advance();
                        const auto points = std::visit(
                            [](const auto& step) { return step.observations.values(); }, accepted);
                        if (points.size() != samples.size())
                            partition_fail(FailureCode::StaleGeneration);
                        for (std::size_t j = 0; j < points.size(); ++j) {
                            if (!points[j])
                                continue;
                            if (samples[j])
                                partition_fail(FailureCode::InvalidInput);
                            samples[j] = points[j];
                        }
                        if (count == history.size()) {
                            history[0] = std::move(history[1]);
                            history[1] = std::move(history[2]);
                            --count;
                        }
                        history[count++].emplace(std::move(accepted));
                        ++completed;
                        check_budget();
                    }
                }
                for (const auto& sample : samples)
                    if (!sample)
                        partition_fail(FailureCode::Unsupported);
                return output;
            } catch (const p::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            } catch (const sd::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace uvlas::coupling::detail
