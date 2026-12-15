#include "case_pg_j1_constraints.hpp"

#include "case_pg_interval_private.hpp"
#include "enclosed_linear_private.hpp"
#include "io/si_case_detail.hpp"
#include "pg_aero_attachment.hpp"

namespace uvlas::coupling::detail {
namespace {
namespace a = aero::detail;
namespace m = a::p1;
using enum core::FailureCode;
using case_pg_intervals::interval;
using case_pg_intervals::rational;
using enclosed_linear::reject;
constexpr auto operation = core::Operation::EvaluateStep;
constexpr std::size_t axes = 3;

template <class T>
T take(core::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}

std::size_t components(core::Index count) {
    const std::array extent{count, static_cast<core::Index>(axes)};
    return static_cast<std::size_t>(take(core::checked_extent_product(extent, operation)));
}

struct ChartSource {
    ChartSource(const structure::PgSparseChart& prepared, io::SchemaIdentity case_identity,
                const CaseStructuralSupport* supports) noexcept
        : chart(prepared), identity(case_identity), motion(supports) {}

    const structure::PgSparseChart& chart;
    io::SchemaIdentity identity;
    const CaseStructuralSupport* motion;
};

struct ExactState {
    CaseFlowClockQuery query;
    structure::PgSparseChartInput position, velocity;
};

void check_sample(const ChartSource& owner, const case_clock_detail::Grid& clock,
                  structure::PgSparseChartIdentity chart, CaseFlowClockQuery query,
                  const CaseStructuralSupportSample* sample, std::size_t count) {
    const auto* motion = owner.motion;
    if (query.step != 0 || query.side != a::pchip::RequestedSide::Right ||
        query.interval >= clock.intervals.size() || (motion == nullptr) != (sample == nullptr))
        reject(InvalidInput);
    if (!io::detail::same_identity(owner.identity, clock.source) || clock.stamp != query.stamp)
        reject(StaleGeneration);
    if (!sample)
        return;
    const auto& address = sample->node().address;
    if (sample->chart() != chart ||
        !io::detail::same_identity(motion->source(), sample->source()) ||
        address.stamp != query.stamp || address.interval != query.interval ||
        address.step != query.step || address.side != query.side ||
        sample->node().seconds != clock.intervals.values()[query.interval].begin)
        reject(StaleGeneration);
    if (sample->orders() != 3 || sample->rows() != count / axes ||
        sample->original_rhs().size() / 3 != count || sample->original_rhs().size() % 3 != 0)
        reject(InvalidInput);
}
void check_words(structure::PgCartesianWords words, std::size_t count) {
    const bool paired = words.representation == core::Precision::TwoWord;
    if ((!paired && words.representation != core::Precision::Binary64) ||
        words.high.size() != count || words.low.size() != (paired ? count : 0U))
        reject(InvalidInput);
}

m::Interval word_interval(structure::PgCartesianWords words, std::size_t index, m::Work& work) {
    work.step();
    const auto high = enclosed_linear::finite_word(words.high[index]);
    return words.low.empty() ? high
                             : m::add(high, enclosed_linear::finite_word(words.low[index]), work);
}

void check_trial_time(const CaseAeroKinematicsView& motion,
                      const structure::ExactRational& expected, std::uint64_t maximum_bits,
                      core::ResourcePlan& memory, m::Work& work) {
    if (expected.numerator_bits() > maximum_bits || expected.denominator_bits() > maximum_bits)
        reject(ResourceExceeded);
    const auto words = take(io::detail::copy_rational_words(expected, memory, work.stop));
    const auto reference = words.view();
    const auto time = motion.time.time;
    const auto equal = [&](std::span<const std::uint32_t> left,
                           std::span<const std::uint32_t> right) {
        return std::ranges::equal(left, right, [&](auto a, auto b) {
            work.step();
            return a == b;
        });
    };
    if (time.sign != reference.sign || motion.time.stamp != motion.address.stamp ||
        motion.time.side != motion.address.side || !equal(time.numerator, reference.numerator) ||
        !equal(time.denominator, reference.denominator))
        reject(StaleGeneration);
}
} // namespace

core::Result<J1InitialRows> CasePgJ1Constraints::bind(J1InitialRows rows) const& noexcept {
    if (rows.layout.acceleration != acceleration_ || rows.layout.constraint != 0 ||
        rows.constraint.size() != 0 || rows.acceleration_rhs.size() != 0 ||
        rows.independent_constraints || rows.cartesian_constraints)
        return std::unexpected(core::Failure{InvalidInput, operation});
    rows.layout.constraint = rhs_.size();
    rows.cartesian_constraints = matrix();
    rows.acceleration_rhs = rhs_.values();
    rows.independent_constraints = independent_.values();
    return rows;
}

struct CasePgJ1ConstraintBuilder {
    static core::Result<CasePgJ1Constraints>
    prepare(const ChartSource& owner, const case_clock_detail::Grid& clock,
            const CaseStructuralSupportSample* sample,
            const std::variant<ExactState, const PgAeroTrial*>& state,
            const CasePgJ1ConstraintLimits& limits, core::ResourcePlan& plan,
            std::stop_token stop) noexcept;
};

core::Result<CasePgJ1Constraints>
CasePgJ1ConstraintBuilder::prepare(const ChartSource& owner, const case_clock_detail::Grid& clock,
                                   const CaseStructuralSupportSample* sample,
                                   const std::variant<ExactState, const PgAeroTrial*>& state,
                                   const CasePgJ1ConstraintLimits& limits, core::ResourcePlan& plan,
                                   std::stop_token stop) noexcept {
    return core::guard_entry(
        operation, PrecisionUnresolved, {}, [&]() -> core::Result<CasePgJ1Constraints> {
            try {
                m::Work work{0, limits.maximum_interval_steps, std::move(stop)};
                work.step();
                if (!a::p1_environment_supported())
                    reject(PrecisionUnsupported);
                if (m::compare(enclosed_linear::finite_word(limits.position_metres).lower, {}) <
                        0 ||
                    m::compare(
                        enclosed_linear::finite_word(limits.velocity_metres_per_second).lower, {}) <
                        0)
                    reject(InvalidInput);
                const auto& chart = owner.chart;
                const auto id = take(chart.identity());
                const auto& original = chart.original();
                const auto info = take(original.info());
                if (!info.common_cartesian)
                    reject(InvalidInput);
                const auto a_cols = components(info.columns);
                const auto c_rows = components(info.rows);
                const auto* exact = std::get_if<ExactState>(&state);
                std::optional<PgAeroState> startup;
                const auto query = [&] {
                    if (exact) {
                        if (exact->position.identity != id || exact->velocity.identity != id)
                            reject(StaleGeneration);
                        if (!std::cmp_equal(exact->position.values.size(), info.columns) ||
                            !std::cmp_equal(exact->velocity.values.size(), info.columns))
                            reject(InvalidInput);
                        check_sample(owner, clock, id, exact->query, sample, c_rows);
                        return exact->query;
                    }
                    const auto& trial = *std::get<const PgAeroTrial*>(state);
                    startup.emplace(take(trial.startup_state()));
                    const auto motion = take(trial.kinematics());
                    check_sample(owner, clock, id, motion.address, sample, c_rows);
                    if (!io::detail::same_identity(owner.identity, motion.source))
                        reject(StaleGeneration);
                    const auto layout = original.layout();
                    if (layout.size() != 1)
                        reject(Unsupported);
                    const auto& patch = layout.front();
                    if (patch.basis != startup->patch || patch.first != 0 ||
                        patch.count != info.columns)
                        reject(StaleGeneration);
                    check_trial_time(motion,
                                     clock.intervals.values()[motion.address.interval].begin,
                                     limits.maximum_rational_bits, plan, work);
                    check_words(startup->position, a_cols);
                    check_words(startup->velocity, a_cols);
                    return motion.address;
                }();
                if (std::cmp_greater(info.nonzeros, limits.maximum_coefficients))
                    reject(ResourceExceeded);
                auto offsets = take(plan.allocate<std::size_t>(info.rows + 1, operation));
                auto columns = take(plan.allocate<std::size_t>(info.nonzeros, operation));
                auto coefficients = take(
                    plan.allocate<std::optional<a::ScaledEnclosure>>(info.nonzeros, operation));
                auto rhs = take(plan.allocate<std::optional<a::ScaledEnclosure>>(
                    static_cast<core::Index>(c_rows), operation));
                const auto pivots = chart.pivots();
                auto independent = take(plan.allocate<std::size_t>(
                    static_cast<core::Index>(components(static_cast<core::Index>(pivots.size()))),
                    operation));
                for (std::size_t i = 0; i < pivots.size(); ++i) {
                    work.step();
                    const auto row = static_cast<std::size_t>(pivots[i].original_row);
                    if (row >= static_cast<std::size_t>(info.rows))
                        reject(StaleGeneration);
                    for (std::size_t axis = 0; axis < axes; ++axis)
                        independent.values()[i * axes + axis] = row * axes + axis;
                }
                a::LocalRootScratch rounding;
                constexpr auto representation = core::Precision::TwoWord;
                auto q =
                    take(plan.allocate<m::Interval>(static_cast<core::Index>(a_cols), operation));
                auto v =
                    take(plan.allocate<m::Interval>(static_cast<core::Index>(a_cols), operation));
                if (startup) {
                    for (std::size_t i = 0; i < a_cols; ++i) {
                        q.values()[i] = word_interval(startup->position, i, work);
                        v.values()[i] = word_interval(startup->velocity, i, work);
                    }
                } else if (exact) {
                    for (std::size_t column = 0; column < exact->position.values.size(); ++column)
                        for (std::size_t axis = 0; axis < axes; ++axis) {
                            const auto index = column * axes + axis;
                            q.values()[index] = rational(exact->position.values[column][axis],
                                                         limits.maximum_rational_bits, work);
                            v.values()[index] = rational(exact->velocity.values[column][axis],
                                                         limits.maximum_rational_bits, work);
                        }
                }
                enclosed_linear::ResidualCheck positions{numerics::linear::Norm::Infinity,
                                                         limits.position_metres, 0.};
                enclosed_linear::ResidualCheck velocities{numerics::linear::Norm::Infinity,
                                                          limits.velocity_metres_per_second, 0.};
                std::size_t nonzero = 0;
                for (std::size_t row = 0; row < static_cast<std::size_t>(info.rows); ++row) {
                    const auto first = row * axes;
                    offsets.values()[row] = nonzero;
                    std::array<m::Interval, axes> gq{}, gv{};
                    for (const auto& term : take(original.row(static_cast<core::Index>(row)))) {
                        const auto value =
                            rational(term.coefficient, limits.maximum_rational_bits, work);
                        if (nonzero >= coefficients.size())
                            reject(StaleGeneration);
                        const auto column = static_cast<std::size_t>(term.column);
                        if (column >= a_cols / axes)
                            reject(StaleGeneration);
                        columns.values()[nonzero] = column;
                        coefficients.values()[nonzero++].emplace(
                            a::enclose_p1_value(value, representation, rounding));
                        const auto col = column * axes;
                        for (std::size_t axis = 0; axis < axes; ++axis) {
                            work.step();
                            gq[axis] = m::add(
                                gq[axis], m::multiply(value, q.values()[col + axis], work), work);
                            gv[axis] = m::add(
                                gv[axis], m::multiply(value, v.values()[col + axis], work), work);
                        }
                    }
                    for (std::size_t axis = 0; axis < axes; ++axis) {
                        const auto index = first + axis;
                        const auto b =
                            sample ? interval(sample->original_rhs()[index], work)
                                   : rational(original.original_rows()[row].prescribed[axis],
                                              limits.maximum_rational_bits, work);
                        const auto db = sample
                                            ? interval(sample->original_rhs()[c_rows + index], work)
                                            : m::Interval{};
                        const auto ddb =
                            sample ? interval(sample->original_rhs()[2 * c_rows + index], work)
                                   : m::Interval{};
                        positions.add(m::subtract(gq[axis], b, work), b, 1., work);
                        velocities.add(m::subtract(gv[axis], db, work), db, 1., work);
                        rhs.values()[index].emplace(
                            a::enclose_p1_value(ddb, representation, rounding));
                    }
                }
                offsets.values().back() = nonzero;
                if (nonzero != coefficients.size())
                    reject(StaleGeneration);
                positions.finish();
                velocities.finish();
                work.step();
                return CasePgJ1Constraints{id,
                                           query,
                                           a_cols,
                                           std::move(coefficients),
                                           std::move(rhs),
                                           std::move(offsets),
                                           std::move(columns),
                                           std::move(independent),
                                           work.used};
            } catch (const m::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            }
        });
}

core::Result<CasePgJ1Constraints> prepare_case_pg_j1_constraints(
    const CasePgChart& owner, const case_clock_detail::Grid& clock, CaseFlowClockQuery query,
    const CaseStructuralSupportSample* sample, structure::PgSparseChartInput position,
    structure::PgSparseChartInput velocity, const CasePgJ1ConstraintLimits& limits,
    core::ResourcePlan& plan, std::stop_token stop) noexcept {
    return CasePgJ1ConstraintBuilder::prepare({owner.chart(), owner.source(), owner.motion()},
                                              clock, sample, ExactState{query, position, velocity},
                                              limits, plan, std::move(stop));
}

core::Result<CasePgJ1Constraints>
prepare_case_pg_j1_trial_constraints(const CasePgChart& owner, const case_clock_detail::Grid& clock,
                                     const CaseStructuralSupportSample* sample,
                                     const PgAeroTrial& trial,
                                     const CasePgJ1ConstraintLimits& limits,
                                     core::ResourcePlan& plan, std::stop_token stop) noexcept {
    return CasePgJ1ConstraintBuilder::prepare({owner.chart(), owner.source(), owner.motion()},
                                              clock, sample, &trial, limits, plan, std::move(stop));
}

core::Result<CasePgJ1Constraints> prepare_case_pg_j1_trial_constraints(
    const CaseStructuralSupport& owner, const case_clock_detail::Grid& clock,
    const CaseStructuralSupportSample& sample, const PgAeroTrial& trial,
    const CasePgJ1ConstraintLimits& limits, core::ResourcePlan& plan,
    std::stop_token stop) noexcept {
    return CasePgJ1ConstraintBuilder::prepare({owner.support().chart(), owner.source(), &owner},
                                              clock, &sample, &trial, limits, plan,
                                              std::move(stop));
}

} // namespace uvlas::coupling::detail
