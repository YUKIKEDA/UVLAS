#include "case_beam_bdf2.hpp"

#include "io/si_case_detail.hpp"

namespace uvlas::coupling::detail {
bool case_beam_velocity_matches(const CaseBeamReferenceData& reference,
                                const CaseBeamProjectedWorldVelocity& sample,
                                CaseBeamBdf2Generations generations,
                                const core::EvaluationTarget& target,
                                core::NumericalGeneration generation,
                                core::StateFingerprint payload) noexcept {
    return io::detail::same_identity(reference.case_source, sample.source) &&
           reference.beam == sample.beam && reference.section_symmetry_policy == sample.symmetry &&
           sample.generations == generations && sample.model == target.model &&
           sample.model_generation == target.model_generation &&
           sample.numerical_generation == generation && sample.state_payload == payload;
}

namespace {
namespace m = structure::detail;
using core::FailureCode;
constexpr auto operation = core::Operation::EvaluateStep;

CaseBeamPhysicalInterval
derivative(const CaseBeamPhysicalInterval& current, const CaseBeamPhysicalInterval& parent,
           const CaseBeamPhysicalInterval& older, const structure::ExactRational& twice_h,
           const structure::ExactRational& three, const structure::ExactRational& four,
           m::ReferenceArithmetic& a) {
    if (a.compare(current.lower, current.upper) > 0 || a.compare(parent.lower, parent.upper) > 0 ||
        a.compare(older.lower, older.upper) > 0)
        m::partition_fail(FailureCode::InvalidInput);
    auto bound = [&](const auto& now, const auto& last, const auto& earliest) {
        return a.div(a.add(a.sub(a.mul(three, now), a.mul(four, last)), earliest), twice_h);
    };
    return {bound(current.lower, parent.upper, older.lower),
            bound(current.upper, parent.lower, older.upper)};
}
} // namespace

bool case_beam_consecutive(const case_clock_detail::Grid* grid, const CaseFlowClockQuery& previous,
                           const CaseFlowClockQuery& next) noexcept {
    if (next.stamp != previous.stamp)
        return false;
    if (previous.interval == next.interval)
        return next.step > 0 && next.step - 1 == previous.step;
    if (!grid || grid->stamp != next.stamp || next.interval >= grid->intervals.size() ||
        next.interval == 0 || previous.interval != next.interval - 1 || next.step != 1 ||
        previous.side != aero::detail::pchip::RequestedSide::Left)
        return false;
    const auto& left = grid->intervals.values()[previous.interval];
    const auto& right = grid->intervals.values()[next.interval];
    return right.restart == CaseClockRestart::ItemChartChange && previous.step == left.steps &&
           left.end == right.begin && left.step == right.step;
}

core::Result<CaseBeamBdf2Acceleration> evaluate_case_beam_bdf2(
    const CaseBeamReference& owner, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    std::span<const CaseBeamAcceptedWorldVelocity> history, CaseBeamBdf2Generations generations,
    const CaseFlowClockLimits& clock_limits, const structure::PgReferenceLimits& limits,
    core::ResourcePlan& plan) noexcept {
    auto result = m::partition_entry([&]() -> core::Result<CaseBeamBdf2Acceleration> {
        m::ReferenceArithmetic a{limits, plan};
        a.cancel();
        if (!trial.active() || history.size() != 2)
            m::partition_fail(FailureCode::StaleGeneration);
        const auto& ref = m::partition_take(owner.view()).get();
        const auto target = trial.target();
        const auto& parent = history[0];
        const auto& older = history[1];
        const auto& parent_key = parent.accepted;
        const auto& older_key = older.accepted;
        if (!io::detail::same_identity(ref.case_source, clock.source) ||
            target.parent != parent_key || parent.predecessor != older_key ||
            older_key.generation >= parent_key.generation || older_key.id >= parent_key.id)
            m::partition_fail(FailureCode::StaleGeneration);
        const auto& p = history[0].projection.get();
        const auto& o = history[1].projection.get();
        if (!case_beam_velocity_matches(ref, current, generations, target,
                                        target.numerical_generation, target.payload) ||
            !case_beam_velocity_matches(ref, p, generations, target, parent_key.generation,
                                        parent_key.payload) ||
            !case_beam_velocity_matches(ref, o, generations, target, older_key.generation,
                                        older_key.payload))
            m::partition_fail(FailureCode::StaleGeneration);
        if (!case_beam_consecutive(&clock, o.time, p.time) ||
            !case_beam_consecutive(&clock, p.time, current.time))
            m::partition_fail(FailureCode::StaleGeneration);

        auto time = [&](const CaseFlowClockQuery& at) {
            return m::partition_take(evaluate_case_reference_clock(clock, clock, at, clock_limits,
                                                                   plan, limits.cancellation));
        };
        // Three borrowed stencils hold 72 interval endpoints. Reserve room for
        // 24 output endpoints, the clock rationals and bounded leaf temporaries.
        a.admit(128);
        const auto now = time(current.time), last = time(p.time), first = time(o.time);
        const auto h = a.sub(now.seconds, last.seconds);
        if (h.sign() <= 0 || h != a.sub(last.seconds, first.seconds))
            m::partition_fail(FailureCode::StaleGeneration);
        const auto twice_h = a.add(h, h);
        const auto three = a.constant("3"), four = a.constant("4");

        CaseBeamBdf2Acceleration output{target, {}, {}};
        for (std::size_t node = 0; node < output.ends.size(); ++node) {
            const auto& x = current.ends[node];
            const auto& y = p.ends[node];
            const auto& z = o.ends[node];
            auto& destination = output.ends[node];
            for (std::size_t axis = 0; axis < 3; ++axis) {
                destination.translation_metres_per_second_squared[axis] = derivative(
                    x.translation_metres_per_second[axis], y.translation_metres_per_second[axis],
                    z.translation_metres_per_second[axis], twice_h, three, four, a);
                destination.spatial_rotation_radians_per_second_squared[axis] = derivative(
                    x.spatial_rotation_radians_per_second[axis],
                    y.spatial_rotation_radians_per_second[axis],
                    z.spatial_rotation_radians_per_second[axis], twice_h, three, four, a);
            }
        }
        a.cancel();
        output.work = a.info();
        return output;
    });
    if (!result)
        result.error().operation = operation;
    return result;
}

} // namespace uvlas::coupling::detail
