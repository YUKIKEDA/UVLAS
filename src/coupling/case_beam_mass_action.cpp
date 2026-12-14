#include "case_beam_mass_action.hpp"

#include "case_beam_reference_velocity.hpp"
#include "case_component_precision_private.hpp"
#include "io/si_case_detail.hpp"
#include "io/si_exact_words.hpp"

#include <algorithm>

namespace uvlas::coupling::detail {
namespace m = aero::detail::p1;
namespace {
using case_components::reject;
using core::FailureCode;
constexpr auto operation = core::Operation::EvaluateStructure;
constexpr std::size_t extent = CaseBeamMassAction::maximum_coefficients;
constexpr std::size_t twist = 6;
constexpr std::size_t rows = 12;

template <class T>
T read(core::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}

template <class F>
auto guarded(F&& body) noexcept -> decltype(body()) {
    using Result = decltype(body());
    return core::guard_entry(operation, FailureCode::PrecisionUnresolved, {}, [&]() -> Result {
        try {
            return body();
        } catch (core::Failure failure) {
            failure.operation = operation;
            return std::unexpected(failure);
        } catch (const m::ArithmeticFailure& failure) {
            return std::unexpected(core::Failure{failure.code, operation});
        }
    });
}

void check(const m::Interval& v, m::Work& work) {
    work.step();
    auto normalized = [](const m::Bound& endpoint) {
        const auto bits = m::bits(endpoint.mantissa);
        // Outward rounding can carry into the next exact power of two.
        return bits <= 256 ||
               (bits == 257 && m::magnitude(endpoint.mantissa) == (m::Integer{1} << 256));
    };
    if (!normalized(v.lower) || !normalized(v.upper) || m::compare(v.lower, v.upper) > 0)
        reject(FailureCode::InvalidInput);
}

m::Interval exact(const structure::ExactRational& value, const CaseBeamMassLimits& limits,
                  m::Work& work, core::ResourcePlan& plan) {
    if (value.numerator_bits() > limits.maximum_exact_section_bits ||
        value.denominator_bits() > limits.maximum_exact_section_bits)
        reject(FailureCode::ResourceExceeded);
    const auto words = read(io::detail::copy_rational_words(value, plan, limits.cancellation));
    const auto p = words.view();
    return case_components::rational({p.sign, p.numerator, p.denominator},
                                     limits.maximum_exact_section_bits, work);
}

m::Interval norm(std::span<const m::Interval> coefficients, m::Work& work) {
    m::Interval bound{};
    for (const auto& c : coefficients)
        bound = m::add(bound, m::absolute(c), work);
    return bound;
}

void add_scaled(std::span<m::Interval> out, std::span<const m::Interval> in,
                const m::Interval& scale, m::Work& work) {
    work.step();
    if (scale.lower.mantissa == 0 && scale.upper.mantissa == 0)
        return;
    for (std::size_t j = 0; j < in.size(); ++j)
        out[j] = m::add(out[j], m::multiply(in[j], scale, work), work);
}
void add_polynomial_product(std::span<m::Interval> out, const CaseBeamVelocityPolynomial& a,
                            const CaseBeamVelocityPolynomial& b, bool subtract, m::Work& work) {
    for (std::size_t i = 0; i < a.coefficients.size(); ++i)
        for (std::size_t j = 0; j < b.coefficients.size(); ++j) {
            const auto product = m::multiply(a.coefficients[i], b.coefficients[j], work);
            auto& term = out[i + j];
            term = subtract ? m::subtract(term, product, work) : m::add(term, product, work);
        }
}

m::Interval product_tail(const CaseBeamVelocityPolynomial& a, const CaseBeamVelocityPolynomial& b,
                         const m::Interval& a_norm, const m::Interval& b_norm, m::Work& work) {
    const m::Interval ta{a.uniform_tail, a.uniform_tail}, tb{b.uniform_tail, b.uniform_tail};
    return m::add(m::multiply(a_norm, tb, work), m::multiply(m::add(b_norm, tb, work), ta, work),
                  work);
}
} // namespace

struct CaseBeamMassAction::Data {
    struct Column {
        std::size_t start{}, count{};
        m::Interval radius, norm;
    };
    std::optional<io::SchemaIdentity> source;
    std::uint64_t beam{};
    std::optional<core::EvaluationTarget> target;
    std::optional<CaseBeamMassGenerations> generations;
    m::Interval length;
    std::array<std::array<m::Interval, twist>, twist> section;
    std::array<std::array<Column, twist>, rows> columns;
    core::PlannedBuffer<m::Interval> coefficients;
    std::size_t degree_extent{};
    std::uint64_t preparation_work{};
};

CaseBeamMassAction::CaseBeamMassAction(core::PlannedBuffer<Data>&& data) noexcept
    : data_(std::move(data)) {}
CaseBeamMassAction::CaseBeamMassAction(CaseBeamMassAction&&) noexcept = default;
CaseBeamMassAction& CaseBeamMassAction::operator=(CaseBeamMassAction&&) noexcept = default;
CaseBeamMassAction::~CaseBeamMassAction() = default;

core::Result<CaseBeamMassAction> CaseBeamMassAction::prepare(const CaseBeamReference& owner,
                                                             const core::TrialState& trial,
                                                             CaseBeamMassGenerations generations,
                                                             const CaseBeamMassKinematics& input,
                                                             const CaseBeamMassLimits& limits,
                                                             core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<CaseBeamMassAction> {
        m::Work work{0, limits.maximum_scalar_work, limits.cancellation};
        work.step();
        if (!trial.active() || trial.target() != input.target || generations != input.generations)
            reject(FailureCode::StaleGeneration);
        const auto& reference = read(owner.view()).get();
        if (!io::detail::same_identity(reference.case_source, input.case_source) ||
            reference.beam != input.beam || reference.section_symmetry_policy != input.symmetry)
            reject(FailureCode::StaleGeneration);
        auto remaining = limits;
        remaining.maximum_scalar_work -= work.used;
        auto kernel = read(prepare_columns(reference, input.columns, remaining, plan));
        auto& p = kernel.data_.values().front();
        p.target = input.target;
        p.generations = generations;
        return kernel;
    });
}

core::Result<CaseBeamMassAction> CaseBeamMassAction::prepare_reference(
    const CaseBeamReference& owner, const structure::detail::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& limits,
    core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<CaseBeamMassAction> {
        const auto& reference = read(owner.view()).get();
        const auto qualified = read(prepare_case_beam_placement_velocity(
            reference, reference.endpoints, precision, geometry, limits, plan));
        auto remaining = limits;
        remaining.maximum_scalar_work -= qualified.scalar_work();
        return prepare_columns(reference, read(qualified.view()), remaining, plan);
    });
}

core::Result<CaseBeamMassActionResult> CaseBeamMassAction::evaluate_physical_bdf2(
    const CaseBeamReference& owner, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    std::span<const CaseBeamAcceptedWorldVelocity> history, const CaseFlowClockLimits& clock_limits,
    const structure::detail::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& limits,
    core::ResourcePlan& plan) noexcept {
    return evaluate_current(owner, placement, generations, clock, trial, current, history,
                            clock_limits, precision, geometry, limits, plan, false);
}

core::Result<CaseBeamMassActionResult> CaseBeamMassAction::evaluate_physical_bdf2_inertia(
    const CaseBeamReference& owner, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    std::span<const CaseBeamAcceptedWorldVelocity> history, const CaseFlowClockLimits& clock_limits,
    const structure::detail::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& limits,
    core::ResourcePlan& plan) noexcept {
    return evaluate_current(owner, placement, generations, clock, trial, current, history,
                            clock_limits, precision, geometry, limits, plan, true);
}

core::Result<CaseBeamMassActionResult> CaseBeamMassAction::evaluate_current(
    const CaseBeamReference& owner, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    std::span<const CaseBeamAcceptedWorldVelocity> history, const CaseFlowClockLimits& clock_limits,
    const structure::detail::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& limits,
    core::ResourcePlan& plan, bool include_velocity) noexcept {
    return guarded([&]() -> core::Result<CaseBeamMassActionResult> {
        m::Work work{0, limits.maximum_scalar_work, limits.cancellation};
        work.step();
        const auto& reference = read(owner.view()).get();
        if (!trial.active() || placement.target != trial.target() ||
            placement.generations != generations ||
            !io::detail::same_identity(reference.case_source, placement.source) ||
            placement.beam != reference.beam ||
            placement.symmetry != reference.section_symmetry_policy)
            reject(FailureCode::StaleGeneration);
        auto exact_cap = geometry;
        const auto physical = read(evaluate_case_beam_bdf2(
            owner, clock, trial, current, history, {generations.reference, generations.precision},
            clock_limits, exact_cap, plan));
        exact_cap.maximum_scalar_operations -= physical.work.scalar_operations;

        std::array<structure::detail::BeamRightChartJacobian, 2> projection;
        std::array<CaseBeamAccelerationDirection, 2> direction{};
        auto interval = [&](const auto& interval_value) {
            m::Interval result{exact(interval_value.lower, limits, work, plan).lower,
                               exact(interval_value.upper, limits, work, plan).upper};
            check(result, work);
            return result;
        };
        for (std::size_t node = 0; node < direction.size(); ++node) {
            const auto& pose = placement.ends[node];
            const auto& acceleration = physical.ends[node];
            projection[node] = read(structure::detail::beam_right_chart_jacobian(
                placement.chart_anchors[node], {pose.rotation, pose.origin_metres},
                reference.material_length_metres, precision.maximum_rotation_width_radians,
                exact_cap, plan));
            exact_cap.maximum_scalar_operations -= projection[node].work.scalar_operations;

            // The time derivative of the rotating body basis applied to its
            // own angular velocity is -omega x omega = 0.
            for (std::size_t i = 0; i < 3; ++i) {
                direction[node].world_metres_per_second_squared[i] =
                    interval(acceleration.translation_metres_per_second_squared[i]);
                const auto omega =
                    interval(acceleration.spatial_rotation_radians_per_second_squared[i]);
                for (std::size_t j = 0; j < 3; ++j) {
                    auto& body = direction[node].right_chart_radians_per_second_squared[j];
                    body = m::add(body,
                                  m::multiply(exact(pose.rotation[3 * i + j], limits, work, plan),
                                              omega, work),
                                  work);
                }
            }
        }
        const auto world_velocity = [&](std::size_t node) -> structure::detail::BeamWorldVelocity {
            return {current.ends[node].translation_metres_per_second,
                    current.ends[node].spatial_rotation_radians_per_second};
        };
        const std::array physical_velocity{world_velocity(0), world_velocity(1)};
        auto remaining = limits;
        remaining.maximum_scalar_work -= work.used;
        const auto qualified = read(prepare_case_beam_placement_velocity(
            reference, placement.ends, precision, exact_cap, remaining, plan,
            include_velocity ? &physical_velocity : nullptr));
        remaining.maximum_scalar_work -= qualified.scalar_work();
        const auto kernel =
            read(prepare_columns(reference, read(qualified.view()), remaining, plan));
        const auto preparation = kernel.data_.values().front().preparation_work;
        remaining.maximum_scalar_work -= preparation;
        const auto motion =
            include_velocity ? std::optional{read(qualified.material_motion())} : std::nullopt;
        auto mass =
            read(kernel.apply_columns(direction, remaining, plan, motion ? &*motion : nullptr));
        work.limit -= qualified.scalar_work() + preparation + mass.scalar_work;

        // The iterate direction is given in the chart at the unchanged
        // anchor. Virtual work pulls current-body moments back by J_r^T.
        for (std::size_t node = 0; node < mass.ends.size(); ++node) {
            auto& moment = mass.ends[node].right_chart_newton_metres;
            const auto body = moment;
            moment = {};
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t j = 0; j < 3; ++j)
                    moment[j] = m::add(
                        moment[j],
                        m::multiply(interval(projection[node].entries[3 * i + j]), body[i], work),
                        work);
        }
        work.step();
        return CaseBeamMassActionResult{physical.target, std::move(mass.ends),
                                        work.used + qualified.scalar_work() + preparation +
                                            mass.scalar_work};
    });
}

core::Result<CaseBeamMassAction> CaseBeamMassAction::prepare_columns(
    const CaseBeamReferenceData& reference, const CaseBeamVelocityColumns& input,
    const CaseBeamMassLimits& limits, core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<CaseBeamMassAction> {
        m::Work work{0, limits.maximum_scalar_work, limits.cancellation};
        std::size_t count = 0, largest = 0;
        for (const auto& column : input)
            for (const auto& component : column) {
                work.step();
                if (component.coefficients.size() > extent)
                    reject(FailureCode::ResourceExceeded);
                const m::Interval radius{component.uniform_tail, component.uniform_tail};
                check(radius, work);
                if (m::compare(radius.lower, {}) < 0)
                    reject(FailureCode::InvalidInput);
                count += component.coefficients.size();
                largest = std::max(largest, component.coefficients.size());
            }
        auto data = read(plan.allocate<Data>(1, operation));
        auto& prepared = data.values().front();
        prepared.coefficients =
            read(plan.allocate<m::Interval>(static_cast<core::Index>(count), operation));
        prepared.degree_extent = largest;
        prepared.length = exact(reference.material_length_metres, limits, work, plan);
        if (m::compare(prepared.length.lower, {}) <= 0)
            reject(FailureCode::PrecisionUnresolved);
        std::optional<m::Interval> pi;
        for (std::size_t i = 0; i < twist; ++i)
            for (std::size_t j = 0; j < twist; ++j) {
                const auto& coefficient = reference.section.spatial_inertia[i * twist + j];
                auto interval = exact(coefficient.rational, limits, work, plan);
                if (coefficient.times_pi) {
                    if (!pi)
                        pi = m::pi_constant(work);
                    interval = m::multiply(interval, *pi, work);
                }
                prepared.section[i][j] = std::move(interval);
            }
        std::size_t offset = 0;
        for (std::size_t i = 0; i < rows; ++i)
            for (std::size_t j = 0; j < twist; ++j) {
                const auto& component = input[i][j];
                auto destination =
                    prepared.coefficients.values().subspan(offset, component.coefficients.size());
                for (std::size_t k = 0; k < destination.size(); ++k) {
                    check(component.coefficients[k], work);
                    destination[k] = component.coefficients[k];
                }
                prepared.columns[i][j] = {offset,
                                          destination.size(),
                                          {component.uniform_tail, component.uniform_tail},
                                          norm(destination, work)};
                offset += destination.size();
            }
        work.step();
        prepared.source = reference.case_source;
        prepared.beam = reference.beam;
        prepared.preparation_work = work.used;
        return CaseBeamMassAction{std::move(data)};
    });
}

core::Result<CaseBeamMassActionResult>
CaseBeamMassAction::apply(const core::TrialState& trial, CaseBeamMassGenerations generations,
                          const std::array<CaseBeamAccelerationDirection, 2>& direction,
                          const CaseBeamMassLimits& limits,
                          core::ResourcePlan& plan) const noexcept {
    return guarded([&]() -> core::Result<CaseBeamMassActionResult> {
        m::Work work{0, limits.maximum_scalar_work, limits.cancellation};
        work.step();
        if (data_.size() != 1 || !trial.active())
            reject(FailureCode::StaleGeneration);
        const auto& p = data_.values().front();
        const auto target = trial.target();
        if (p.target != target || p.generations != generations)
            reject(FailureCode::StaleGeneration);
        auto remaining = limits;
        remaining.maximum_scalar_work -= work.used;
        auto action = read(apply_columns(direction, remaining, plan));
        return CaseBeamMassActionResult{target, std::move(action.ends),
                                        work.used + action.scalar_work};
    });
}

core::Result<CaseBeamReferenceMassResult>
CaseBeamMassAction::apply_reference(const std::array<CaseBeamAccelerationDirection, 2>& direction,
                                    const CaseBeamMassLimits& limits,
                                    core::ResourcePlan& plan) const noexcept {
    return guarded([&]() -> core::Result<CaseBeamReferenceMassResult> {
        m::Work work{0, limits.maximum_scalar_work, limits.cancellation};
        work.step();
        if (data_.size() != 1 || data_.values().front().target)
            reject(FailureCode::StaleGeneration);
        auto remaining = limits;
        remaining.maximum_scalar_work -= work.used;
        auto action = read(apply_columns(direction, remaining, plan));
        action.scalar_work += work.used;
        return action;
    });
}

core::Result<CaseBeamReferenceMassResult>
CaseBeamMassAction::apply_columns(const std::array<CaseBeamAccelerationDirection, 2>& direction,
                                  const CaseBeamMassLimits& limits, core::ResourcePlan& plan,
                                  const CaseBeamMaterialMotion* motion) const noexcept {
    return guarded([&]() -> core::Result<CaseBeamReferenceMassResult> {
        m::Work work{0, limits.maximum_scalar_work, limits.cancellation};
        const auto& p = data_.values().front();
        const std::size_t n = p.degree_extent;
        const auto force_extent = motion == nullptr ? n : 2 * n - 1;
        const auto factor_count = n == 0 ? 0 : n + force_extent - 1;
        auto workspace = read(plan.allocate<m::Interval>(
            static_cast<core::Index>(2 * twist * n + twist * force_extent + factor_count),
            operation));
        const auto memory = workspace.values();
        auto velocity = memory.first(twist * n);
        auto moments = memory.subspan(twist * n, twist * n);
        auto momentum = memory.subspan(2 * twist * n, twist * force_extent);
        auto factors = memory.last(factor_count);
        for (std::size_t k = 0; k < factors.size(); ++k)
            factors[k] =
                m::divide(m::integer(1), m::integer(static_cast<std::int64_t>(k + 1)), work);
        std::array<m::Interval, twist> velocity_tail{}, momentum_tail{}, momentum_norm{};
        for (std::size_t i = 0; i < rows; ++i) {
            const auto k = i % twist;
            const auto& node = direction[i / twist];
            const auto& amount = k < 3 ? node.world_metres_per_second_squared[k]
                                       : node.right_chart_radians_per_second_squared[k - 3];
            check(amount, work);
            const auto magnitude = m::absolute(amount);
            for (std::size_t j = 0; j < twist; ++j) {
                const auto& column = p.columns[i][j];
                const auto coefficients =
                    p.coefficients.values().subspan(column.start, column.count);
                add_scaled(velocity.subspan(j * n, n), coefficients, amount, work);
                velocity_tail[j] =
                    m::add(velocity_tail[j], m::multiply(magnitude, column.radius, work), work);
            }
        }
        if (motion != nullptr) {
            for (std::size_t axis = 0; axis < twist; ++axis) {
                const auto& bias = motion->body_velocity_rate[axis];
                add_scaled(velocity.subspan(axis * n, n), bias.coefficients, m::integer(1), work);
                velocity_tail[axis] =
                    m::add(velocity_tail[axis], {bias.uniform_tail, bias.uniform_tail}, work);
            }
        }
        for (std::size_t i = 0; i < twist; ++i) {
            auto component = momentum.subspan(i * force_extent, n);
            for (std::size_t j = 0; j < twist; ++j) {
                const auto& entry = p.section[i][j];
                add_scaled(component, velocity.subspan(j * n, n), entry, work);
                momentum_tail[i] =
                    m::add(momentum_tail[i],
                           m::multiply(m::absolute(entry), velocity_tail[j], work), work);
            }
        }
        if (motion != nullptr) {
            auto storage =
                read(plan.allocate<m::Interval>(static_cast<core::Index>(twist * n), operation));
            std::array<CaseBeamVelocityPolynomial, twist> physical_momentum;
            std::array<m::Interval, twist> speed_norm{}, physical_momentum_norm{};
            for (std::size_t i = 0; i < twist; ++i) {
                const auto component = storage.values().subspan(i * n, n);
                m::Interval tail{};
                for (std::size_t j = 0; j < twist; ++j) {
                    const auto& speed = motion->velocity[j];
                    const auto& entry = p.section[i][j];
                    add_scaled(component, speed.coefficients, entry, work);
                    tail = m::add(tail,
                                  m::multiply(m::absolute(entry),
                                              {speed.uniform_tail, speed.uniform_tail}, work),
                                  work);
                }
                physical_momentum[i] = {component, tail.upper};
                speed_norm[i] = norm(motion->velocity[i].coefficients, work);
                physical_momentum_norm[i] = norm(component, work);
            }
            // The body momentum transport is (omega x p, V x p + omega x h).
            auto add_cross = [&](std::size_t destination, std::size_t speed, std::size_t impulse) {
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    auto wrench =
                        momentum.subspan((destination + axis) * force_extent, force_extent);
                    const auto j = (axis + 1) % 3, k = (axis + 2) % 3;
                    const auto accumulate = [&](std::size_t l, std::size_t r, bool subtract) {
                        const auto& v = motion->velocity[speed + l];
                        const auto& p_i = physical_momentum[impulse + r];
                        add_polynomial_product(wrench, v, p_i, subtract, work);
                        auto& tail = momentum_tail[destination + axis];
                        tail = m::add(tail,
                                      product_tail(v, p_i, speed_norm[speed + l],
                                                   physical_momentum_norm[impulse + r], work),
                                      work);
                    };
                    accumulate(j, k, false);
                    accumulate(k, j, true);
                }
            };
            add_cross(0, 3, 0);
            add_cross(3, 0, 0);
            add_cross(3, 3, 3);
        }
        for (std::size_t i = 0; i < twist; ++i) {
            const auto component = momentum.subspan(i * force_extent, force_extent);
            momentum_norm[i] = norm(component, work);
            // ∫ t^k f(t) dt on [0,1]. Share these moments across all 12 rows.
            for (std::size_t k = 0; k < n; ++k)
                for (std::size_t l = 0; l < force_extent; ++l) {
                    auto& value = moments[i * n + k];
                    value = m::add(value, m::multiply(component[l], factors[k + l], work), work);
                }
        }
        CaseBeamReferenceMassResult result{*p.source, p.beam};
        for (std::size_t i = 0; i < rows; ++i) {
            m::Interval sum{}, error{};
            for (std::size_t j = 0; j < twist; ++j) {
                const auto& column = p.columns[i][j];
                const auto coefficients =
                    p.coefficients.values().subspan(column.start, column.count);
                for (std::size_t k = 0; k < coefficients.size(); ++k)
                    sum = m::add(sum, m::multiply(coefficients[k], moments[j * n + k], work), work);
                // Products with the omitted tails on either side and their cross term.
                const auto b = m::add(column.norm, column.radius, work);
                error = m::add(error,
                               m::add(m::multiply(column.radius, momentum_norm[j], work),
                                      m::multiply(b, momentum_tail[j], work), work),
                               work);
            }
            const m::Interval expanded{m::subtract(sum, error, work).lower,
                                       m::add(sum, error, work).upper};
            auto& node = result.ends[i / twist];
            const auto axis = i % twist;
            auto& row =
                axis < 3 ? node.world_newtons[axis] : node.right_chart_newton_metres[axis - 3];
            row = m::multiply(p.length, expanded, work);
        }
        work.step();
        result.scalar_work = work.used;
        return result;
    });
}

} // namespace uvlas::coupling::detail
