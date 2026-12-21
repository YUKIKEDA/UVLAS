#include "fixed_bdf2_circulation.hpp"

#include "aero/p1_interval_private.hpp"
#include "aero/query_coordinates_private.hpp"
#include "case_component_precision_private.hpp"
#include "case_pg_bare_j1.hpp"
#include "fixed_wake_transport.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <utility>

namespace uvlas::coupling::detail {
namespace a = aero::detail;
namespace m = a::p1;
namespace p = a::pchip;

namespace {
using enum core::FailureCode;
constexpr auto operation = core::Operation::EvaluateAero;

[[noreturn]] void reject(core::FailureCode reason) {
    throw m::ArithmeticFailure{reason};
}
template <class T>
T read(core::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}

bool compare_words(std::span<const std::uint32_t> a, std::span<const std::uint32_t> b,
                   m::Work& work) {
    return std::ranges::equal(a, b, [&](auto lhs, auto rhs) {
        work.step();
        return lhs == rhs;
    });
}
bool same_rational(p::RationalView a, p::RationalView b, m::Work& work) {
    work.step();
    return a.sign == b.sign && compare_words(a.numerator, b.numerator, work) &&
           compare_words(a.denominator, b.denominator, work);
}
bool same_identity(const io::SchemaIdentity& x, const io::SchemaIdentity& y) {
    return x.source == y.source && x.contract_revision == y.contract_revision &&
           x.representation_revision == y.representation_revision;
}

bool same_address(CaseFlowClockQuery x, CaseFlowClockQuery y) {
    return x.stamp == y.stamp && x.interval == y.interval && x.step == y.step && x.side == y.side;
}

p::RationalView rational_view(const io::detail::SiRationalWords& value) {
    const auto words = value.view();
    return {words.sign, words.numerator, words.denominator};
}

template <class Sample>
bool same_case(const Sample& a, const Sample& b) {
    const auto x = a.source();
    const auto y = b.source();
    const auto ax = a.address();
    const auto ay = b.address();
    return same_identity(x, y) && ax.stamp == ay.stamp && ax.interval == ay.interval &&
           a.restart() == b.restart();
}

void verify_ambient(const CaseClockedFlowSample& clock, const ProjectedCaseUniformFlow& flow,
                    m::Work& work) {
    const auto& x = clock.ambient().source();
    const auto& y = flow.source();
    if (x.requested_side != y.requested_side || read(x.jet.stamp()) != read(y.jet.stamp()) ||
        !same_rational(read(clock.time()), read(y.jet.time()), work))
        reject(StaleGeneration);
    for (std::size_t k = 0; k < 3; ++k)
        if (!same_rational(read(x.jet.velocity(k)), read(y.jet.velocity(k)), work) ||
            !same_rational(read(x.jet.time_partial(k)), read(y.jet.time_partial(k)), work))
            reject(StaleGeneration);
}

void verify_history(const CaseClockedFlowSample& clock, const DiscreteCirculation& result,
                    m::Work& work) {
    verify_ambient(clock, result.flow(), work);
}

void verify_known_time(const CaseClockedKnownFlowSample& clock, p::PchipInputStamp stamp,
                       p::RequestedSide side, p::RationalView time, m::Work& work) {
    const auto& ambient = clock.ambient();
    if (read(ambient.stamp()) != stamp || ambient.requested_side() != side ||
        !same_rational(read(clock.time()), time, work))
        reject(StaleGeneration);
}

void verify_history(const CaseClockedKnownFlowSample& clock, const DiscreteKnownCirculation& result,
                    m::Work& work) {
    if (!same_identity(clock.source(), read(result.case_identity())))
        reject(StaleGeneration);
    // The known solve samples every collocation with a single common flow query.
    const auto& sample = read(result.flow(0)).get();
    verify_known_time(clock, read(sample.stamp()), sample.requested_side(), read(sample.time()),
                      work);
}

a::PreparedTopologyOwner topology(const DiscreteCirculation& result) {
    return result.source();
}

a::PreparedTopologyOwner topology(const DiscreteKnownCirculation& result) {
    return read(result.source());
}

const numerics::linear::Solution<double>& retained(const DiscreteCirculation& result) {
    return result.solution();
}

const numerics::linear::Solution<double>& retained(const DiscreteKnownCirculation& result) {
    return read(result.solution()).get();
}

a::ScalarWords coefficient(const numerics::PrecisionBuffer<double>& words, std::size_t i) {
    if (const auto* binary = std::get_if<numerics::Binary64<double>>(&words.storage()))
        return a::SingleWord{binary->values.values()[i]};
    if (const auto* paired = std::get_if<numerics::TwoWord<double>>(&words.storage()))
        return a::DoubleWord{paired->hi.values()[i], paired->lo.values()[i]};
    reject(PrecisionUnsupported);
}

m::Interval lift(a::ScalarWords value, m::Work& work) {
    work.step();
    if (const auto* binary = std::get_if<a::SingleWord>(&value))
        return a::decode_p1_word(binary->value);
    const auto& paired = std::get<a::DoubleWord>(value);
    return m::add(a::decode_p1_word(paired.high), a::decode_p1_word(paired.low), work);
}
m::Interval difference(const m::Interval& current, const a::ScalarWords& last,
                       const EarlierCirculation& older, const m::Interval& twice_step,
                       m::Work& work) {
    // Difference form cancels equal imported values before multiplication.
    const auto previous = lift(last, work);
    const auto first = m::subtract(current, previous, work);
    const auto* startup = std::get_if<InitialCirculationRate>(&older);
    const auto second =
        startup ? m::multiply(m::scale(twice_step, -1), lift(startup->value, work), work)
                : m::subtract(previous, lift(std::get<a::ScalarWords>(older), work), work);
    return m::divide(m::subtract(m::multiply(m::integer(3), first, work), second, work), twice_step,
                     work);
}

bool same_older(const EarlierCirculation& x, const EarlierCirculation& y) {
    if (x.index() != y.index())
        return false;
    if (const auto* a0 = std::get_if<InitialCirculationRate>(&x))
        return a::same_retained_scalar(a0->value, std::get<InitialCirculationRate>(y).value);
    return a::same_retained_scalar(std::get<a::ScalarWords>(x), std::get<a::ScalarWords>(y));
}

bool same_enclosure(const a::ScaledEnclosure& a0, const a::ScaledEnclosure& b) {
    return a::same_retained_scalar(a0.center(), b.center()) && a0.exponent() == b.exponent() &&
           std::bit_cast<std::uint64_t>(a0.radius()) == std::bit_cast<std::uint64_t>(b.radius());
}
} // namespace

struct FixedBdf2Circulation::Data {
    struct Row {
        a::PhysicalFaceId face{0};
        a::ScalarWords previous{a::SingleWord{0}};
        EarlierCirculation older{a::ScalarWords{a::SingleWord{0}}};
    };

    struct FreeWakeDestination {
        io::SchemaIdentity source;
        CaseFlowClockQuery address;
        io::detail::SiRationalWords time, step;
        std::array<std::byte, 32> geometry;
    };

    using Destination =
        std::variant<CaseClockedFlowSample, CaseClockedKnownFlowSample, FreeWakeDestination>;
    std::optional<Destination> destination;
    std::optional<core::AcceptedStateId> parent;
    std::optional<a::PreparedTopologyOwner> source;
    std::array<std::optional<core::NumericalGeneration>, 2> history{};
    core::PlannedBuffer<Row> rows;
    m::Interval twice_step{};

    template <class Solve>
    void retain(const Solve& previous_solution, const Solve& older_solution,
                core::ResourcePlan& memory, m::Work& work) {
        const auto& last = retained(previous_solution).values();
        const auto& before = retained(older_solution).values();
        const auto size = last.shape();
        if (size.rows != before.shape().rows || before.shape().columns != 1 || size.rows <= 0 ||
            size.columns != 1 || last.generation() == before.generation())
            reject(StaleGeneration);
        rows = read(memory.allocate<Row>(size.rows, operation));
        for (std::size_t i = 0; i < rows.size(); ++i) {
            work.step();
            const auto face = read(previous_solution.row(i)).face;
            if (face != read(older_solution.row(i)).face)
                reject(StaleGeneration);
            rows.values()[i] = {face, coefficient(last, i), coefficient(before, i)};
        }
        work.step();
        history = {last.generation(), before.generation()};
    }
};

FixedBdf2Circulation::FixedBdf2Circulation(core::PlannedBuffer<Data>&& data) noexcept
    : data_(std::move(data)) {}
FixedBdf2Circulation::FixedBdf2Circulation(FixedBdf2Circulation&&) noexcept = default;
FixedBdf2Circulation& FixedBdf2Circulation::operator=(FixedBdf2Circulation&&) noexcept = default;
FixedBdf2Circulation::~FixedBdf2Circulation() = default;

core::Result<FixedBdf2Circulation> FixedBdf2Circulation::prepare(
    CaseClockedFlowSample&& destination, const CaseClockedFlowSample& previous,
    const CaseClockedFlowSample& older, const DiscreteCirculation& previous_solution,
    const DiscreteCirculation& older_solution, std::uint64_t maximum_integer_bits,
    std::uint64_t maximum_steps, core::ResourcePlan& memory, const std::stop_token& stop) noexcept {
    return prepare_history(std::move(destination), previous, older, previous_solution,
                           older_solution, std::nullopt, maximum_integer_bits, maximum_steps,
                           memory, stop);
}

core::Result<FixedBdf2Circulation> FixedBdf2Circulation::prepare(
    CaseClockedKnownFlowSample&& destination, const CaseClockedKnownFlowSample& previous,
    const CaseClockedKnownFlowSample& older, const DiscreteKnownCirculation& previous_solution,
    const DiscreteKnownCirculation& older_solution, core::AcceptedStateId parent,
    std::uint64_t maximum_integer_bits, std::uint64_t maximum_steps, core::ResourcePlan& memory,
    const std::stop_token& stop) noexcept {
    return prepare_history(std::move(destination), previous, older, previous_solution,
                           older_solution, parent, maximum_integer_bits, maximum_steps, memory,
                           stop);
}

template <class Sample, class Solve>
core::Result<FixedBdf2Circulation> FixedBdf2Circulation::prepare_history(
    Sample&& destination, const Sample& previous, const Sample& older,
    const Solve& previous_solution, const Solve& older_solution,
    std::optional<core::AcceptedStateId> parent, std::uint64_t maximum_integer_bits,
    std::uint64_t maximum_steps, core::ResourcePlan& memory, const std::stop_token& stop) noexcept {
    return core::guard_entry(
        operation, PrecisionUnresolved, {}, [&]() -> core::Result<FixedBdf2Circulation> {
            try {
                m::Work work{0, maximum_steps, stop};
                work.step();
                const auto node = destination.address().step;
                const auto h = read(destination.step_seconds());
                if (node < 2 || previous.address().step != node - 1 ||
                    older.address().step != node - 2 || !same_case(destination, previous) ||
                    !same_case(destination, older) ||
                    !same_rational(h, read(previous.step_seconds()), work) ||
                    !same_rational(h, read(older.step_seconds()), work))
                    reject(StaleGeneration);
                (void)read(destination.time());
                verify_history(previous, previous_solution, work);
                verify_history(older, older_solution, work);
                auto source = topology(previous_solution);
                if (!source.same_owner(topology(older_solution)))
                    reject(StaleGeneration);
                const auto twice_h =
                    m::scale(case_components::rational(h, maximum_integer_bits, work), 1);
                if (m::compare(twice_h.lower, {}) <= 0)
                    reject(InvalidInput);
                auto data = read(memory.allocate<Data>(1, operation));
                auto& owner = data.values().front();
                owner.retain(previous_solution, older_solution, memory, work);
                owner.source.emplace(std::move(source));
                owner.parent = parent;
                owner.twice_step = twice_h;
                owner.destination.emplace(std::in_place_type<Sample>,
                                          std::forward<decltype(destination)>(destination));
                return FixedBdf2Circulation{std::move(data)};
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            } catch (const m::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            }
        });
}

core::Result<FixedBdf2Circulation> FixedBdf2Circulation::prescribed(
    CaseClockedFlowSample&& destination, const WakeMaterialTransition& transition,
    const DiscreteCirculationLoads& previous, const DiscreteCirculationLinearization* initial,
    std::optional<core::NumericalGeneration> older_generation, const WakeTransportLimits& limits,
    core::ResourcePlan& memory, const std::stop_token& stop) noexcept {
    return core::guard_entry(
        operation, PrecisionUnresolved, {}, [&]() -> core::Result<FixedBdf2Circulation> {
            try {
                m::Work work{0, limits.maximum_steps, stop};
                work.step();
                const auto& link = transition.binding();
                const auto& primal = previous.primal();
                const auto& last = primal.solution().values();
                const auto& history = previous.bdf2_history();
                const auto node = destination.address().step;
                if (!node || !same_address(destination.address(), link.destination) ||
                    !same_identity(destination.source(), link.source) ||
                    !link.parent_topology.same_owner(primal.source()) || last.shape().rows <= 0 ||
                    last.shape().columns != 1 || (node == 1) != (initial != nullptr) ||
                    (node > 1) != older_generation.has_value())
                    reject(StaleGeneration);
                const auto step = read(destination.step_seconds());
                if (initial) {
                    if (initial->solution().values().shape().rows != last.shape().rows ||
                        initial->solution().values().shape().columns != 1 || history.size() != 0)
                        reject(StaleGeneration);
                } else if (std::cmp_not_equal(history.size(), last.shape().rows) ||
                           !same_rational(step, read(history.step_seconds()), work))
                    reject(StaleGeneration);
                auto data = read(memory.allocate<Data>(1, operation));
                auto& owner = data.values().front();
                owner.rows = read(memory.allocate<Data::Row>(last.shape().rows, operation));
                for (std::size_t i = 0; i < owner.rows.size(); ++i) {
                    work.step();
                    const auto face = read(primal.row(i)).face;
                    const auto gamma = coefficient(last, i);
                    if (initial) {
                        owner.rows.values()[i] = {
                            face, gamma,
                            InitialCirculationRate{coefficient(initial->solution().values(), i)}};
                    } else {
                        const auto pair = read(history.row(i));
                        if (pair.face != face || !a::same_retained_scalar(pair.current, gamma))
                            reject(StaleGeneration);
                        owner.rows.values()[i] = {face, gamma, pair.previous};
                    }
                }
                owner.source = link.current_topology;
                owner.history = {last.generation(), older_generation};
                owner.twice_step =
                    m::scale(case_components::rational(step, limits.maximum_integer_bits, work), 1);
                if (m::compare(owner.twice_step.lower, {}) <= 0)
                    reject(InvalidInput);
                owner.destination.emplace(std::in_place_type<CaseClockedFlowSample>,
                                          std::move(destination));
                return FixedBdf2Circulation{std::move(data)};
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            } catch (const m::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            }
        });
}

core::Result<FixedBdf2Circulation> FixedBdf2Circulation::prepare_free_wake(
    const WakeTransportClock& clock, const WakeMaterialTransition& previous_transition,
    const WakeMaterialTransition& current_transition,
    const DiscreteKnownCirculation& previous_solution,
    const DiscreteKnownCirculation& older_solution, core::AcceptedStateId parent,
    const WakeTransportLimits& limits, core::ResourcePlan& memory,
    const std::stop_token& stop) noexcept {
    return core::guard_entry(
        operation, PrecisionUnresolved, {}, [&]() -> core::Result<FixedBdf2Circulation> {
            try {
                m::Work work{0, limits.maximum_steps, stop};
                work.step();
                const auto& current = current_transition.binding();
                const auto& previous = previous_transition.binding();
                auto previous_node = clock.destination;
                if (previous_node.step < 2 || !same_address(current.destination, previous_node) ||
                    !same_identity(current.source, clock.clock.source) ||
                    !same_identity(previous.source, current.source))
                    reject(StaleGeneration);
                --previous_node.step;
                previous_node.side = p::RequestedSide::Automatic;
                if (!same_address(previous.destination, previous_node) ||
                    !previous.current_topology.same_owner(current.parent_topology) ||
                    previous.current_geometry != current.parent_geometry ||
                    !current.parent_topology.same_owner(topology(previous_solution)) ||
                    !previous.parent_topology.same_owner(topology(older_solution)) ||
                    current.parent_geometry != read(previous_solution.geometry_identity()) ||
                    previous.parent_geometry != read(older_solution.geometry_identity()))
                    reject(StaleGeneration);
                const auto same_reference = [&](const auto& from, const auto& to) {
                    work.used += read(
                        from.check_same_bound_reference(to, work.limit - work.used, work.stop));
                };
                same_reference(previous.parent_topology, previous.current_topology);
                same_reference(current.parent_topology, current.current_topology);

                const auto clock_time = [&](CaseFlowClockQuery address) {
                    const auto instant = read(evaluate_case_reference_clock(
                        clock.clock, clock.current, address, limits.clock, memory, stop));
                    return read(io::detail::copy_rational_words(instant.seconds, memory, stop));
                };
                auto older_node = previous_node;
                --older_node.step;
                older_node.side =
                    older_node.step == 0 ? p::RequestedSide::Right : p::RequestedSide::Automatic;
                const auto verify = [&](const auto& solution, CaseFlowClockQuery address) {
                    const auto time = clock_time(address);
                    const auto& jet = read(solution.flow(0)).get();
                    if (!same_identity(current.source, read(solution.case_identity())) ||
                        read(jet.stamp()) != address.stamp ||
                        jet.requested_side() != address.side ||
                        !same_rational(read(jet.time()), rational_view(time), work))
                        reject(StaleGeneration);
                };
                verify(previous_solution, previous_node);
                verify(older_solution, older_node);
                auto time = clock_time(clock.destination);
                const auto& interval =
                    clock.clock.intervals
                        .values()[static_cast<std::size_t>(clock.destination.interval)];
                auto step = read(io::detail::copy_rational_words(interval.step, memory, stop));
                const auto twice_step =
                    m::scale(case_components::rational(rational_view(step),
                                                       limits.maximum_integer_bits, work),
                             1);
                if (m::compare(twice_step.lower, {}) <= 0)
                    reject(InvalidInput);

                auto data = read(memory.allocate<Data>(1, operation));
                auto& owner = data.values().front();
                owner.retain(previous_solution, older_solution, memory, work);
                owner.source = current.current_topology;
                owner.parent = parent;
                owner.twice_step = twice_step;
                owner.destination.emplace(std::in_place_type<Data::FreeWakeDestination>,
                                          current.source, clock.destination, std::move(time),
                                          std::move(step), current.current_geometry);
                return FixedBdf2Circulation{std::move(data)};
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            } catch (const m::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            }
        });
}

core::Result<FixedBdf2Circulation> FixedBdf2Circulation::prepare_bare_start(
    const WakeTransportClock& clock, const WakeMaterialTransition& transition,
    const CasePgBareJ1State& state, const WakeTransportLimits& limits, core::ResourcePlan& memory,
    const std::stop_token& stop) noexcept {
    return core::guard_entry(
        operation, PrecisionUnresolved, {}, [&]() -> core::Result<FixedBdf2Circulation> {
            try {
                m::Work work{0, limits.maximum_steps, stop};
                work.step();
                const auto& start = state.initial();
                const auto& destination = transition.binding();
                auto initial_address = clock.destination;
                initial_address.step = 0;
                initial_address.side = p::RequestedSide::Right;
                if (clock.destination.step != 1 || !same_address(start.clock(), initial_address) ||
                    !same_address(destination.destination, clock.destination) ||
                    !same_identity(destination.source, clock.clock.source) ||
                    !same_identity(destination.source, start.case_identity()) ||
                    !destination.parent_topology.same_owner(start.topology()) ||
                    destination.parent_geometry != start.origin().geometry ||
                    transition.retired_count() != 0)
                    reject(StaleGeneration);
                work.used += read(destination.parent_topology.check_same_bound_reference(
                    destination.current_topology, work.limit - work.used, work.stop));
                for (std::size_t i = 0; i < transition.size(); ++i) {
                    work.step();
                    if (read(transition.row(i)).parent)
                        reject(StaleGeneration);
                }

                const auto instant = read(evaluate_case_reference_clock(
                    clock.clock, clock.current, clock.destination, limits.clock, memory, stop));
                auto time = read(io::detail::copy_rational_words(instant.seconds, memory, stop));
                const auto& interval =
                    clock.clock.intervals
                        .values()[static_cast<std::size_t>(clock.destination.interval)];
                auto step = read(io::detail::copy_rational_words(interval.step, memory, stop));
                const auto twice_step =
                    m::scale(case_components::rational(rational_view(step),
                                                       limits.maximum_integer_bits, work),
                             1);
                if (m::compare(twice_step.lower, {}) <= 0)
                    reject(InvalidInput);

                const auto rates = start.circulation();
                const auto& derivative = state.derivatives();
                if (rates.empty() || rates.size() != derivative.layout.circulation)
                    reject(StaleGeneration);
                auto data = read(memory.allocate<Data>(1, operation));
                auto& owner = data.values().front();
                owner.rows = read(
                    memory.allocate<Data::Row>(static_cast<core::Index>(rates.size()), operation));
                const auto& words = derivative.solved.values();
                for (std::size_t i = 0; i < rates.size(); ++i) {
                    work.step();
                    owner.rows.values()[i] = {rates[i].face, rates[i].words,
                                              InitialCirculationRate{coefficient(
                                                  words, derivative.layout.acceleration + i)}};
                }
                owner.source = destination.current_topology;
                owner.parent = start.start_id();
                owner.history[0] = start.circulation_generation();
                owner.twice_step = twice_step;
                owner.destination.emplace(std::in_place_type<Data::FreeWakeDestination>,
                                          destination.source, clock.destination, std::move(time),
                                          std::move(step), destination.current_geometry);
                work.step();
                return FixedBdf2Circulation{std::move(data)};
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            } catch (const m::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            }
        });
}

const FixedBdf2Circulation::Data&
FixedBdf2Circulation::validate_source(const a::PreparedTopologyOwner& current,
                                      core::NumericalGeneration generation, std::size_t size,
                                      m::Work& work) const {
    work.step();
    const auto storage = data_.values();
    if (storage.empty())
        reject(InvalidInput);
    const auto& owner = storage.front();
    if (!owner.source)
        reject(InvalidInput);
    if (!current.same_owner(*owner.source) || owner.rows.size() != size ||
        generation == owner.history[0] || generation == owner.history[1])
        reject(StaleGeneration);
    return owner;
}

void FixedBdf2Circulation::bind(const a::PreparedTopologyOwner& current,
                                const ProjectedCaseUniformFlow& flow,
                                core::NumericalGeneration generation, std::size_t size,
                                m::Work& work) const {
    const auto& owner = validate_source(current, generation, size, work);
    const auto& destination = owner.destination;
    if (!destination)
        reject(InvalidInput);
    const auto* clock = std::get_if<CaseClockedFlowSample>(&*destination);
    if (clock == nullptr)
        reject(StaleGeneration);
    verify_ambient(*clock, flow, work);
}

void FixedBdf2Circulation::bind(const a::PreparedTopologyOwner& current,
                                const std::array<std::byte, 32>& geometry,
                                const DiscreteKnownFlowInput& flow, core::AcceptedStateId parent,
                                core::NumericalGeneration generation, std::size_t size,
                                m::Work& work) const {
    const auto& owner = validate_source(current, generation, size, work);
    const auto& destination = owner.destination;
    if (!destination)
        reject(InvalidInput);
    if (owner.parent != parent)
        reject(StaleGeneration);
    const auto same_flow_case = [&](const io::SchemaIdentity& source) {
        return same_identity(source, read(flow.source.case_identity())) &&
               same_identity(source, read(flow.current.case_identity()));
    };
    if (const auto* clock = std::get_if<CaseClockedKnownFlowSample>(&*destination)) {
        if (!same_flow_case(clock->source()))
            reject(StaleGeneration);
        verify_known_time(*clock, flow.time.stamp, flow.time.side, flow.time.time, work);
        return;
    }
    const auto* clock = std::get_if<Data::FreeWakeDestination>(&*destination);
    if (clock == nullptr || clock->geometry != geometry || !same_flow_case(clock->source) ||
        clock->address.stamp != flow.time.stamp || clock->address.side != flow.time.side ||
        !same_rational(rational_view(clock->time), flow.time.time, work))
        reject(StaleGeneration);
}

m::Interval FixedBdf2Circulation::value(std::size_t i, a::PhysicalFaceId face,
                                        const m::Interval& current, m::Work& work) const {
    work.step();
    const auto records = data_.values();
    const auto& owner = records.front();
    const auto rows = owner.rows.values();
    const auto& history = rows[i];
    if (history.face != face)
        reject(StaleGeneration);
    return difference(current, history.previous, history.older, owner.twice_step, work);
}

RetainedBdf2History
FixedBdf2Circulation::retain_rates(const numerics::PrecisionBuffer<double>& values,
                                   std::span<const m::Interval> rates, core::Precision precision,
                                   a::LocalRootScratch& rounding, core::ResourcePlan& memory,
                                   m::Work& work) const {
    const auto& data = data_.values().front();
    const auto rows = data.rows.values();
    if (rows.size() != rates.size() || std::cmp_not_equal(values.shape().rows, rows.size()) ||
        values.shape().columns != 1)
        reject(InvalidInput);
    if (!data.destination)
        reject(InvalidInput);
    const auto step = std::visit(
        [](const auto& sample) -> p::RationalView {
            if constexpr (std::is_same_v<std::remove_cvref_t<decltype(sample)>,
                                         Data::FreeWakeDestination>)
                return rational_view(sample.step);
            else
                return read(sample.step_seconds());
        },
        *data.destination);
    const auto copy = [&](std::span<const std::uint32_t> source) {
        if (!std::in_range<core::Index>(source.size()))
            reject(ResourceExceeded);
        auto result = read(
            memory.allocate<std::uint32_t>(static_cast<core::Index>(source.size()), operation));
        for (std::size_t i = 0; i < source.size(); ++i) {
            work.step();
            result.values()[i] = source[i];
        }
        return result;
    };
    RetainedBdf2History result;
    result.numerator_ = copy(step.numerator);
    result.denominator_ = copy(step.denominator);
    result.rows_ =
        read(memory.allocate<std::optional<RetainedBdf2Rate>>(values.shape().rows, operation));
    for (std::size_t i = 0; i < rows.size(); ++i) {
        work.step();
        result.rows_.values()[i].emplace(
            RetainedBdf2Rate{rows[i].face, a::enclose_p1_value(rates[i], precision, rounding),
                             coefficient(values, i), rows[i].previous, rows[i].older});
    }
    return result;
}

core::Result<p::RationalView> RetainedBdf2History::step_seconds() const& noexcept {
    if (!size() || !numerator_.size() || !denominator_.size())
        return std::unexpected(core::Failure{InvalidInput, operation});
    return p::RationalView{1, numerator_.values(), denominator_.values()};
}

core::Result<std::uint64_t>
RetainedBdf2History::verify(p::RationalView step, std::span<const RetainedBdf2Rate> samples,
                            std::uint64_t maximum_integer_bits, std::uint64_t maximum_steps,
                            const std::stop_token& stop) const noexcept {
    return core::guard_entry(
        operation, PrecisionUnresolved, {}, [&]() -> core::Result<std::uint64_t> {
            try {
                m::Work work{0, maximum_steps, stop};
                work.step();
                if (samples.size() != size() || samples.empty())
                    reject(InvalidInput);
                if (!same_rational(step, read(step_seconds()), work))
                    reject(StaleGeneration);
                const auto twice_step =
                    m::scale(case_components::rational(step, maximum_integer_bits, work), 1);
                a::LocalRootScratch rounding;
                for (std::size_t i = 0; i < samples.size(); ++i) {
                    work.step();
                    const auto saved = read(row(i));
                    const auto& x = samples[i];
                    if (x.face != saved.face ||
                        !a::same_retained_scalar(x.current, saved.current) ||
                        !a::same_retained_scalar(x.previous, saved.previous) ||
                        !same_older(x.older, saved.older) || !same_enclosure(x.rate, saved.rate))
                        reject(StaleGeneration);
                    const auto value =
                        difference(lift(x.current, work), x.previous, x.older, twice_step, work);
                    const auto precision =
                        std::holds_alternative<a::SingleWord>(saved.rate.center())
                            ? core::Precision::Binary64
                            : core::Precision::TwoWord;
                    if (!same_enclosure(a::enclose_p1_value(value, precision, rounding),
                                        saved.rate))
                        reject(PrecisionUnresolved);
                }
                work.step();
                return work.used;
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            } catch (const m::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            }
        });
}

m::Interval FixedBdf2Circulation::full_action(std::size_t i, const m::Interval& current,
                                              const Bdf2HistoryDirection& seed,
                                              m::Work& work) const {
    work.step();
    const auto& data = data_.values().front();
    const auto& row = data.rows.values()[i];
    if (row.face != seed.face || row.older.index() != seed.older.index())
        reject(StaleGeneration);
    const auto check = [](const a::ScalarWords& value) {
        if (const auto* one = std::get_if<a::SingleWord>(&value)) {
            if (!std::isfinite(one->value))
                reject(Nonfinite);
        } else {
            const auto& two = std::get<a::DoubleWord>(value);
            if (!std::isfinite(two.high) || !std::isfinite(two.low))
                reject(Nonfinite);
        }
    };
    check(seed.previous);
    const auto* initial = std::get_if<InitialCirculationRate>(&seed.older);
    check(initial ? initial->value : std::get<a::ScalarWords>(seed.older));
    return difference(current, seed.previous, seed.older, data.twice_step, work);
}

Bdf2HistoryCovector FixedBdf2Circulation::history_pullback(std::size_t i, const m::Interval& seed,
                                                           core::Precision precision,
                                                           a::LocalRootScratch& rounding,
                                                           m::Work& work) const {
    work.step();
    const auto& data = data_.values().front();
    const auto& row = data.rows.values()[i];
    const auto enclose = [&](const m::Interval& value) {
        return a::enclose_p1_value(value, precision, rounding);
    };
    // For a Taylor start the derivative is 3(Γ1-Γ0)/(2h) - Γdot0/2.
    const auto scale = m::divide(seed, data.twice_step, work);
    if (std::holds_alternative<InitialCirculationRate>(row.older))
        return {row.face, enclose(m::multiply(m::integer(-3), scale, work)),
                InitialRateCovector{enclose(m::scale(m::subtract(m::integer(0), seed, work), -1))}};
    return {row.face, enclose(m::multiply(m::integer(-4), scale, work)), enclose(scale)};
}

m::Interval FixedBdf2Circulation::current_action(const m::Interval& seed, m::Work& work) const {
    return m::divide(m::multiply(m::integer(3), seed, work), data_.values().front().twice_step,
                     work);
}

} // namespace uvlas::coupling::detail
