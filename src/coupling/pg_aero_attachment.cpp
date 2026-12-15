#include "pg_aero_attachment.hpp"

#include "aero/local_geometry_bounds_private.hpp"
#include "aero/p1_interval_private.hpp"
#include "aero/p1_shared_kernel.hpp"
#include "case_aero_attachment_stages.hpp"
#include "case_material_surface_model.hpp"
#include "fixed_wake_transport.hpp"
#include "io/si_case_detail.hpp"
#include "material_wake_birth_private.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory_resource>

namespace uvlas::coupling::detail {
namespace a = aero::detail;
namespace s = structure;
namespace p = a::p1;
namespace prescribed = aero_attachment_detail;

namespace {
using enum core::FailureCode;
constexpr auto operation = core::Operation::EvaluateAero;
constexpr std::size_t axes = 3;

[[noreturn]] void reject(core::FailureCode code) {
    throw p::ArithmeticFailure{code};
}
template <class Result>
auto take(Result result) {
    if (!result) {
        const auto& error = result.error();
        if constexpr (std::is_same_v<typename Result::error_type, core::Failure>)
            throw error;
        else if constexpr (std::is_same_v<typename Result::error_type, a::GlobalGeometryFailure>)
            throw error.origin.cause;
        else
            throw error.cause;
    }
    if constexpr (!std::is_void_v<typename Result::value_type>)
        return std::move(*result);
}

template <class F>
auto guarded(F action) noexcept {
    using Result = core::Result<decltype(action())>;
    return core::guard_entry(operation, InvalidInput, {}, [&]() -> Result {
        try {
            return action();
        } catch (const core::Failure& failure) {
            return std::unexpected(failure);
        } catch (const p::ArithmeticFailure& failure) {
            return std::unexpected(core::Failure{failure.code, operation});
        }
    });
}

std::uint64_t remaining(const p::Work& work) noexcept {
    return work.limit - work.used;
}
void account(p::Work& work, std::uint64_t steps) {
    if (steps > remaining(work))
        reject(ResourceExceeded);
    work.used += steps;
}
core::Index components(std::size_t count) {
    if (count > static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max()) / axes)
        reject(ResourceExceeded);
    return static_cast<core::Index>(count * axes);
}
template <class T>
core::PlannedBuffer<T> allocate(core::ResourcePlan& plan, std::size_t count) {
    if (count > static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max()))
        reject(ResourceExceeded);
    return take(plan.allocate<T>(static_cast<core::Index>(count), operation));
}
std::size_t vertex_row(std::span<const std::optional<a::PointId>> ids, a::PointId owner,
                       p::Work& work) {
    const auto it = std::ranges::lower_bound(ids, std::optional{owner}, [&](auto l, auto r) {
        work.step();
        return l < r;
    });
    return it == ids.end() || *it != owner ? ids.size()
                                           : static_cast<std::size_t>(it - ids.begin());
}

a::ScalarWords component(s::PgCartesianWords words, std::size_t i) {
    if (words.representation == core::Precision::Binary64)
        return a::SingleWord{words.high[i]};
    return a::DoubleWord{words.high[i], words.low[i]};
}
NonpenetrationVector vector(s::PgCartesianWords words, std::size_t row) {
    const auto i = row * axes;
    return {component(words, i), component(words, i + 1), component(words, i + 2)};
}
a::FreePoint point(s::PgCartesianWords words, std::size_t row) {
    const auto i = row * axes;
    const std::array<double, axes> high{words.high[i], words.high[i + 1], words.high[i + 2]};
    if (words.representation == core::Precision::Binary64)
        return a::FreePoint{a::FreeSingle{high}};
    return a::FreePoint{a::FreeDouble{high, {words.low[i], words.low[i + 1], words.low[i + 2]}}};
}

p::Interval exact_word(a::ScalarWords value, p::Work& work) {
    const auto decode = [](double input) {
        if (!std::isfinite(input))
            reject(Nonfinite);
        return a::decode_p1_word(input);
    };
    if (const auto* single = std::get_if<a::SingleWord>(&value))
        return decode(single->value);
    const auto& pair = std::get<a::DoubleWord>(value);
    return p::add(decode(pair.high), decode(pair.low), work);
}
double unscale(double word, int exponent) {
    if (word == 0)
        return word;
    if (exponent < -2200 || exponent > 2200)
        reject(PrecisionUnresolved);
    const auto physical = std::scalbn(word, exponent);
    if (!std::isfinite(physical) || std::scalbn(physical, -exponent) != word)
        reject(PrecisionUnresolved);
    return physical;
}
a::ScalarWords midpoint_component(const p::Interval& first, const p::Interval& second,
                                  core::Precision format, double maximum_error, p::Work& work) {
    a::LocalRootScratch scratch;
    const auto average = p::scale(p::add(first, second, work), -1);
    const auto projected = a::enclose_p1_value(average, format, scratch);
    const auto radius = p::scale(a::decode_p1_word(projected.radius()), projected.exponent());
    if (p::compare(radius.upper, a::decode_p1_word(maximum_error).lower) > 0)
        reject(PrecisionUnresolved);
    const auto center = projected.center();
    if (const auto* single = std::get_if<a::SingleWord>(&center))
        return a::SingleWord{unscale(single->value, projected.exponent())};
    const auto& pair = std::get<a::DoubleWord>(center);
    return a::DoubleWord{unscale(pair.high, projected.exponent()),
                         unscale(pair.low, projected.exponent())};
}

p::Interval enclose(const p::Interval& value, const p::Interval& radius, p::Work& work) {
    return {p::subtract(value, radius, work).lower, p::add(value, radius, work).upper};
}

p::Interval physical_enclosure(const a::ScaledEnclosure& value, p::Work& work) {
    return p::scale(
        enclose(exact_word(value.center(), work), a::decode_p1_word(value.radius()), work),
        value.exponent());
}

NonpenetrationVector midpoint(s::PgCartesianWords words, const std::array<std::size_t, 2>& rows,
                              double error, double endpoint_error, p::Work& work) {
    const auto inherited = a::decode_p1_word(endpoint_error);
    const auto axis = [&](std::size_t k) {
        const auto sample = [&](std::size_t row) {
            return enclose(exact_word(component(words, row * axes + k), work), inherited, work);
        };
        const auto first = sample(rows[0]);
        const auto second = sample(rows[1]);
        return midpoint_component(first, second, words.representation, error, work);
    };
    return {axis(0), axis(1), axis(2)};
}

struct MixedMotion {
    const io::SiCase& source;
    std::span<const PgPrescribedAeroStage> inputs;
    CaseMotionTimeQuery time;
    a::pchip::CurveWorkspace& curves;
    const CaseMixedAeroAssembly* assembly{};
};
struct MixedClock {
    io::detail::SiRationalWords seconds;
    a::pchip::PchipInputStamp stamp;
    a::pchip::RequestedSide side;
    std::optional<CaseFlowClockQuery> address;
    io::SchemaIdentity source;
};

io::SiQuantityKey motion_declaration(const io::SiCase& source, std::uint64_t id, std::size_t rows,
                                     p::Work& work) {
    const auto& checked = take(source.source_case()).get();
    const auto surfaces = take(checked.root()).model.record().aero_surfaces;
    for (std::size_t i = 0; i < surfaces.size(); ++i) {
        work.step();
        const auto surface = take(surfaces.at(static_cast<core::Index>(i))).record();
        if (surface.id.unsigned_value() != id)
            continue;
        const auto value = surface.attachment.record();
        const auto* prescribed = std::get_if<io::schema::AeroAttachmentPrescribed>(&value);
        if (prescribed == nullptr || surface.chord.size() < 2 || surface.span.size() < 2)
            reject(InvalidInput);
        const auto span = surface.span.size() - 1;
        if (rows % span != 0 || rows / span != surface.chord.size() - 1)
            reject(InvalidInput);
        return take(source.quantity(take(prescribed->motion.record().origin.record().origin.at(0))))
            .key;
    }
    reject(InvalidInput);
}

struct PrescribedPoint {
    a::PointId owner{0};
    std::size_t motion{}, column{};
};
struct SampledPrescribed {
    std::optional<prescribed::Sample> data;
    std::uint64_t used_steps{};
};

template <class F>
auto spend(const PgPrescribedAeroStage& input, SampledPrescribed& sample, p::Work& work, F action) {
    p::Work local{0, std::min(input.limits.work - sample.used_steps, remaining(work)), work.stop};
    auto result = take(action(local));
    account(work, local.used);
    sample.used_steps += local.used;
    return result;
}

p::Interval motion_enclosure(const SampledPrescribed& sample, std::size_t column, std::size_t axis,
                             a::pchip::JetOrder order, p::Work& work) {
    if (!sample.data)
        reject(InvalidInput);
    const auto result = take(sample.data->motion.point(column, axis, order));
    const auto nominal = exact_word(prescribed::centre(result), work);
    const auto radius = std::visit(
        [](const auto& value) {
            return p::scale(a::decode_p1_word(value.radius), p::exponent(value.exponent2));
        },
        result);
    return enclose(nominal, radius, work);
}
p::Interval velocity_enclosure(const SampledPrescribed& sample, std::size_t column,
                               std::size_t axis, p::Work& work) {
    return motion_enclosure(sample, column, axis, a::pchip::JetOrder::First, work);
}
} // namespace

struct PgAeroMap::Data {
    struct Row {
        a::FacetId facet{0};
        a::QueryId query{0};
        bool reverse_orientation = false;
    };
    s::PgProjectedReferenceBatch position;
    std::variant<s::PgBoundaryTangentReference, s::PgMaterialTangentReference> tangents;
    core::PlannedBuffer<std::optional<a::PointId>> vertices;
    core::PlannedBuffer<Row> rows;
};

PgAeroMap::PgAeroMap(std::shared_ptr<const Data> data) noexcept : data_(std::move(data)) {}

void PgAeroMap::bind_case_surface(io::SchemaIdentity source, std::uint64_t surface,
                                  const a::PreparedTopologyOwner& topology) noexcept {
    case_surface_.emplace(source, surface, topology);
}

s::PgPreparedPatchIdentity PgAeroMap::source() const noexcept {
    return data_ == nullptr ? s::PgPreparedPatchIdentity{} : data_->position.source();
}

template <class Position, class Tangents>
core::Result<PgAeroMap> PgAeroMap::prepare_impl(
    std::span<const a::PointId> vertices, std::span<const PgAeroCollocation> rows,
    std::size_t material_count, const s::PgReferenceLimits& limits, core::ResourcePlan& plan,
    const Position& prepare_position, const Tangents& prepare_tangents) noexcept {
    return guarded([&] {
        if (limits.cancellation.stop_requested())
            reject(Cancelled);
        if (vertices.empty() || rows.empty() || vertices.size() > material_count ||
            rows.size() != material_count - vertices.size())
            reject(InvalidInput);
        if (material_count > limits.maximum_partition_visits)
            reject(ResourceExceeded);
        auto ids = allocate<std::optional<a::PointId>>(plan, vertices.size());
        auto rules = allocate<Data::Row>(plan, rows.size());
        for (std::size_t i = 0; i < vertices.size(); ++i) {
            if (limits.cancellation.stop_requested())
                reject(Cancelled);
            if (i != 0 && vertices[i - 1] >= vertices[i])
                reject(InvalidInput);
            ids.values()[i] = vertices[i];
        }
        for (std::size_t i = 0; i < rows.size(); ++i) {
            if (limits.cancellation.stop_requested())
                reject(Cancelled);
            const auto& row = rows[i];
            rules.values()[i] = {row.facet, row.query, row.reverse_orientation};
        }
        auto budget = limits;
        budget.maximum_partition_visits -= material_count;
        auto position = take(prepare_position(budget));
        budget.maximum_partition_visits -= position.call_info().partition_visits;
        budget.maximum_scalar_operations -= position.call_info().scalar_operations;
        auto tangents = take(prepare_tangents(budget));
        return PgAeroMap{std::make_shared<const Data>(
            Data{std::move(position), std::move(tangents), std::move(ids), std::move(rules)})};
    });
}
core::Result<PgAeroMap> PgAeroMap::prepare(const s::PgPreparedPatch& patch,
                                           std::span<const a::PointId> vertices,
                                           std::span<const PgAeroCollocation> rows,
                                           std::span<const s::PgBoundaryPositionPoint> material,
                                           const s::PgPreparedReferenceProjection& projection,
                                           double tangent_error, const s::PgReferenceLimits& limits,
                                           core::ResourcePlan& plan) noexcept {
    return prepare_impl(
        vertices, rows, material.size(), limits, plan,
        [&](const s::PgReferenceLimits& budget) {
            return patch.project_boundary_reference(material, projection, budget, plan);
        },
        [&](const s::PgReferenceLimits& budget) {
            return s::PgBoundaryTangentReference::prepare(
                patch.conditioning(), material.subspan(vertices.size()),
                {projection.representation, tangent_error}, budget, plan);
        });
}

core::Result<PgAeroMap> PgAeroMap::prepare_material(
    const s::PgPreparedPatch& patch, std::span<const a::PointId> vertices,
    std::span<const PgAeroCollocation> rows, std::span<const s::PgReferencePoint> material,
    std::span<const s::PgMaterialDirections> directions,
    const s::PgPreparedReferenceProjection& projection, double tangent_error,
    const s::PgReferenceLimits& limits, core::ResourcePlan& plan) noexcept {
    return prepare_impl(
        vertices, rows, material.size(), limits, plan,
        [&](const s::PgReferenceLimits& budget) {
            return patch.project_reference(material, projection, budget, plan);
        },
        [&](const s::PgReferenceLimits& budget) {
            return s::PgMaterialTangentReference::prepare(
                patch, material.subspan(vertices.size()), directions,
                {projection.representation, tangent_error}, budget, plan);
        });
}

namespace {
struct MotionFields {
    s::PgVolumePositionResult positions, velocities, tangents;
};

void project_tangents(const auto& map, const s::PgPreparedPatchIdentity& patch,
                      s::PgCartesianWords coefficients, s::PgVolumePositionLimits budget,
                      s::PgVolumePositionResult& result, core::Workspace& scratch, p::Work& work,
                      const std::stop_token& stop) {
    if (budget.cancellation.stop_requested())
        reject(Cancelled);
    budget.maximum_steps = std::min(budget.maximum_steps, remaining(work));
    budget.cancellation = stop;
    std::visit(
        [&](const auto& map_tangents) {
            constexpr auto direction = s::PgVolumePositionDirection::ToPoints;
            using Owner = std::decay_t<decltype(map_tangents)>;
            if constexpr (std::is_same_v<Owner, s::PgBoundaryTangentReference>)
                take(s::apply_pg_boundary_tangents(map_tangents, direction, coefficients, budget,
                                                   scratch, result));
            else
                take(s::apply_pg_material_tangents(map_tangents, patch, direction, coefficients,
                                                   budget, scratch, result));
        },
        map.tangents);
    account(work, result.used_steps());
}

MotionFields project_motion(const auto& map, const PgAeroState& state, const PgAeroLimits& limits,
                            core::Workspace& scratch, core::ResourcePlan& memory, p::Work& work,
                            const std::stop_token& stop) {
    if (map.rows.size() > static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max()) / 6)
        reject(ResourceExceeded);
    const auto format = map.position.projection().representation;
    const auto size = components(map.position.points().size());
    const auto tangent_size = components(map.rows.size()) * 2;
    auto positions = take(s::PgVolumePositionResult::allocate(size, format, memory));
    auto velocities = take(s::PgVolumePositionResult::allocate(size, format, memory));
    auto tangents = take(s::PgVolumePositionResult::allocate(tangent_size, format, memory));
    const auto apply = [&](s::PgCartesianWords coefficients, s::PgVolumePositionResult& result,
                           s::PgVolumePositionLimits budget) {
        work.step();
        budget.maximum_steps = std::min(budget.maximum_steps, remaining(work));
        if (budget.cancellation.stop_requested())
            reject(Cancelled);
        budget.cancellation = stop;
        take(s::apply_pg_prepared_reference_position(map.position, state.patch,
                                                     s::PgVolumePositionDirection::ToPoints,
                                                     coefficients, budget, scratch, result));
        account(work, result.used_steps());
    };
    apply(state.position, positions, limits.position);
    apply(state.velocity, velocities, limits.velocity);
    project_tangents(map, state.patch, state.position, limits.tangents, tangents, scratch, work,
                     stop);
    return {std::move(positions), std::move(velocities), std::move(tangents)};
}

ExplicitCollocationTangents projected_frame(s::PgCartesianWords derivatives, std::size_t i,
                                            bool reverse) {
    ExplicitCollocationTangents frame{vector(derivatives, 2 * i), vector(derivatives, 2 * i + 1)};
    if (reverse)
        std::swap(frame[0], frame[1]);
    return frame;
}
} // namespace

struct PgAeroTrialRow {
    a::FacetId facet;
    a::ResolvedQuery query;
    std::variant<ExplicitCollocationTangents, RoundedFacetTangents> tangents;
    NonpenetrationVector velocity;
    a::ScalarWords circulation{a::SingleWord{0}}, direction{a::SingleWord{0}};
};

namespace {
struct RetainedPgWords {
    core::Precision representation;
    core::PlannedBuffer<double> high, low;

    [[nodiscard]] s::PgCartesianWords view() const noexcept {
        return {representation, high.values(), low.values()};
    }
};

RetainedPgWords retain_words(s::PgCartesianWords source, core::ResourcePlan& memory,
                             p::Work& work) {
    const auto copy = [&](std::span<const double> words) {
        auto retained = allocate<double>(memory, words.size());
        for (std::size_t i = 0; i < words.size(); ++i) {
            work.step();
            retained.values()[i] = words[i];
        }
        return retained;
    };
    return {source.representation, copy(source.high), copy(source.low)};
}

struct PgStartupWords {
    a::GeometryContext context;
    RetainedPgWords position, velocity;
};
} // namespace

struct PgAeroTrialData {
    std::shared_ptr<const PgAeroMap::Data> map;
    std::array<std::byte, 32> geometry{};
    a::P1ActionStamp stamp{};
    std::optional<a::GlobalContactState> contact;
    std::optional<MixedClock> clock;
    std::optional<PgStartupWords> startup;
    std::optional<WakeMaterialTransition> wake;
    core::PlannedBuffer<std::optional<PgAeroTrialRow>> rows;
    core::PlannedBuffer<std::optional<EdgeMidpointVelocity>> midpoints;
    core::PlannedBuffer<std::optional<CaseTrailingEdgeMotion>> trailing;
    core::PlannedBuffer<std::optional<CaseAeroVertexVelocity>> vertex_velocities;
    core::PlannedBuffer<std::optional<CaseAeroCollocationKinematics>> row_kinematics;
};

PgAeroTrial::PgAeroTrial(core::PlannedBuffer<PgAeroTrialData>&& data) noexcept
    : data_(std::move(data)) {}
PgAeroTrial::PgAeroTrial(PgAeroTrial&&) noexcept = default;
PgAeroTrial& PgAeroTrial::operator=(PgAeroTrial&&) noexcept = default;
PgAeroTrial::~PgAeroTrial() = default;

core::Result<std::reference_wrapper<const a::GlobalContactState>>
PgAeroTrial::contact() const& noexcept {
    const auto trials = data_.values();
    if (!trials.empty())
        if (const auto& candidate = trials.front().contact)
            return std::cref(*candidate);
    return std::unexpected(core::Failure{InvalidInput, operation});
}
std::size_t PgAeroTrial::collocation_count() const noexcept {
    return data_.size() == 0 ? 0 : data_.values().front().rows.size();
}
core::Result<DiscreteCollocation> PgAeroTrial::collocation(std::size_t i) const& noexcept {
    if (i < collocation_count()) {
        if (const auto& row = data_.values().front().rows.values()[i]) {
            if (const auto* frame = std::get_if<ExplicitCollocationTangents>(&row->tangents))
                return DiscreteCollocation{row->facet,    row->query,       *frame,
                                           row->velocity, row->circulation, row->direction};
            return DiscreteCollocation{std::get<RoundedFacetTangents>(row->tangents),
                                       row->facet,
                                       row->query,
                                       row->velocity,
                                       row->circulation,
                                       row->direction};
        }
    }
    return std::unexpected(core::Failure{InvalidInput, operation});
}
std::size_t PgAeroTrial::midpoint_count() const noexcept {
    return data_.size() == 0 ? 0 : data_.values().front().midpoints.size();
}
core::Result<EdgeMidpointVelocity> PgAeroTrial::midpoint(std::size_t i) const noexcept {
    if (i < midpoint_count()) {
        if (const auto& value = data_.values().front().midpoints.values()[i])
            return *value;
    }
    return std::unexpected(core::Failure{InvalidInput, operation});
}

std::size_t PgAeroTrial::trailing_edge_count() const noexcept {
    return data_.size() == 0 ? 0 : data_.values().front().trailing.size();
}
core::Result<CaseTrailingEdgeMotion> PgAeroTrial::trailing_edge(std::size_t i) const noexcept {
    if (i < trailing_edge_count()) {
        if (const auto& edge = data_.values().front().trailing.values()[i])
            return *edge;
    }
    return std::unexpected(core::Failure{InvalidInput, operation});
}

namespace {
void verify_trailing_edge_source(const PgAeroTrialData& trial, const a::GlobalContactState& held,
                                 const DiscreteNonpenetrationInput& source,
                                 const DiscreteKnownFlowInput& flow,
                                 const DiscreteKnownLoads& loads, core::ResourcePlan& memory,
                                 p::Work& work) {
    const auto topology = take(held.reference_topology());
    const auto& geometry = take(source.contact.geometry()).get();
    const auto& circulation = take(loads.circulation()).get();
    if (!trial.clock || !topology.same_owner(take(source.contact.reference_topology())) ||
        !topology.same_owner(take(circulation.source())) ||
        trial.geometry != take(geometry.identity()) || trial.stamp != source.trial_stamp ||
        trial.clock->stamp != source.flow_stamp || trial.clock->side != source.flow_side ||
        !io::detail::same_identity(trial.clock->source, take(circulation.case_identity())) ||
        !io::detail::same_identity(trial.clock->source,
                                   take(flow.source.free_wake_case_identity())) ||
        !io::detail::same_identity(trial.clock->source,
                                   take(flow.current.free_wake_case_identity())))
        reject(StaleGeneration);
    account(work, take(loads.verify_wake_endpoint(source, remaining(work), memory, work.stop)));
}
} // namespace

core::Result<CaseTrailingEdgeSlip>
PgAeroTrial::trailing_edge_slip(std::size_t index, const DiscreteNonpenetrationInput& source,
                                const DiscreteKnownFlowInput& flow, const DiscreteKnownLoads& loads,
                                const DiscreteFreeWakeLimits& limits, a::SharedP1Workspace& shared,
                                a::LocalPacketWorkspace& local, a::P1Workspace& kernel,
                                core::ResourcePlan& memory,
                                const std::stop_token& stop) const noexcept {
    return guarded([&] {
        p::Work work{0, limits.action.steps, stop};
        work.step();
        const auto motion = take(trailing_edge(index));
        verify_trailing_edge_source(data_.values().front(), take(contact()).get(), source, flow,
                                    loads, memory, work);
        auto budget = limits;
        budget.action.steps = remaining(work);
        const auto evaluated = take(evaluate_discrete_free_wake_velocity(
            source, flow, motion.points, nullptr, {}, budget, shared, local, kernel, memory, stop));
        account(work, evaluated.used_steps());
        a::LocalRootScratch rounding;
        const auto representation = limits.action.induction_accuracy.representation;
        const auto at = [&](std::size_t endpoint) {
            const auto sample = take(evaluated.row(endpoint));
            if (sample.owner != motion.points[endpoint])
                reject(StaleGeneration);
            const auto axis = [&](std::size_t k) {
                work.step();
                const auto difference =
                    p::subtract(physical_enclosure(sample.velocity[k], work),
                                physical_enclosure(motion.velocities[endpoint][k], work), work);
                return a::enclose_p1_value(difference, representation, rounding);
            };
            return std::pair{sample.velocity, DiscreteLoadVector{axis(0), axis(1), axis(2)}};
        };
        const auto [first_fluid, first_slip] = at(0);
        const auto [second_fluid, second_slip] = at(1);
        work.step();
        return CaseTrailingEdgeSlip{
            motion, {first_fluid, second_fluid}, {first_slip, second_slip}, work.used};
    });
}

core::Result<CaseTrailingEdgeSamples> PgAeroTrial::sample_trailing_edge_slip(
    std::size_t index, const DiscreteNonpenetrationInput& source,
    const DiscreteKnownFlowInput& flow, const DiscreteKnownLoads& loads,
    std::span<const a::ScalarWords> fractions, std::uint64_t maximum_samples,
    const DiscreteNonpenetrationLimits& limits, a::SharedP1Workspace& shared,
    a::LocalPacketWorkspace& local, a::P1Workspace& kernel, core::ResourcePlan& memory,
    const std::stop_token& stop) const noexcept {
    return guarded([&] {
        p::Work work{0, limits.steps, stop};
        work.step();
        if (fractions.empty())
            reject(InvalidInput);
        if (fractions.size() > maximum_samples)
            reject(ResourceExceeded);
        const auto motion = take(trailing_edge(index));
        verify_trailing_edge_source(data_.values().front(), take(contact()).get(), source, flow,
                                    loads, memory, work);
        auto budget = limits;
        budget.steps = remaining(work);
        const auto computed = take(evaluate_discrete_trailing_edge_velocity(
            source, flow, motion.transfer.edge, fractions, maximum_samples, budget, shared, local,
            kernel, memory, stop));
        account(work, computed.used_steps);

        const std::size_t canonical_start = motion.transfer.wake_sign == 1 ? 0U : 1U;
        auto rows = allocate<std::optional<CaseTrailingEdgeSample>>(memory, fractions.size());
        a::LocalRootScratch rounding;
        const auto representation = limits.induction_accuracy.representation;
        for (std::size_t i = 0; i < fractions.size(); ++i) {
            work.step();
            const auto t = exact_word(fractions[i], work);
            const auto before = p::subtract(p::integer(1), t, work);
            const auto& sample = computed.fluid.values()[i];
            if (!sample)
                reject(InvalidInput);
            const auto& fluid = *sample;
            const auto axis = [&](std::size_t k) {
                work.step();
                const auto first = physical_enclosure(motion.velocities[canonical_start][k], work);
                const auto last =
                    physical_enclosure(motion.velocities[1U - canonical_start][k], work);
                const auto boundary =
                    p::add(p::multiply(first, before, work), p::multiply(last, t, work), work);
                const auto difference =
                    p::subtract(physical_enclosure(fluid[k], work), boundary, work);
                return a::enclose_p1_value(difference, representation, rounding);
            };
            rows.values()[i].emplace(CaseTrailingEdgeSample{
                fractions[i], fluid, DiscreteLoadVector{axis(0), axis(1), axis(2)}});
        }
        work.step();
        return CaseTrailingEdgeSamples{motion, std::move(rows), work.used};
    });
}

core::Result<BareMaterialWakeBirth> PgAeroTrial::material_wake_birth(
    const DiscreteNonpenetrationInput& source, const DiscreteKnownFlowInput& flow,
    const DiscreteKnownLoads& loads, const MaterialWakeBirthLimits& limits,
    a::SharedP1Workspace& shared, a::LocalPacketWorkspace& local, a::P1Workspace& kernel,
    core::ResourcePlan& memory, const std::stop_token& stop) const noexcept {
    return guarded([&] {
        p::Work work{0, limits.maximum_steps, stop};
        work.step();
        if (source.wake_extent != DiscreteWakeExtent::InitialUnreleased || !source.wake.empty() ||
            !source.history.columns.empty())
            reject(Unsupported);
        const auto& qualified = take(contact()).get();
        const auto& trial = data_.values().front();
        verify_trailing_edge_source(trial, qualified, source, flow, loads, memory, work);
        auto budget = limits;
        budget.maximum_steps = remaining(work);
        auto result = take(
            material_birth_detail::evaluate_bare_p0(source, flow, loads, trial.trailing.values(),
                                                    budget, shared, local, kernel, memory, stop));
        account(work, result.used_steps);
        result.used_steps = work.used;
        return result;
    });
}

core::Result<BareMaterialJ1Rows> PgAeroTrial::bare_material_j1_rows(
    const io::SiCase& typed, const DiscreteNonpenetrationInput& source,
    const DiscreteKnownFlowInput& flow, const DiscreteKnownLoads& loads,
    const MaterialWakeBirthLimits& limits, a::SharedP1Workspace& shared,
    a::LocalPacketWorkspace& local, a::P1Workspace& kernel, core::ResourcePlan& memory,
    const std::stop_token& stop) const noexcept {
    return guarded([&] {
        p::Work work{0, limits.maximum_steps, stop};
        work.step();
        const auto& checked = take(typed.source_case()).get();
        const auto source_identity = take(checked.identity());
        const auto analysis = take(checked.root()).analysis.record();
        const auto* transient = std::get_if<io::schema::AnalysisTransient>(&analysis);
        if (!transient)
            reject(Unsupported);
        const auto wake = transient->wake.record();
        const auto* active = std::get_if<io::schema::WakeActive>(&wake);
        // At bare startup there is no oldest strip to retire. Both retention
        // policies have the same material birth term. Subsequent transitions
        // check the window against the Case clock and retain the retired row.
        if (!active ||
            !std::holds_alternative<io::schema::ConvectionFree>(active->convection.record()))
            reject(Unsupported);
        if (!io::detail::same_identity(source_identity, take(flow.source.case_identity())))
            reject(StaleGeneration);
        const auto fixed = take(loads.bare_known_time_derivative(*this, remaining(work), shared,
                                                                 local, kernel, memory, stop));
        account(work, fixed.used_steps);
        auto bound =
            take(loads.bare_bound_operator(remaining(work), shared, local, kernel, memory, stop));
        account(work, bound.used_steps);
        auto budget = limits;
        budget.maximum_steps = remaining(work);
        const auto birth = take(
            material_wake_birth(source, flow, loads, budget, shared, local, kernel, memory, stop));
        account(work, birth.used_steps);

        const auto same_source = [&](const io::SchemaIdentity& identity,
                                     const DiscreteLoadSource& trial) {
            return io::detail::same_identity(bound.case_identity, identity) &&
                   bound.source.context == trial.context &&
                   bound.source.geometry == trial.geometry && bound.source.stamp == trial.stamp;
        };
        const auto faces = bound.faces.values();
        const auto fixed_rows = fixed.rows.values();
        const auto birth_rows = birth.rows.values();
        if (!same_source(fixed.case_identity, fixed.source) ||
            !same_source(birth.case_identity, birth.source) || faces.size() != fixed_rows.size() ||
            faces.size() != birth_rows.size())
            reject(StaleGeneration);

        const auto startup = take(startup_state());
        const auto motion = take(kinematics());
        const auto& map = data_.values().front().map;
        if (!map || motion.rows.size() != faces.size())
            reject(StaleGeneration);
        const auto& shapes = map->position;
        if (startup.patch != shapes.source() || loads.original_count() == 0)
            reject(StaleGeneration);
        const auto columns =
            take(core::checked_byte_count(components(shapes.column_count()), 1, operation));
        const std::array dimensions{static_cast<core::Index>(faces.size()),
                                    static_cast<core::Index>(columns)};
        const auto entries = take(core::checked_extent_product(dimensions, operation));
        auto velocity =
            take(memory.allocate<std::optional<a::ScaledEnclosure>>(entries, operation));
        auto load = take(memory.allocate<std::optional<a::ScaledEnclosure>>(entries, operation));
        auto totals = allocate<std::optional<a::ScaledEnclosure>>(memory, faces.size());

        // Prepared point rows hold X0[3], measure, then N and grad(N) per column.
        constexpr std::size_t reference_stride = 4;
        const auto high = shapes.high_words();
        const auto low = shapes.low_words();
        const auto point_count = shapes.points().size();
        if (point_count == 0 || high.size() % point_count != 0 ||
            (!low.empty() && low.size() != high.size()))
            reject(StaleGeneration);
        const auto row_stride = high.size() / point_count;
        if (row_stride < reference_stride || row_stride % reference_stride != 0 ||
            row_stride / reference_stride - 1 != shapes.column_count())
            reject(StaleGeneration);
        const auto shape_error = a::decode_p1_word(shapes.projection().maximum_shape_error);
        const auto shape = [&](std::size_t point, std::size_t column) {
            const auto offset = point * row_stride + reference_stride * (column + 1);
            auto value = a::decode_p1_word(high[offset]);
            if (!low.empty())
                value = p::add(value, a::decode_p1_word(low[offset]), work);
            return enclose(value, shape_error, work);
        };
        const auto vertices = map->vertices.values();
        const auto tolerance = a::decode_p1_word(limits.maximum_absolute_error_mps2);
        a::LocalRootScratch rounding;
        for (std::size_t i = 0; i < faces.size(); ++i) {
            work.step();
            const auto& face = faces[i];
            const auto& fixed_row = fixed_rows[i];
            const auto& birth_row = birth_rows[i];
            if (!face || !fixed_row || !birth_row || fixed_row->face != *face ||
                birth_row->face != *face)
                reject(StaleGeneration);
            const auto total = p::add(physical_enclosure(fixed_row->value, work),
                                      physical_enclosure(birth_row->value.continuum, work), work);
            const auto enclosure = a::enclose_p1_value(total, limits.representation, rounding);
            const auto radius =
                p::scale(a::decode_p1_word(enclosure.radius()), enclosure.exponent());
            if (p::compare(radius.upper, tolerance.lower) > 0)
                reject(PrecisionUnresolved);
            totals.values()[i].emplace(enclosure);

            const auto& row = motion.rows[i];
            if (!row || row->face != *face)
                reject(StaleGeneration);
            const bool structural = row->attachment == CaseAeroKinematicsAttachment::StructuralPg;
            std::array<std::array<std::size_t, 3>, 2> corners{};
            std::array<p::Interval, axes> normal{};
            std::array<std::array<p::Interval, axes>, 2> corner_force{};
            if (structural) {
                if (row->collocation >= map->rows.size() || vertices.size() >= point_count ||
                    row->collocation >= point_count - vertices.size())
                    reject(StaleGeneration);
                for (std::size_t axis = 0; axis < axes; ++axis)
                    normal[axis] = physical_enclosure(fixed_row->original_normal[axis], work);
                for (std::size_t j = 0; j < corners.size(); ++j) {
                    const auto& facet = fixed_row->facet_rates[j];
                    for (std::size_t k = 0; k < corners[j].size(); ++k) {
                        corners[j][k] = vertex_row(vertices, facet.vertices[k], work);
                        if (corners[j][k] == vertices.size())
                            reject(StaleGeneration);
                    }
                    for (std::size_t axis = 0; axis < axes; ++axis)
                        corner_force[j][axis] = physical_enclosure(facet.corner_force[axis], work);
                }
            }
            for (std::size_t j = 0; j < shapes.column_count(); ++j) {
                work.step();
                p::Interval collocation_shape{};
                std::array<p::Interval, 2> corner_shape{};
                if (structural) {
                    collocation_shape = shape(vertices.size() + row->collocation, j);
                    for (std::size_t k = 0; k < corners.size(); ++k)
                        for (const auto corner : corners[k])
                            corner_shape[k] = p::add(corner_shape[k], shape(corner, j), work);
                }
                for (std::size_t axis = 0; axis < axes; ++axis) {
                    const auto column = axes * j + axis;
                    const auto b =
                        p::negate(p::multiply(normal[axis], collocation_shape, work), work);
                    const auto h =
                        p::add(p::multiply(corner_force[0][axis], corner_shape[0], work),
                               p::multiply(corner_force[1][axis], corner_shape[1], work), work);
                    velocity.values()[i * columns + column].emplace(
                        a::enclose_p1_value(b, limits.representation, rounding));
                    load.values()[column * faces.size() + i].emplace(
                        a::enclose_p1_value(h, limits.representation, rounding));
                }
            }
        }
        auto point_forces = allocate<std::array<p::Interval, axes>>(memory, vertices.size());
        for (std::size_t i = 0; i < loads.original_count(); ++i) {
            work.step();
            const auto original = take(loads.original(i));
            if (!original.edge)
                continue;
            const auto face = std::ranges::lower_bound(faces, std::optional{original.face},
                                                       [&](auto left, auto right) {
                                                           work.step();
                                                           return left < right;
                                                       });
            if (face == faces.end() || *face != original.face)
                reject(StaleGeneration);
            const auto& row = motion.rows[static_cast<std::size_t>(face - faces.begin())];
            if (row->attachment != CaseAeroKinematicsAttachment::StructuralPg)
                continue;
            const auto point = vertex_row(vertices, original.canonical, work);
            if (point == vertices.size())
                reject(StaleGeneration);
            auto& force = point_forces.values()[point];
            for (std::size_t axis = 0; axis < axes; ++axis)
                force[axis] =
                    p::add(force[axis], physical_enclosure(original.force[axis], work), work);
        }

        auto circulatory_force = allocate<std::optional<a::ScaledEnclosure>>(memory, columns);
        for (std::size_t column = 0; column < shapes.column_count(); ++column) {
            std::array<p::Interval, axes> generalized{};
            for (std::size_t point = 0; point < vertices.size(); ++point) {
                work.step();
                const auto weight = shape(point, column);
                const auto& force = point_forces.values()[point];
                for (std::size_t axis = 0; axis < axes; ++axis)
                    generalized[axis] =
                        p::add(generalized[axis], p::multiply(force[axis], weight, work), work);
            }
            for (std::size_t axis = 0; axis < axes; ++axis)
                circulatory_force.values()[axes * column + axis].emplace(
                    a::enclose_p1_value(generalized[axis], limits.representation, rounding));
        }
        work.step();
        return BareMaterialJ1Rows{std::move(bound),
                                  shapes.source(),
                                  columns,
                                  std::move(velocity),
                                  std::move(load),
                                  std::move(totals),
                                  std::move(circulatory_force),
                                  work.used};
    });
}

core::Result<PgAeroState> PgAeroTrial::startup_state() const& noexcept {
    const auto records = data_.values();
    if (!records.empty()) {
        const auto& trial = records.front();
        if (const auto& startup = trial.startup)
            return PgAeroState{trial.map->position.source(), startup->context,
                               startup->position.view(), startup->velocity.view(), trial.stamp};
    }
    return std::unexpected(core::Failure{InvalidInput, operation});
}

core::Result<CaseAeroKinematicsView> PgAeroTrial::kinematics() const& noexcept {
    return guarded([&] {
        const auto records = data_.values();
        if (records.empty() || records.front().row_kinematics.size() == 0)
            reject(InvalidInput);
        const auto& trial = records.front();
        const auto address = clock_address();
        if (!trial.clock || !address)
            reject(StaleGeneration);
        const auto& geometry = take(take(contact()).get().geometry()).get();
        return CaseAeroKinematicsView{trial.clock->source,
                                      {geometry.context(), trial.geometry, trial.stamp},
                                      *address,
                                      take(known_flow_time()),
                                      trial.vertex_velocities.values(),
                                      trial.row_kinematics.values()};
    });
}

core::Result<CaseUniformFlowQuery> PgAeroTrial::known_flow_time() const& noexcept {
    if (data_.size() != 0) {
        const auto records = data_.values();
        const auto& clock = records.front().clock;
        if (clock) {
            const auto seconds = clock->seconds.view();
            return CaseUniformFlowQuery{
                clock->stamp, {seconds.sign, seconds.numerator, seconds.denominator}, clock->side};
        }
    }
    return std::unexpected(core::Failure{InvalidInput, operation});
}

std::optional<CaseFlowClockQuery> PgAeroTrial::clock_address() const noexcept {
    if (data_.size() != 0) {
        const auto records = data_.values();
        const auto& clock = records.front().clock;
        if (clock)
            return clock->address;
    }
    return {};
}

core::Result<std::reference_wrapper<const WakeMaterialTransition>>
PgAeroTrial::wake_material() const& noexcept {
    if (data_.size() != 0) {
        const auto records = data_.values();
        const auto& wake = records.front().wake;
        if (wake)
            return std::cref(*wake);
    }
    return std::unexpected(core::Failure{InvalidInput, operation});
}

core::Result<PgAeroMotion>
PgAeroTrial::structural_direction(const PgAeroState& state, const PgAeroLimits& limits,
                                  core::Workspace& scratch, core::ResourcePlan& memory,
                                  const std::stop_token& stop) const noexcept {
    return guarded([&] {
        p::Work work{0, limits.maximum_steps, stop};
        work.step();
        const auto& active = take(contact()).get();
        const auto& geometry = take(active.geometry()).get();
        const auto& trial = data_.values().front();
        const auto& map = *trial.map;
        if (state.patch != map.position.source() || state.context != geometry.context() ||
            state.stamp != trial.stamp)
            reject(StaleGeneration);
        if (!std::isfinite(limits.maximum_midpoint_velocity_error))
            reject(Nonfinite);
        if (limits.maximum_midpoint_velocity_error < 0)
            reject(InvalidInput);
        const auto fields = project_motion(map, state, limits, scratch, memory, work, stop);
        const auto ids = map.vertices.values();
        PgAeroMotion result{
            allocate<std::optional<PgAeroVertexDirection>>(memory, ids.size()),
            allocate<std::optional<CirculationCollocationDirection>>(memory, collocation_count()),
            allocate<std::optional<EdgeMidpointVelocity>>(memory, midpoint_count())};
        const auto xs = fields.positions.words();
        const auto vs = fields.velocities.words();
        const auto scalar = vs.representation == core::Precision::Binary64
                                ? a::ScalarWords{a::SingleWord{0.}}
                                : a::ScalarWords{a::DoubleWord{0., 0.}};
        const NonpenetrationVector zero{scalar, scalar, scalar};
        for (std::size_t i = 0; i < ids.size(); ++i) {
            work.step();
            result.vertices.values()[i].emplace(*ids[i], vector(xs, i));
        }
        for (std::size_t i = 0; i < collocation_count(); ++i) {
            work.step();
            const auto face = take(geometry.facet_face(take(collocation(i)).facet));
            auto& row = result.rows.values()[i];
            if (i < map.rows.size()) {
                const auto frame = projected_frame(fields.tangents.words(), i,
                                                   map.rows.values()[i].reverse_orientation);
                row.emplace(face, vector(xs, ids.size() + i), frame, vector(vs, ids.size() + i));
            } else {
                row.emplace(face, std::nullopt, ExplicitCollocationTangents{zero, zero}, zero);
            }
        }
        for (std::size_t i = 0; i < midpoint_count(); ++i) {
            work.step();
            const auto edge = take(midpoint(i)).edge;
            const auto source = take(active.uvlm_load_edge(edge, remaining(work), stop));
            account(work, source.used_steps);
            const std::array ordinal{
                vertex_row(ids, take(geometry.owner(source.endpoints[0])), work),
                vertex_row(ids, take(geometry.owner(source.endpoints[1])), work)};
            if ((ordinal[0] == ids.size()) != (ordinal[1] == ids.size()))
                reject(InvalidInput);
            const auto value =
                ordinal[0] == ids.size()
                    ? zero
                    : detail::midpoint(vs, ordinal, limits.maximum_midpoint_velocity_error,
                                       limits.velocity.maximum_absolute_error, work);
            result.midpoints.values()[i].emplace(edge, value);
        }
        work.step();
        result.used_steps = work.used;
        return result;
    });
}

struct PgWakeDirectionData {
    // The direction vectors have no default constructor. Use exactly the
    // planned storage, with no upstream allocations or borrowed source words.
    template <class T>
    struct Items {
        core::PlannedBuffer<std::byte> bytes;
        std::optional<std::pmr::monotonic_buffer_resource> arena;
        std::span<T> values;
        void prepare(std::size_t count, const T& seed, core::ResourcePlan& plan) {
            static_assert(std::is_trivially_destructible_v<T>);
            if (!count)
                return;
            if (count > std::numeric_limits<std::size_t>::max() / sizeof(T))
                reject(ResourceExceeded);
            bytes = allocate<std::byte>(plan, count * sizeof(T));
            auto& storage = arena.emplace(bytes.values().data(), bytes.size(),
                                          std::pmr::null_memory_resource());
            auto* first = std::pmr::polymorphic_allocator<T>{&storage}.allocate(count);
            std::uninitialized_fill_n(first, count, seed);
            values = {first, count};
        }
    };
    Items<a::PointId> ids;
    Items<NonpenetrationVector> displacement;
    Items<CirculationCollocationDirection> rows;
    Items<EdgeMidpointVelocity> edges;
    a::P1ActionStamp stamp;
};

PgWakeDirection::PgWakeDirection(core::PlannedBuffer<PgWakeDirectionData>&& owner) noexcept
    : data_(std::move(owner)) {}
PgWakeDirection::PgWakeDirection(PgWakeDirection&&) noexcept = default;
PgWakeDirection& PgWakeDirection::operator=(PgWakeDirection&&) noexcept = default;
PgWakeDirection::~PgWakeDirection() = default;
core::Result<DiscreteFreeWakeDirection> PgWakeDirection::wake() const& noexcept {
    const auto records = data_.values();
    if (records.empty())
        return std::unexpected(core::Failure{InvalidInput, operation});
    const auto& stored = records.front();
    const a::SingleWord zero{0.};
    return DiscreteFreeWakeDirection{
        stored.ids.values, stored.displacement.values, {}, {zero, zero, zero}, zero, zero};
}
core::Result<DiscreteImplicitVectorLoadDirection>
PgWakeDirection::loads(core::NumericalGeneration generation) const& noexcept {
    const auto points = wake();
    if (!points)
        return std::unexpected(points.error());
    const auto records = data_.values();
    const auto& stored = records.front();
    return DiscreteImplicitVectorLoadDirection{
        stored.stamp,
        generation,
        {points->points, points->displacements, stored.rows.values, points->uniform_flow},
        stored.edges.values,
        {}};
}

core::Result<PgWakeDirection> PgAeroTrial::coupled_direction(
    const PgAeroState& state, std::span<const PgWakeIncrement> increments,
    const PgAeroLimits& limits, core::Workspace& scratch, core::ResourcePlan& memory,
    const std::stop_token& stop) const noexcept {
    return guarded([&] {
        const auto& material = take(wake_material()).get();
        if (increments.empty() || increments.size() != material.size())
            reject(InvalidInput);
        const auto pg = take(structural_direction(state, limits, scratch, memory, stop));
        p::Work work{pg.used_steps, limits.maximum_steps, stop};
        work.step();
        const auto& active = take(contact()).get();
        const auto& geometry = take(active.geometry()).get();
        const auto n = pg.rows.size();
        if (!n || n > (std::numeric_limits<std::size_t>::max() - increments.size()) / 6)
            reject(ResourceExceeded);
        auto owner = allocate<PgWakeDirectionData>(memory, 1);
        auto& storage = owner.values().front();
        storage.stamp = state.stamp;
        storage.ids.prepare(6 * n + increments.size(), a::PointId{0}, memory);
        auto& ids = storage.ids.values;
        std::size_t written = 0;
        for (std::size_t i = 0; i < n; ++i) {
            work.step();
            const auto panel =
                take(active.uvlm_quad(take(collocation(i)).facet, remaining(work), stop));
            account(work, panel.used_steps);
            for (const auto facet : panel.facets)
                for (const auto vertex : take(geometry.facet_points(facet)))
                    ids[written++] = take(geometry.owner(vertex));
        }
        for (std::size_t i = 0; i < increments.size(); ++i) {
            work.step();
            const auto row = take(material.row(i)).current;
            const auto& input = increments[i];
            if (input.release != row.release || input.point != row.point)
                reject(StaleGeneration);
            for (const auto& value : input.displacement)
                (void)exact_word(value, work);
            ids[written++] = input.point;
        }
        const auto less = [&](const auto& left, const auto& right) {
            work.step();
            return left < right;
        };
        std::ranges::sort(ids, less);
        const auto end = std::ranges::unique(ids, [&](auto left, auto right) {
                             work.step();
                             return left == right;
                         }).begin();
        ids = ids.first(static_cast<std::size_t>(end - ids.begin()));
        const a::SingleWord scalar{0.};
        const NonpenetrationVector zero{scalar, scalar, scalar};
        storage.displacement.prepare(ids.size(), zero, memory);
        const auto assign = [&](a::PointId id, const NonpenetrationVector& variation) {
            const auto found = std::ranges::lower_bound(ids, id, less);
            if (found == ids.end() || *found != id)
                reject(StaleGeneration);
            storage.displacement.values[static_cast<std::size_t>(found - ids.begin())] = variation;
        };
        for (const auto& vertex : pg.vertices.values()) {
            if (!vertex)
                reject(InvalidInput);
            assign(vertex->point, vertex->displacement);
        }
        for (const auto& input : increments)
            assign(input.point, input.displacement);
        const auto copy = [&](auto source, auto& destination) {
            if (source.empty())
                return;
            if (!source.front())
                reject(InvalidInput);
            destination.prepare(source.size(), *source.front(), memory);
            for (std::size_t i = 0; i < source.size(); ++i) {
                work.step();
                if (!source[i])
                    reject(InvalidInput);
                destination.values[i] = *source[i];
            }
        };
        copy(pg.rows.values(), storage.rows);
        copy(pg.midpoints.values(), storage.edges);
        std::ranges::sort(storage.rows.values, less, &CirculationCollocationDirection::face);
        work.step();
        return PgWakeDirection{std::move(owner)};
    });
}

core::Result<core::PlannedBuffer<std::optional<DiscreteLoadVector>>>
PgAeroTrial::pullback_nodal_forces(const DiscreteCirculationLoads& forces,
                                   core::Precision representation, double maximum_error,
                                   std::uint64_t maximum_steps, core::ResourcePlan& memory,
                                   const std::stop_token& stop) const noexcept {
    return guarded([&] {
        p::Work work{0, maximum_steps, stop};
        work.step();
        if (data_.size() == 0 || !data_.values().front().map)
            reject(InvalidInput);
        if (representation != core::Precision::Binary64 &&
            representation != core::Precision::TwoWord)
            reject(PrecisionUnsupported);
        if (!std::isfinite(maximum_error))
            reject(Nonfinite);
        if (maximum_error < 0)
            reject(InvalidInput);
        const auto& trial = data_.values().front();
        const auto source = forces.source();
        const auto& geometry = take(take(contact()).get().geometry()).get();
        if (source.geometry != trial.geometry || source.context != geometry.context() ||
            source.stamp != trial.stamp)
            reject(StaleGeneration);
        const auto& map = *trial.map;
        if (trial.rows.size() != map.rows.size())
            reject(Unsupported);
        const auto count = forces.point_count();
        if (count != map.vertices.size())
            reject(InvalidInput);

        const auto rank = map.position.column_count();
        const auto high = map.position.high_words();
        const auto low = map.position.low_words();
        const auto shape_error = a::decode_p1_word(map.position.projection().maximum_shape_error);
        using IntervalVector = std::array<p::Interval, axes>;
        auto loads = allocate<IntervalVector>(memory, count);
        for (std::size_t i = 0; i < count; ++i) {
            work.step();
            const auto point_load = take(forces.point(i));
            if (map.vertices.values()[i] != point_load.point)
                reject(InvalidInput);
            for (std::size_t k = 0; k < axes; ++k) {
                work.step();
                const auto& word = point_load.force[k];
                const auto center = exact_word(word.center(), work);
                const auto width = a::decode_p1_word(word.radius());
                loads.values()[i][k] = p::scale(
                    {p::subtract(center, width, work).lower, p::add(center, width, work).upper},
                    word.exponent());
            }
        }
        a::LocalRootScratch scratch;
        const auto allowance = a::decode_p1_word(maximum_error);
        auto output = allocate<std::optional<DiscreteLoadVector>>(memory, rank);
        for (std::size_t column = 0; column < rank; ++column) {
            IntervalVector total{};
            for (std::size_t i = 0; i < count; ++i) {
                work.step();
                // X0 and measure precede the column's shape and its three gradients.
                const auto index = 4 * (i * (rank + 1) + column + 1);
                const auto n = low.empty()
                                   ? a::decode_p1_word(high[index])
                                   : exact_word(a::DoubleWord{high[index], low[index]}, work);
                const p::Interval coefficient{p::subtract(n, shape_error, work).lower,
                                              p::add(n, shape_error, work).upper};
                for (std::size_t k = 0; k < axes; ++k)
                    total[k] = p::add(total[k],
                                      p::multiply(coefficient, loads.values()[i][k], work), work);
            }
            const auto project = [&](const p::Interval& value) {
                work.step();
                const auto word = a::enclose_p1_value(value, representation, scratch);
                const auto error = p::scale(a::decode_p1_word(word.radius()), word.exponent());
                if (p::compare(error.upper, allowance.lower) > 0)
                    reject(PrecisionUnresolved);
                return word;
            };
            output.values()[column].emplace(
                DiscreteLoadVector{project(total[0]), project(total[1]), project(total[2])});
        }
        if (stop.stop_requested())
            reject(Cancelled);
        return output;
    });
}

struct PgAeroBuilder {
    static void verify_case_surfaces(const PgAeroMap& map, const MixedMotion& motion,
                                     const a::GlobalContactState& contact, p::Work& work) {
        const auto& mixed = *motion.assembly;
        const auto& checked = take(motion.source.source_case()).get();
        const auto identity = take(checked.identity());
        const auto declarations = take(checked.root()).model.record().aero_surfaces;
        const auto& structural = map.case_surface_;
        if (!structural || !io::detail::same_identity(identity, structural->source))
            reject(StaleGeneration);
        // The material transition checks parent against trial. Here we
        // connect the structural map to that parent, or directly to the
        // unchanged contact for a trial without a wake transition.
        const auto& reference = mixed.wake ? mixed.wake->parent.contact : contact;
        const auto topology = take(reference.reference_topology());
        if (!structural->topology.same_owner(topology)) {
            if (!mixed.wake)
                reject(StaleGeneration);
            account(work, take(structural->topology.check_same_bound_reference(
                              topology, remaining(work), work.stop)));
        }
        if (mixed.surfaces.empty() || mixed.surfaces.size() != declarations.size() ||
            mixed.surfaces.size() - 1 != motion.inputs.size())
            reject(InvalidInput);
        const auto check = [&](std::uint64_t id, std::size_t row_count, const auto& facet_at) {
            const auto match = [&](const auto& entry) {
                work.step();
                return entry.surface == id;
            };
            const auto supplied = std::ranges::find_if(mixed.surfaces, match);
            if (supplied == mixed.surfaces.end() || supplied->physical_panels.size() != row_count ||
                std::find_if(supplied + 1, mixed.surfaces.end(), match) != mixed.surfaces.end())
                reject(InvalidInput);
            for (std::size_t i = 0; i < row_count; ++i) {
                work.step();
                const auto panel = take(contact.uvlm_quad(facet_at(i), remaining(work), work.stop));
                account(work, panel.used_steps);
                if (panel.role != a::AeroFaceRole::Bound ||
                    panel.face != supplied->physical_panels[i])
                    reject(StaleGeneration);
            }
        };
        check(structural->surface, map.data_->rows.size(),
              [&](std::size_t i) { return map.data_->rows.values()[i].facet; });
        for (std::size_t i = 0; i < declarations.size(); ++i) {
            work.step();
            const auto declared = take(declarations.at(static_cast<core::Index>(i))).record();
            if (declared.id.unsigned_value() == structural->surface)
                continue;
            const auto match = [&](const PgPrescribedAeroStage& stage) {
                work.step();
                return stage.surface == declared.id.unsigned_value();
            };
            const auto pres = std::ranges::find_if(motion.inputs, match);
            if (pres == motion.inputs.end() ||
                std::find_if(pres + 1, motion.inputs.end(), match) != motion.inputs.end())
                reject(InvalidInput);
            check(pres->surface, pres->rows.size(),
                  [&](std::size_t j) { return pres->rows[j].material_point.facet; });
        }
    }

    static PgAeroTrial evaluate(const PgAeroMap& map, const PgAeroState& state,
                                const PgAeroChart& chart, const PgAeroLimits& limits,
                                core::Workspace& scratch, a::GeometryWorkspace& coordinates,
                                a::GlobalWorkspace& global, core::ResourcePlan& memory,
                                const std::stop_token& stop, const MixedMotion* mixed = nullptr) {
        p::Work work{0, limits.maximum_steps, stop};
        work.step();
        const auto& original = chart.geometry;
        if (map.data_ == nullptr)
            reject(InvalidInput);
        if (state.patch != map.source() || state.context != original.context)
            reject(StaleGeneration);
        if (map.data_->vertices.size() == 0 || map.data_->rows.size() == 0 ||
            chart.geometry.points.size() < map.data_->vertices.size())
            reject(InvalidInput);
        for (const auto error :
             {limits.maximum_midpoint_velocity_error, limits.maximum_reference_geometry_error}) {
            if (!std::isfinite(error))
                reject(Nonfinite);
            if (error < 0)
                reject(InvalidInput);
        }
        auto [positions, velocities, tangents] =
            project_motion(*map.data_, state, limits, scratch, memory, work, stop);
        const auto* kinematics = mixed && mixed->assembly ? mixed->assembly->kinematics : nullptr;
        const auto format = map.data_->position.projection().representation;
        std::optional<s::PgVolumePositionResult> tangent_rates;
        if (kinematics != nullptr) {
            tangent_rates.emplace(take(s::PgVolumePositionResult::allocate(
                components(map.data_->rows.size()) * 2, format, memory)));
            project_tangents(*map.data_, state.patch, state.velocity, kinematics->tangent_rate,
                             *tangent_rates, scratch, work, stop);
        }

        const auto& base = take(chart.topology.geometry()).get();
        const auto word_count = static_cast<std::size_t>(components(original.points.size()));
        const auto* single = std::get_if<a::SinglePositions>(&original.current);
        if ((single != nullptr) != (format == core::Precision::Binary64))
            reject(PrecisionUnsupported);
        const auto original_high =
            single != nullptr ? single->words : std::get<a::DoublePositions>(original.current).high;
        const auto original_low = single != nullptr
                                      ? std::span<const double>{}
                                      : std::get<a::DoublePositions>(original.current).low;
        if (original_high.size() != word_count ||
            original_low.size() != (single != nullptr ? 0 : word_count))
            reject(InvalidInput);
        auto high = allocate<double>(memory, word_count);
        auto low = allocate<double>(memory, original_low.size());
        const auto xs = positions.words();
        const auto vs = velocities.words();
        const auto ids = map.data_->vertices.values();
        auto used_vertices = allocate<std::uint8_t>(memory, ids.size());
        const auto reference_shape = map.data_->position.column_count();
        const auto projection = map.data_->position.projection();
        const s::PgCartesianWords reference_words{projection.representation,
                                                  map.data_->position.high_words(),
                                                  map.data_->position.low_words()};
        const auto radius = a::decode_p1_word(projection.maximum_position_error_metres);
        const auto tolerance = a::decode_p1_word(limits.maximum_reference_geometry_error);
        const auto threshold = p::multiply(tolerance, tolerance, work);
        for (std::size_t i = 0; i < ids.size(); ++i) {
            work.step();
            const auto& id = ids[i];
            if (!id || take(base.owner(*id)) != *id)
                reject(InvalidInput);
            const auto reference_xyz = take(base.point_words(*id, a::Configuration::Reference));
            p::Interval distance_sq{};
            for (std::size_t k = 0; k < axes; ++k) {
                const auto mapped =
                    exact_word(component(reference_words, 4 * (reference_shape + 1) * i + k), work);
                const auto difference =
                    p::subtract(mapped, exact_word(reference_xyz[k], work), work);
                const auto magnitude = p::absolute({p::subtract(difference, radius, work).lower,
                                                    p::add(difference, radius, work).upper});
                distance_sq = p::add(distance_sq, p::multiply(magnitude, magnitude, work), work);
            }
            if (p::compare(distance_sq.lower, threshold.upper) > 0)
                reject(GeometryInvalid);
            if (p::compare(distance_sq.upper, threshold.lower) > 0)
                reject(PrecisionUnresolved);
        }
        std::size_t prescribed_row_count = 0;
        core::PlannedBuffer<SampledPrescribed> motions;
        core::PlannedBuffer<PrescribedPoint> moving;
        if (mixed != nullptr) {
            if (mixed->inputs.empty() || !original.exact_time)
                reject(InvalidInput);
            motions = allocate<SampledPrescribed>(memory, mixed->inputs.size());
            std::size_t count = 0;
            for (const auto& input : mixed->inputs) {
                work.step();
                if (input.projection.representation != format)
                    reject(PrecisionUnsupported);
                if (input.moving_points.size() > original.points.size() - count ||
                    input.rows.size() > chart.geometry.quads.size() - prescribed_row_count)
                    reject(InvalidInput);
                count += input.moving_points.size();
                prescribed_row_count += input.rows.size();
            }
            moving = allocate<PrescribedPoint>(memory, count);
            std::size_t offset = 0;
            for (std::size_t i = 0; i < motions.size(); ++i) {
                work.step();
                const auto& input = mixed->inputs[i];
                auto& motion = motions.values()[i];
                const PrescribedAeroReference reference{chart.topology, original,
                                                        input.moving_points, input.rows};
                auto sample = spend(input, motion, work, [&](p::Work& admitted) {
                    return prescribed::sample(input.prepared, input.current, reference, mixed->time,
                                              input.projection, mixed->curves, coordinates,
                                              input.limits, memory, admitted);
                });
                if (take(sample.motion.time()).get().declaration() !=
                    motion_declaration(mixed->source, input.surface, input.rows.size(), work))
                    reject(StaleGeneration);
                motion.data.emplace(std::move(sample));
                for (std::size_t j = 0; j < input.moving_points.size(); ++j) {
                    work.step();
                    const auto owner = input.moving_points[j];
                    if (vertex_row(ids, owner, work) != ids.size())
                        reject(GeometryInvalid);
                    moving.values()[offset++] = {owner, i, j};
                }
            }
            auto routes = moving.values();
            std::ranges::sort(routes, [&](const auto& left, const auto& right) {
                work.step();
                return left.owner < right.owner;
            });
            if (std::ranges::adjacent_find(routes, [&](const auto& left, const auto& right) {
                    work.step();
                    return left.owner == right.owner;
                }) != routes.end())
                reject(GeometryInvalid);
        }
        const auto prescribed_point = [&](a::PointId owner) -> const PrescribedPoint* {
            const auto routes = moving.values();
            const auto selected = std::ranges::lower_bound(
                routes, owner,
                [&](auto left, auto right) {
                    work.step();
                    return left < right;
                },
                &PrescribedPoint::owner);
            return selected != routes.end() && selected->owner == owner ? &*selected : nullptr;
        };
        for (std::size_t i = 0; i < original.points.size(); ++i) {
            work.step();
            const auto owner = take(base.owner(original.points[i]));
            const auto row = vertex_row(ids, owner, work);
            if (const auto* route = prescribed_point(owner)) {
                const auto& sampled = motions.values()[route->motion].data;
                if (!sampled)
                    reject(InvalidInput);
                for (std::size_t axis = 0; axis < axes; ++axis) {
                    work.step();
                    const auto word = prescribed::centre(take(
                        sampled->motion.point(route->column, axis, a::pchip::JetOrder::Value)));
                    const auto k = axes * i + axis;
                    if (const auto* one = std::get_if<a::SingleWord>(&word)) {
                        high.values()[k] = one->value;
                    } else {
                        const auto& pair = std::get<a::DoubleWord>(word);
                        high.values()[k] = pair.high;
                        low.values()[k] = pair.low;
                    }
                }
                continue;
            }
            const auto copy = [&](auto dst, auto raw, auto mapped) {
                if (dst.empty())
                    return;
                const auto words = row == ids.size() ? raw.subspan(i * axes, axes)
                                                     : mapped.subspan(row * axes, axes);
                std::ranges::copy(words, dst.subspan(i * axes, axes).begin());
            };
            copy(high.values(), original_high, xs.high);
            copy(low.values(), original_low, xs.low);
        }
        auto candidate = original;
        candidate.current = single != nullptr
                                ? a::PositionView{a::SinglePositions{high.values()}}
                                : a::PositionView{a::DoublePositions{high.values(), low.values()}};
        const auto geometry_budget = [&] {
            auto budget = limits.geometry;
            budget.max_steps = std::min(budget.max_steps, remaining(work));
            return budget;
        };
        const auto geometry = take(
            a::prepare_owned_geometry(candidate, geometry_budget(), coordinates, memory, stop));
        account(work, take(geometry.used_preparation_steps()));
        auto contact_limits = limits.contact;
        contact_limits.max_steps = std::min(contact_limits.max_steps, remaining(work));
        auto contact = take(a::check_global_geometry(chart.topology, geometry, contact_limits,
                                                     global, memory, stop));
        account(work, take(contact.work_plan()).executed_steps);
        auto result = allocate<PgAeroTrialData>(memory, 1);
        auto& out = result.values().front();
        if (mixed != nullptr && mixed->assembly != nullptr) {
            verify_case_surfaces(map, *mixed, contact, work);
            const auto& assembly = *mixed->assembly;
            if (const auto* wake = assembly.wake) {
                auto budget = wake->limits;
                budget.maximum_steps = std::min(budget.maximum_steps, remaining(work));
                out.wake.emplace(take(prepare_wake_material_transition(
                    mixed->source, {assembly.clock, assembly.current_clock, assembly.address},
                    wake->parent, {contact, wake->points}, wake->epoch, budget, memory, stop)));
                account(work, out.wake->used_steps());
            }
        }
        if (prescribed_row_count >
            static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max()) -
                map.data_->rows.size())
            reject(ResourceExceeded);
        out.rows = allocate<std::optional<PgAeroTrialRow>>(memory, map.data_->rows.size() +
                                                                       prescribed_row_count);
        a::LocalRootScratch rate_rounding;
        const auto project_vector = [&](const auto& value) {
            const auto axis = [&](std::size_t k) {
                work.step();
                return a::enclose_p1_value(value(k), format, rate_rounding);
            };
            return DiscreteLoadVector{axis(0), axis(1), axis(2)};
        };
        const auto inherited_velocity = a::decode_p1_word(limits.velocity.maximum_absolute_error);
        const auto pg_rate = [&](s::PgCartesianWords words, std::size_t row,
                                 const p::Interval& error) {
            return project_vector([&](std::size_t k) {
                const auto point = exact_word(component(words, axes * row + k), work);
                return enclose(point, error, work);
            });
        };
        const auto vertex_velocity = [&](a::PointId id, std::size_t axis) {
            const auto ordinal = vertex_row(ids, id, work);
            if (ordinal != ids.size()) {
                const auto word = exact_word(component(vs, axes * ordinal + axis), work);
                return enclose(word, inherited_velocity, work);
            }
            const auto* route = prescribed_point(id);
            if (route == nullptr)
                reject(InvalidInput);
            return velocity_enclosure(motions.values()[route->motion], route->column, axis, work);
        };
        if (kinematics != nullptr) {
            out.row_kinematics =
                allocate<std::optional<CaseAeroCollocationKinematics>>(memory, out.rows.size());
            out.vertex_velocities =
                allocate<std::optional<CaseAeroVertexVelocity>>(memory, ids.size() + moving.size());
            std::size_t offset = 0;
            const auto remember = [&](a::PointId id) {
                out.vertex_velocities.values()[offset++].emplace(CaseAeroVertexVelocity{
                    id, project_vector([&](std::size_t k) { return vertex_velocity(id, k); })});
            };
            for (const auto& registered : ids) {
                if (!registered)
                    reject(InvalidInput);
                remember(*registered);
            }
            for (const auto& prescribed_vertex : moving.values())
                remember(prescribed_vertex.owner);
            std::ranges::sort(out.vertex_velocities.values(),
                              [&work](const auto& x, const auto& y) {
                                  work.step();
                                  if (!x || !y)
                                      reject(InvalidInput);
                                  return x->point < y->point;
                              });
        }
        out.midpoints =
            allocate<std::optional<EdgeMidpointVelocity>>(memory, chart.load_edges.size());
        const auto resolve = [&](a::QueryId id, a::QueryDefinition definition) {
            auto query = take(a::resolve_query(geometry, {id, definition}, state.context,
                                               geometry_budget(), coordinates, memory, stop));
            account(work, query.used_steps());
            return query;
        };
        for (std::size_t i = 0; i < map.data_->rows.size(); ++i) {
            work.step();
            const auto& row = map.data_->rows.values()[i];
            const auto panel = take(contact.uvlm_quad(row.facet, remaining(work), stop));
            account(work, panel.used_steps);
            if (panel.role != a::AeroFaceRole::Bound)
                reject(InvalidInput);
            for (const auto facet : panel.facets)
                for (const auto vertex : take(geometry.facet_points(facet))) {
                    const auto ordinal = vertex_row(ids, take(geometry.owner(vertex)), work);
                    if (ordinal == ids.size())
                        reject(InvalidInput);
                    used_vertices.values()[ordinal] = 1;
                }
            const auto position_row = ids.size() + i;
            auto query = resolve(row.query, point(xs, position_row));
            const auto frame = projected_frame(tangents.words(), i, row.reverse_orientation);
            if (tangent_rates && kinematics != nullptr) {
                const auto rate_words = tangent_rates->words();
                const auto error =
                    a::decode_p1_word(kinematics->tangent_rate.maximum_absolute_error);
                std::array rates{pg_rate(rate_words, 2 * i, error),
                                 pg_rate(rate_words, 2 * i + 1, error)};
                if (row.reverse_orientation)
                    std::swap(rates[0], rates[1]);
                out.row_kinematics.values()[i].emplace(
                    CaseAeroCollocationKinematics{panel.face,
                                                  CaseAeroKinematicsAttachment::StructuralPg,
                                                  i,
                                                  pg_rate(vs, position_row, inherited_velocity),
                                                  rates,
                                                  {}});
            }
            out.rows.values()[i].emplace(
                PgAeroTrialRow{row.facet, std::move(query), frame, vector(vs, position_row)});
        }
        if (mixed != nullptr) {
            std::size_t offset = map.data_->rows.size();
            for (std::size_t i = 0; i < motions.size(); ++i) {
                const auto& input = mixed->inputs[i];
                auto& motion = motions.values()[i];
                if (!motion.data)
                    reject(InvalidInput);
                auto rows = spend(input, motion, work, [&](p::Work& admitted) {
                    return prescribed::bind_rows(*motion.data, contact, input.projection,
                                                 coordinates, input.limits, memory, admitted);
                });
                for (std::size_t j = 0; j < rows.size(); ++j) {
                    work.step();
                    auto& row = rows.values()[j];
                    if (!row)
                        reject(InvalidInput);
                    if (kinematics != nullptr) {
                        const auto facet = row->source.material_point.facet;
                        const auto corners = take(geometry.facet_points(facet));
                        const auto tangent_rate = [&](std::size_t tip) {
                            const auto start = take(geometry.owner(corners[0]));
                            const auto end = take(geometry.owner(corners[tip]));
                            return project_vector([&](std::size_t k) {
                                return p::subtract(vertex_velocity(end, k),
                                                   vertex_velocity(start, k), work);
                            });
                        };
                        const auto column = input.moving_points.size() + j;
                        const auto derivative = [&](a::pchip::JetOrder order) {
                            return project_vector([&](std::size_t k) {
                                return motion_enclosure(motion, column, k, order, work);
                            });
                        };
                        std::optional<DiscreteLoadVector> acceleration;
                        if (kinematics->prescribed_order == a::pchip::JetOrder::Second)
                            acceleration.emplace(derivative(a::pchip::JetOrder::Second));
                        out.row_kinematics.values()[offset].emplace(
                            CaseAeroCollocationKinematics{take(geometry.facet_face(facet)),
                                                          CaseAeroKinematicsAttachment::Prescribed,
                                                          offset,
                                                          derivative(a::pchip::JetOrder::First),
                                                          {tangent_rate(1), tangent_rate(2)},
                                                          acceleration});
                    }
                    out.rows.values()[offset++].emplace(PgAeroTrialRow{
                        row->source.material_point.facet, std::move(row->point), row->surface,
                        row->velocity, row->source.circulation, row->source.circulation_direction});
                }
            }
            if (kinematics != nullptr) {
                std::ranges::sort(out.row_kinematics.values(),
                                  [&work](const auto& x, const auto& y) {
                                      work.step();
                                      if (!x || !y)
                                          reject(InvalidInput);
                                      return x->face < y->face;
                                  });
            }
            auto faces = allocate<std::optional<a::PhysicalFaceId>>(memory, out.rows.size());
            for (std::size_t i = 0; i < out.rows.size(); ++i) {
                const auto& row = out.rows.values()[i];
                if (!row)
                    reject(InvalidInput);
                const auto panel = take(contact.uvlm_quad(row->facet, remaining(work), stop));
                account(work, panel.used_steps);
                faces.values()[i] = panel.face;
            }
            std::ranges::sort(faces.values(), [&](auto left, auto right) {
                work.step();
                return left < right;
            });
            if (std::ranges::adjacent_find(faces.values(), [&](auto left, auto right) {
                    work.step();
                    return left == right;
                }) != faces.values().end())
                reject(InvalidInput);
            std::size_t bound = 0;
            const auto count = take(geometry.counts()).faces;
            for (std::size_t i = 0; i < count; ++i) {
                work.step();
                if (take(contact.face_role(i)).role == a::AeroFaceRole::Bound)
                    ++bound;
            }
            if (bound != faces.size())
                reject(InvalidInput);
        }
        for (const auto used : used_vertices.values()) {
            work.step();
            if (used == 0)
                reject(InvalidInput);
        }
        for (std::size_t i = 0; i < chart.load_edges.size(); ++i) {
            work.step();
            const auto edge = chart.load_edges[i];
            if (i != 0 && chart.load_edges[i - 1] >= edge)
                reject(InvalidInput);
            const auto source = take(contact.uvlm_load_edge(edge, remaining(work), stop));
            account(work, source.used_steps);
            if (source.edge != edge || source.trailing)
                reject(InvalidInput);
            const std::array ordinal{
                vertex_row(ids, take(geometry.owner(source.endpoints[0])), work),
                vertex_row(ids, take(geometry.owner(source.endpoints[1])), work)};
            const auto velocity = [&] {
                if (ordinal[0] != ids.size() && ordinal[1] != ids.size())
                    return midpoint(vs, ordinal, limits.maximum_midpoint_velocity_error,
                                    limits.velocity.maximum_absolute_error, work);
                const auto* first = prescribed_point(take(geometry.owner(source.endpoints[0])));
                const auto* second = prescribed_point(take(geometry.owner(source.endpoints[1])));
                if (first == nullptr || second == nullptr || first->motion != second->motion)
                    reject(InvalidInput);
                const auto& sampled = motions.values()[first->motion];
                const auto axis = [&](std::size_t k) {
                    const auto a = velocity_enclosure(sampled, first->column, k, work);
                    const auto b = velocity_enclosure(sampled, second->column, k, work);
                    return midpoint_component(a, b, format, limits.maximum_midpoint_velocity_error,
                                              work);
                };
                return NonpenetrationVector{axis(0), axis(1), axis(2)};
            };
            out.midpoints.values()[i].emplace(edge, velocity());
        }
        if (mixed != nullptr && mixed->assembly != nullptr) {
            const auto transfers = chart.topology.trailing_edges();
            if (transfers.size() != contact.trailing_edge_count())
                reject(StaleGeneration);
            out.trailing =
                allocate<std::optional<CaseTrailingEdgeMotion>>(memory, transfers.size());
            const auto velocity = [&](a::PointId id) {
                return project_vector([&](std::size_t k) { return vertex_velocity(id, k); });
            };
            for (std::size_t i = 0; i < transfers.size(); ++i) {
                work.step();
                const auto transfer = transfers[i];
                const auto edge =
                    take(contact.uvlm_load_edge(transfer.edge, remaining(work), stop));
                account(work, edge.used_steps);
                if (!edge.trailing || edge.edge != transfer.edge)
                    reject(StaleGeneration);
                auto points = edge.endpoints;
                if (transfer.wake_sign == -1)
                    std::swap(points[0], points[1]);
                else if (transfer.wake_sign != 1)
                    reject(InvalidInput);
                const auto position = [&](a::PointId id) {
                    work.step();
                    return take(geometry.point_words(id, a::Configuration::Current));
                };
                out.trailing.values()[i].emplace(
                    CaseTrailingEdgeMotion{transfer,
                                           points,
                                           {position(points[0]), position(points[1])},
                                           {velocity(points[0]), velocity(points[1])}});
            }
        }
        if (mixed != nullptr) {
            auto seconds = take(io::detail::copy_rational_words(mixed->time.time, memory, stop));
            std::optional<CaseFlowClockQuery> address;
            if (mixed->assembly != nullptr)
                address = mixed->assembly->address;
            if (kinematics != nullptr && address && address->step == 0 &&
                address->side == a::pchip::RequestedSide::Right && mixed->assembly->wake == nullptr)
                out.startup.emplace(PgStartupWords{state.context,
                                                   retain_words(state.position, memory, work),
                                                   retain_words(state.velocity, memory, work)});
            const auto source = take(take(mixed->source.source_case()).get().identity());
            out.clock.emplace(std::move(seconds), mixed->time.stamp, mixed->time.side, address,
                              source);
        }
        work.step();
        out.map = map.data_;
        out.geometry = take(geometry.identity());
        out.stamp = state.stamp;
        out.contact.emplace(std::move(contact));
        return PgAeroTrial{std::move(result)};
    }
};

core::Result<PgAeroTrial>
evaluate_pg_aero_trial(const PgAeroMap& map, const PgAeroState& state, const PgAeroChart& chart,
                       const PgAeroLimits& limits, core::Workspace& scratch,
                       a::GeometryWorkspace& coordinates, a::GlobalWorkspace& global,
                       core::ResourcePlan& memory, const std::stop_token& stop) noexcept {
    return guarded([&] {
        return PgAeroBuilder::evaluate(map, state, chart, limits, scratch, coordinates, global,
                                       memory, stop);
    });
}

core::Result<PgAeroTrial> evaluate_mixed_pg_aero_trial(
    const io::SiCase& source, const PgAeroMap& map, const PgAeroState& state,
    const PgAeroChart& chart, std::span<const PgPrescribedAeroStage> prescribed,
    CaseMotionTimeQuery time, a::pchip::CurveWorkspace& curves, const PgAeroLimits& limits,
    core::Workspace& scratch, a::GeometryWorkspace& coordinates, a::GlobalWorkspace& global,
    core::ResourcePlan& memory, const std::stop_token& stop) noexcept {
    return guarded([&] {
        if (time.order != a::pchip::JetOrder::First)
            reject(InvalidInput);
        const MixedMotion mixed{source, prescribed, time, curves};
        return PgAeroBuilder::evaluate(map, state, chart, limits, scratch, coordinates, global,
                                       memory, stop, &mixed);
    });
}

core::Result<PgAeroTrial> evaluate_case_mixed_pg_aero_trial(
    const io::SiCase& source, const PgAeroMap& map, const PgAeroState& state,
    const CaseMixedAeroAssembly& assembly, std::span<const PgPrescribedAeroStage> prescribed,
    a::pchip::CurveWorkspace& curves, const PgAeroLimits& limits, core::Workspace& scratch,
    a::GeometryWorkspace& coordinates, a::GlobalWorkspace& global, core::ResourcePlan& memory,
    const std::stop_token& stop) noexcept {
    return guarded([&] {
        const auto identity = take(take(source.source_case()).get().identity());
        if (!io::detail::same_identity(identity, assembly.clock.source) ||
            !io::detail::same_identity(identity, assembly.current_clock.source))
            reject(StaleGeneration);
        const auto time = take(evaluate_case_reference_clock(assembly.clock, assembly.current_clock,
                                                             assembly.address,
                                                             assembly.clock_limits, memory, stop));
        const auto order =
            assembly.kinematics ? assembly.kinematics->prescribed_order : a::pchip::JetOrder::First;
        if (order != a::pchip::JetOrder::First && order != a::pchip::JetOrder::Second)
            reject(InvalidInput);
        const MixedMotion mixed{source,
                                prescribed,
                                {time.address.stamp, time.seconds, order, time.address.side},
                                curves,
                                &assembly};
        return PgAeroBuilder::evaluate(map, state, assembly.chart, limits, scratch, coordinates,
                                       global, memory, stop, &mixed);
    });
}

} // namespace uvlas::coupling::detail
