#include "case_beam_step_state.hpp"

#include "io/si_case_detail.hpp"
#include "io/si_exact_words.hpp"
#include "structure/pg_reference_polynomials.hpp"

#include <algorithm>

namespace uvlas::coupling::detail {
namespace {
namespace sd = structure::detail;
using core::FailureCode;
using sd::partition_fail;
using sd::partition_take;
constexpr auto operation = core::Operation::Commit;

core::Failure failure(FailureCode code) noexcept {
    return {code, operation};
}

constexpr std::size_t physical_components = std::size_t{2} * (3 + 9 + 9 + 3 + 3);
constexpr std::size_t control_word_count = 11;
constexpr io::SchemaDimension metres{{1, 0, 0, 0}}, speed{{1, 0, -1, 0}};
constexpr io::SchemaDimension spin{{0, 0, -1, 1}}, unitless{{0, 0, 0, 0}};

template <class Field>
structure::ExactRational exact_si(const io::SiCase& source, Field field, io::SchemaDimension units,
                                  sd::ReferenceArithmetic& math) {
    math.visit(1);
    const auto recipe = partition_take(source.quantity(field)).recipe;
    if (recipe.dimensions.exponents != units.exponents || recipe.pi_power != 0)
        partition_fail(FailureCode::Unsupported);
    return partition_take(io::materialize_rational(recipe, math.leaf_limits, math.plan));
}

core::PlannedBuffer<std::byte> encode(CaseFlowClockQuery clock, std::uint64_t beam,
                                      CaseBeamMassGenerations generation,
                                      const std::array<CaseBeamPhysicalNode, 2>& ends,
                                      core::Precision representation,
                                      sd::ReferenceArithmetic& math) {
    std::array<io::detail::SiRationalWords, physical_components> encoded;
    std::size_t count{};
    auto bytes = sd::partition_mul(control_word_count + 3 * physical_components, 8);
    const auto retain = [&](const structure::ExactRational& value) {
        math.visit(1);
        auto words = partition_take(
            io::detail::copy_rational_words(value, math.plan, math.limits.cancellation));
        const auto limbs =
            sd::partition_add(words.view().numerator.size(), words.view().denominator.size());
        bytes = sd::partition_add(bytes, sd::partition_mul(limbs, 4));
        encoded[count++] = std::move(words);
    };
    const auto retain_velocity = [&](const CaseBeamPhysicalInterval& value) {
        if (value.lower != value.upper)
            partition_fail(FailureCode::PrecisionUnresolved);
        retain(value.lower);
    };
    for (const auto& endpoint : ends) {
        for (const auto& value : endpoint.pose.origin_metres)
            retain(value);
        for (const auto& value : endpoint.pose.rotation)
            retain(value);
        for (const auto& value : endpoint.anchor)
            retain(value);
        for (const auto& value : endpoint.velocity.translation_metres_per_second)
            retain_velocity(value);
        for (const auto& value : endpoint.velocity.spatial_rotation_radians_per_second)
            retain_velocity(value);
    }
    auto state =
        partition_take(math.plan.allocate<std::byte>(sd::partition_index(bytes), operation));
    std::size_t used{};
    const auto push = [&](std::uint64_t word, unsigned width) {
        for (unsigned byte = 0; byte < width; ++byte)
            state.values()[used++] = static_cast<std::byte>((word >> (8 * byte)) & 0xff);
    };
    constexpr std::uint64_t beam_state_v2 = 0x324d414542;
    for (const auto word :
         {beam_state_v2, beam, static_cast<std::uint64_t>(representation),
          generation.reference.value(), generation.chart.value(), generation.precision.value(),
          clock.stamp.issuer.value(), clock.stamp.generation.value(), clock.interval, clock.step,
          static_cast<std::uint64_t>(clock.side)})
        push(word, 8);
    for (const auto& rational : encoded) {
        const auto word = rational.view();
        push(static_cast<std::uint64_t>(static_cast<std::int64_t>(word.sign) + 1), 8);
        push(word.numerator.size(), 8);
        push(word.denominator.size(), 8);
        for (const auto limb : word.numerator)
            push(limb, 4);
        for (const auto limb : word.denominator)
            push(limb, 4);
    }
    return state;
}
} // namespace

namespace {
core::Result<std::array<CaseBeamPhysicalNode, 2>>
read_cold_beam(bool welded, const io::SiCase& source, const CaseBeamReference& owner,
               const structure::PgReferenceLimits& limits, core::ResourcePlan& plan) noexcept {
    return sd::partition_entry([&]() -> core::Result<std::array<CaseBeamPhysicalNode, 2>> {
        sd::ReferenceArithmetic math{limits, plan};
        math.admit();
        math.cancel();
        const auto& ref = partition_take(owner.view()).get();
        const auto& checked = partition_take(source.source_case()).get();
        if (!io::detail::same_identity(partition_take(checked.identity()), ref.case_source))
            partition_fail(FailureCode::StaleGeneration);
        const auto root = partition_take(checked.root());
        const auto model = root.model.record();
        const auto analysis = root.analysis.record();
        const auto* transient = std::get_if<io::schema::AnalysisTransient>(&analysis);
        if (!root.initial || !transient ||
            transient->physics.selected() !=
                decltype(transient->physics.selected())::ItemStructural ||
            (!welded && (model.beams.size() != 1 || model.joints.size() != 0)) ||
            model.shells.size() != 0 || model.aero_surfaces.size() != 0 ||
            (!welded && model.masses.size() != 0))
            partition_fail(FailureCode::Unsupported);
        const auto initial = root.initial->record();
        const auto* cold = std::get_if<io::schema::InitialCold>(&initial);
        if (!cold || cold->circulation.size() != 0)
            partition_fail(FailureCode::Unsupported);
        const auto state = cold->state.record();
        if (state.beams.size() != model.beams.size() || state.shells.size() != 0 ||
            (state.rigids.size() != 0 &&
             (!welded || state.rigids.size() != 1 || model.masses.size() != 1 ||
              !std::holds_alternative<io::schema::MassRigid>(
                  partition_take(model.masses.at(0)).record()))))
            partition_fail(FailureCode::Unsupported);
        std::optional<core::Index> selected;
        for (std::size_t i = 0; i < state.beams.size(); ++i) {
            math.visit(1);
            const auto index = sd::partition_index(i);
            if (partition_take(state.beams.at(index)).record().beam.unsigned_value() == ref.beam) {
                if (selected)
                    partition_fail(FailureCode::InvalidInput);
                selected = index;
            }
        }
        if (!selected)
            partition_fail(FailureCode::StaleGeneration);
        const auto beam = partition_take(state.beams.at(*selected)).record();

        std::array<CaseBeamPhysicalNode, 2> nodes;
        for (std::size_t n = 0; n < nodes.size(); ++n) {
            const auto frame = partition_take(beam.nodes.at(sd::partition_index(n))).record();
            auto& node = nodes[n];
            sd::BeamVector body_angular;
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto i = sd::partition_index(axis);
                node.pose.origin_metres[axis] =
                    exact_si(source, partition_take(frame.position.at(i)), metres, math);
                auto translation =
                    exact_si(source, partition_take(frame.linear_velocity.at(i)), speed, math);
                node.velocity.translation_metres_per_second[axis] = {math.copy(translation),
                                                                     std::move(translation)};
                body_angular[axis] =
                    exact_si(source, partition_take(frame.angular_velocity.at(i)), spin, math);
                const auto row = partition_take(frame.rotation.at(i));
                for (std::size_t column = 0; column < 3; ++column) {
                    const auto index = axis * 3 + column;
                    node.pose.rotation[index] =
                        exact_si(source, partition_take(row.at(sd::partition_index(column))),
                                 unitless, math);
                    node.anchor[index] = math.copy(node.pose.rotation[index]);
                }
            }
            sd::validate_frame(
                math, {node.pose.rotation, node.pose.origin_metres, ref.material_length_metres});
            for (std::size_t i = 0; i < 3; ++i) {
                structure::ExactRational angular;
                for (std::size_t j = 0; j < 3; ++j)
                    angular =
                        math.add(angular, math.mul(node.pose.rotation[3 * i + j], body_angular[j]));
                node.velocity.spatial_rotation_radians_per_second[i] = {math.copy(angular),
                                                                        std::move(angular)};
            }
        }
        return nodes;
    });
}

} // namespace
core::Result<std::array<CaseBeamPhysicalNode, 2>>
prepare_case_beam_cold_start_nodes(const io::SiCase& source, const CaseBeamReference& owner,
                                   const structure::PgReferenceLimits& limits,
                                   core::ResourcePlan& plan) noexcept {
    return read_cold_beam(false, source, owner, limits, plan);
}

core::Result<std::array<CaseBeamPhysicalNode, 2>>
prepare_case_weld_member_nodes(const io::SiCase& source, const CaseBeamReference& owner,
                               const structure::PgReferenceLimits& limits,
                               core::ResourcePlan& plan) noexcept {
    return read_cold_beam(true, source, owner, limits, plan);
}

core::Result<core::Model> prepare_case_beam_step_model(const CaseBeamReference& owner,
                                                       core::ModelGeneration generation,
                                                       core::AcceptancePlan plan,
                                                       core::ResourcePlan& resource) noexcept {
    auto view = owner.view();
    if (!view)
        return std::unexpected(view.error());
    return core::Model::create(view->get().case_source.source.digest.bytes, generation, plan,
                               resource);
}

CaseBeamAcceptedPlacement CaseBeamStepState::history() const& noexcept {
    const auto& target = placement_.target;
    const core::ParentIdentity accepted{accepted_.id(), accepted_.numerical_generation(),
                                        target.payload};
    return {{accepted, target.parent, velocity_}, placement_};
}

core::Result<CaseBeamStepTrial>
CaseBeamStepTrial::make(const core::Model& model, const CaseBeamStepState* parent, core::TrialId id,
                        core::NumericalGeneration numerical, const CaseBeamReference& owner,
                        CaseBeamMassGenerations generations, CaseFlowClockQuery clock,
                        std::array<CaseBeamPhysicalNode, 2>&& ends, core::Precision representation,
                        const structure::PgReferenceLimits& limits, core::ResourcePlan& plan,
                        bool restart, const case_clock_detail::Grid* grid) noexcept {
    return core::guard_entry(
        operation, FailureCode::InvalidInput, {}, [&]() -> core::Result<CaseBeamStepTrial> {
            try {
                sd::ReferenceArithmetic math{limits, plan};
                math.cancel();
                const auto& reference = partition_take(owner.view()).get();
                if (!std::ranges::equal(model.definition(),
                                        reference.case_source.source.digest.bytes) ||
                    !std::ranges::all_of(model.requirements(), [&](const auto& value) {
                        return value.representation == representation;
                    }))
                    partition_fail(FailureCode::StaleGeneration);
                if (parent) {
                    const auto& previous = parent->velocity().time;
                    using Side = aero::detail::pchip::RequestedSide;
                    const bool valid_step = case_beam_consecutive(grid, previous, clock);
                    const bool valid_restart = previous.side == Side::Left &&
                                               clock.interval > previous.interval &&
                                               clock.interval - previous.interval == 1 &&
                                               clock.step == 0 && clock.side == Side::Right;
                    if (!parent->accepted().active() ||
                        parent->placement().beam != reference.beam ||
                        clock.stamp != previous.stamp || !(restart ? valid_restart : valid_step))
                        partition_fail(FailureCode::StaleGeneration);
                } else if (clock.step != 0 ||
                           clock.side != aero::detail::pchip::RequestedSide::Right) {
                    partition_fail(FailureCode::InvalidInput);
                }

                math.admit(2 * physical_components);
                const auto payload =
                    encode(clock, reference.beam, generations, ends, representation, math);
                auto candidate = parent ? core::TrialState::begin(parent->accepted(), id, numerical,
                                                                  payload.values(), plan)
                                        : core::TrialState::initial(model, id, numerical,
                                                                    payload.values(), plan);
                auto trial = partition_take(std::move(candidate));
                const auto target = trial.target();
                CaseBeamCurrentPlacement placement{target,
                                                   reference.case_source,
                                                   reference.beam,
                                                   reference.section_symmetry_policy,
                                                   generations,
                                                   {},
                                                   {}};
                CaseBeamProjectedWorldVelocity velocity{
                    reference.case_source,
                    reference.beam,
                    reference.section_symmetry_policy,
                    {generations.reference, generations.precision},
                    target.model,
                    target.model_generation,
                    target.numerical_generation,
                    target.payload,
                    clock,
                    {}};
                for (std::size_t n = 0; n < ends.size(); ++n) {
                    placement.ends[n] = std::move(ends[n].pose);
                    placement.chart_anchors[n] = std::move(ends[n].anchor);
                    velocity.ends[n] = std::move(ends[n].velocity);
                }
                math.cancel();
                return CaseBeamStepTrial{std::move(trial), std::move(placement),
                                         std::move(velocity)};
            } catch (const sd::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<CaseBeamStepTrial> CaseBeamStepTrial::initial(
    const core::Model& model, core::TrialId id, core::NumericalGeneration numerical,
    const CaseBeamReference& owner, CaseBeamMassGenerations generations, CaseFlowClockQuery clock,
    std::array<CaseBeamPhysicalNode, 2>&& ends, core::Precision representation,
    const structure::PgReferenceLimits& limits, core::ResourcePlan& plan) noexcept {
    return make(model, nullptr, id, numerical, owner, generations, clock, std::move(ends),
                representation, limits, plan);
}

core::Result<CaseBeamStepTrial>
CaseBeamStepTrial::begin(const CaseBeamStepState& parent, core::TrialId id,
                         core::NumericalGeneration numerical, const CaseBeamReference& owner,
                         CaseBeamMassGenerations generations, CaseFlowClockQuery clock,
                         std::array<CaseBeamPhysicalNode, 2>&& ends, core::Precision representation,
                         const structure::PgReferenceLimits& limits, core::ResourcePlan& plan,
                         const case_clock_detail::Grid* grid) noexcept {
    return make(parent.accepted().model(), &parent, id, numerical, owner, generations, clock,
                std::move(ends), representation, limits, plan, false, grid);
}

core::Result<CaseBeamStepState>
CaseBeamStepTrial::commit_initial(const core::EvaluationReport& report, core::AcceptedStateId id,
                                  const std::stop_token& stop) & noexcept {
    if (stop.stop_requested())
        return std::unexpected(failure(FailureCode::Cancelled));
    auto packet = core::qualify(trial_, report);
    if (!packet)
        return std::unexpected(packet.error());
    auto accepted = core::commit_initial(trial_, *packet, id);
    if (!accepted)
        return std::unexpected(accepted.error());
    return CaseBeamStepState{std::move(*accepted), std::move(placement_), std::move(velocity_)};
}

core::Result<CaseBeamStepState> CaseBeamStepTrial::commit(const CaseBeamStepState& parent,
                                                          const core::EvaluationReport& report,
                                                          const std::stop_token& stop) & noexcept {
    if (stop.stop_requested())
        return std::unexpected(failure(FailureCode::Cancelled));
    auto packet = core::qualify(trial_, report);
    if (!packet)
        return std::unexpected(packet.error());
    auto accepted = core::commit(parent.accepted(), trial_, *packet);
    if (!accepted)
        return std::unexpected(accepted.error());
    return CaseBeamStepState{std::move(*accepted), std::move(placement_), std::move(velocity_)};
}

} // namespace uvlas::coupling::detail
