#include "case_beam_weld.hpp"

#include "aero/certified_trigonometry_private.hpp"
#include "case_beam_axial.hpp"
#include "case_beam_chain_reference.hpp"
#include "case_beam_newton_private.hpp"
#include "case_beam_planar.hpp"
#include "case_pg_flat_observation_fields.hpp"
#include "case_pg_interval_private.hpp"
#include "enclosed_linear_private.hpp"
#include "io/si_case_detail.hpp"
#include "structure/pg_rank_storage.hpp"

#include <algorithm>
#include <chrono>

namespace uvlas::coupling::detail {
namespace {
namespace q = structure::detail;
namespace m = aero::detail::p1;
using core::FailureCode;
using q::partition_fail;
using q::partition_index;
using q::partition_take;
using Chain = std::span<const CaseBeamWeldMember>;
struct Members {
    Chain base;
    std::span<const std::optional<CaseBeamStepTrial>> updated;
    [[nodiscard]] std::size_t size() const noexcept {
        return base.size();
    }
    [[nodiscard]] const CaseBeamStepTrial& trial(std::size_t i) const {
        if (updated.empty())
            return base[i].trial;
        const auto& held = updated[i];
        if (held)
            return *held;
        partition_fail(FailureCode::InvalidInput);
    }
};
constexpr auto operation = core::Operation::EvaluateStructure;

void require_relative(const CaseBeamReferenceEndpoint& a, const CaseBeamReferenceEndpoint& b,
                      const CaseBeamReferenceEndpoint& relative, q::ReferenceArithmetic& math) {
    for (std::size_t i = 0; i < 3; ++i) {
        const auto product = [&](const auto& vector, std::size_t offset, std::size_t stride) {
            auto sum = math.constant("0");
            for (std::size_t k = 0; k < 3; ++k)
                sum = math.add(sum, math.mul(a.rotation[3 * i + k], vector[offset + stride * k]));
            return sum;
        };
        if (math.add(a.origin_metres[i], product(relative.origin_metres, 0, 1)) !=
            b.origin_metres[i])
            partition_fail(FailureCode::InvalidInput);
        for (std::size_t j = 0; j < 3; ++j)
            if (product(relative.rotation, j, 3) != b.rotation[3 * i + j])
                partition_fail(FailureCode::InvalidInput);
    }
}

const CaseBeamReferenceData& reference(const CaseBeamWeldMember& member) {
    return partition_take(member.reference.view()).get();
}

const CaseBeamReferenceEndpoint& current(Members members, std::size_t n) {
    return members.trial(n / 2).placement().ends[n % 2];
}

void require_member(const io::schema::Model& model, const io::SchemaIdentity& source,
                    const CaseBeamReferenceData& ref, std::size_t i) {
    if (ref.beam !=
            partition_take(model.beams.at(partition_index(i))).record().id.unsigned_value() ||
        !io::detail::same_identity(source, ref.case_source))
        partition_fail(FailureCode::StaleGeneration);
}

void validate_members(Members members, const io::schema::Model& model,
                      const io::SchemaIdentity& source, std::span<CaseBeamWeldNode> nodes,
                      q::ReferenceArithmetic& math, bool allow_tip_spin = false) {
    for (std::size_t i = 0; i < members.size(); ++i) {
        math.visit(1);
        const auto& member = members.base[i];
        const auto& ref = reference(member);
        const auto& trial = members.trial(i);
        const auto& time = trial.velocity().time;
        const auto target = trial.trial().target();
        require_member(model, source, ref, i);
        if (target.parent || time.interval != 0 || time.step != 0 ||
            time.side != aero::detail::pchip::RequestedSide::Right)
            partition_fail(FailureCode::StaleGeneration);
        for (std::size_t j = 0; j < 2; ++j) {
            const auto& velocity = trial.velocity().ends[j];
            const auto moving = [](const auto& v) {
                return v.lower.sign() != 0 || v.upper.sign() != 0;
            };
            if (trial.placement().chart_anchors[j] != trial.placement().ends[j].rotation ||
                std::ranges::any_of(velocity.translation_metres_per_second, moving) ||
                (!(allow_tip_spin && i + 1 == members.size() && j == 1) &&
                 std::ranges::any_of(velocity.spatial_rotation_radians_per_second, moving)))
                partition_fail(FailureCode::Unsupported);
            const auto n = 2 * i + j;
            nodes[n].beam = ref.beam;
            nodes[n].target = target;
            nodes[n].representative = n;
        }
    }
}

const CaseBeamReferenceData& reference(const std::optional<CaseBeamReference>& member) {
    if (!member)
        partition_fail(FailureCode::StaleGeneration);
    return partition_take(member->view()).get();
}

// Case indices stay in material order. The static cut recurrence visits
// each member from the clamped side to the free side in physical order.
struct MemberOrder {
    bool reversed{};
    [[nodiscard]] std::size_t incoming() const noexcept {
        return reversed ? 1U : 0U;
    }
    [[nodiscard]] std::size_t outgoing() const noexcept {
        return reversed ? 0U : 1U;
    }
};
using Orders = std::span<const MemberOrder>;

MemberOrder order_at(Orders orders, std::size_t member) {
    return orders.empty() ? MemberOrder{} : orders[member];
}

void require_chain_topology(std::span<const CaseBeamWeldNode> nodes, Orders orders = {}) {
    std::size_t previous = 0;
    for (std::size_t i = 0; i < nodes.size() / 2; ++i) {
        const auto order = order_at(orders, i);
        const auto next = 2 * i + order.outgoing();
        if (nodes[2 * i + order.incoming()].representative != previous ||
            nodes[next].representative != next)
            partition_fail(FailureCode::Unsupported);
        previous = next;
    }
}

template <class References>
void connect(const io::SiCase& source, const io::schema::Model& model, References members,
             std::span<CaseBeamWeldNode> nodes, std::span<CaseBeamWeldEdge> edges,
             q::ReferenceArithmetic& math) {
    const auto endpoint = [&](const io::schema::Target& target, const auto& side) {
        if (!side)
            partition_fail(FailureCode::Unsupported);
        for (std::size_t i = 0; i < members.size(); ++i) {
            math.visit(1);
            if (case_beam_matches_target(target, nodes[2 * i].beam))
                return 2 * i + static_cast<std::size_t>(side->text() == "end");
        }
        partition_fail(FailureCode::InvalidInput);
    };
    const auto root = [&](std::size_t n) {
        while (nodes[n].representative != n) {
            math.visit(1);
            n = nodes[n].representative;
        }
        return n;
    };
    for (std::size_t i = 0; i < edges.size(); ++i) {
        math.visit(1);
        const auto joint = partition_take(model.joints.at(partition_index(i))).record();
        const auto* weld = std::get_if<io::schema::JointWeld>(&joint);
        if (!weld)
            partition_fail(FailureCode::Unsupported);
        const auto a = endpoint(weld->first.record(), weld->first_end);
        const auto b = endpoint(weld->second.record(), weld->second_end);
        const auto lookup = [&](std::size_t index) -> const CaseBeamReferenceData& {
            if constexpr (std::is_same_v<References, Members>)
                return reference(members.base[index / 2]);
            else
                return reference(members[index / 2]);
        };
        const auto& first = lookup(a);
        const auto& second = lookup(b);
        const auto relative = [&] {
            try {
                return case_beam_read_frame(source, weld->relative.record(),
                                            first.material_length_metres, math);
            } catch (const q::PartitionAbort& error) {
                if (error.failure.code == FailureCode::GeometryInvalid)
                    partition_fail(FailureCode::InvalidInput);
                throw;
            }
        }();
        // Each edge equals inverse(g_a)*g_b exactly, including redundant edges.
        // Products along every path telescope, hence every cycle closes.
        require_relative(first.endpoints[a % 2], second.endpoints[b % 2], relative, math);
        if constexpr (std::is_same_v<References, Members>)
            require_relative(current(members, a), current(members, b), relative, math);
        const auto u = root(a), v = root(b);
        edges[i] = {weld->id.unsigned_value(), a, b, u != v};
        nodes[std::max(u, v)].representative = std::min(u, v);
    }
    for (auto& node : nodes)
        node.representative = root(node.representative);
}

using Vector = std::array<m::Interval, 3>;

Vector cross(const Vector& a, const Vector& b, m::Work& work) {
    Vector result{};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        result[i] = m::subtract(m::multiply(a[j], b[k], work), m::multiply(a[k], b[j], work), work);
    }
    return result;
}

struct EndpointMap {
    Vector arm{};
    std::array<m::Interval, 9> rotation{};

    EndpointMap(const CaseBeamReferenceEndpoint& pose, const CaseBeamReferenceEndpoint& origin,
                std::uint64_t bits, m::Work& work) {
        const auto from = [&](const auto& x) { return case_pg_intervals::rational(x, bits, work); };
        for (std::size_t i = 0; i < 3; ++i)
            arm[i] = m::subtract(from(pose.origin_metres[i]), from(origin.origin_metres[i]), work);
        std::ranges::transform(pose.rotation, rotation.begin(), from);
    }

    // x_i = x + u + Exp(w) r_i and R_i(w) = Exp(w) R_i.
    void lift(const CaseBeamWeldStep& step, std::span<m::Interval, 6> local, m::Work& work) const {
        const auto motion = cross(step.rotation_radians, arm, work);
        for (std::size_t i = 0; i < 3; ++i) {
            local[i] = m::add(step.translation_metres[i], motion[i], work);
            for (std::size_t j = 0; j < 3; ++j)
                local[3 + i] =
                    m::add(local[3 + i],
                           m::multiply(rotation[3 * j + i], step.rotation_radians[j], work), work);
        }
    }

    // Virtual work under a common world twist at the representative. At the
    // current anchor the right-chart moment is conjugate to body rotation.
    template <class Row>
    void transport(const CaseBeamMassRow& row, Row& result, m::Work& work) const {
        auto moment = cross(arm, row.world_newtons, work);
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j)
                moment[i] = m::add(
                    moment[i],
                    m::multiply(rotation[3 * i + j], row.right_chart_newton_metres[j], work), work);
            result.moment_newton_metres[i] =
                m::add(result.moment_newton_metres[i], moment[i], work);
            result.force_newtons[i] = m::add(result.force_newtons[i], row.world_newtons[i], work);
        }
    }

    void differentiate(const CaseBeamMassRow& row, const CaseBeamMassRow& derivative,
                       const Vector& w, CaseBeamWeldTangent& result, m::Work& work) const {
        transport(derivative, result, work);
        // Contract F with D² Exp(0)[w,v] r. A body rotation increment
        // is exactly R_i^T w, so its second derivative vanishes.
        const auto& force = row.world_newtons;
        const auto moving = cross(cross(w, arm, work), force, work);
        const auto chart = cross(w, cross(arm, force, work), work);
        for (std::size_t i = 0; i < 3; ++i) {
            const auto extra = m::subtract(moving[i], m::scale(chart[i], -1), work);
            result.moment_newton_metres[i] = m::add(result.moment_newton_metres[i], extra, work);
        }
    }
};

void validate_seed(std::span<const CaseBeamWeldStep> seed, std::span<CaseBeamWeldNode> nodes,
                   m::Work& work) {
    if (seed.empty())
        return;
    if (seed.size() != nodes.size())
        partition_fail(FailureCode::InvalidInput);
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        work.step();
        if (nodes[i].target != seed[i].target)
            partition_fail(FailureCode::StaleGeneration);
        const bool root = nodes[i].representative == i;
        const auto valid = [&](const m::Interval& x) {
            const auto bound = [&](const m::Bound& v) {
                const auto bits = m::bits(v.mantissa);
                return (root || bits == 0) &&
                       (bits <= 256 ||
                        (bits == 257 && m::magnitude(v.mantissa) == (m::Integer{1} << 256)));
            };
            return bound(x.lower) && bound(x.upper) && m::compare(x.lower, x.upper) <= 0;
        };
        if (!std::ranges::all_of(seed[i].translation_metres, valid) ||
            !std::ranges::all_of(seed[i].rotation_radians, valid))
            partition_fail(FailureCode::InvalidInput);
        if (root)
            nodes[i].tangent.emplace();
    }
}

core::Result<CaseBeamWeldAssembly>
assemble(const io::SiCase& source, Members members, CaseBeamMassGenerations generations,
         const case_clock_detail::Grid& clock, const CaseFlowClockLimits& clock_limits,
         const q::BeamLogPrecision& log, const structure::PgReferenceLimits& geometry,
         const CaseBeamMassLimits& limits, CaseBeamInertiaWorkspace& workspace,
         core::ResourcePlan& plan, std::span<const CaseBeamWeldStep> seed, bool clamped,
         Orders orders = {}) noexcept {
    auto result = q::partition_entry([&]() -> core::Result<CaseBeamWeldAssembly> {
        q::ReferenceArithmetic math{geometry, plan};
        math.admit(512);
        const auto& input = partition_take(source.source_case()).get();
        const auto model = partition_take(input.root()).model.record();
        if (model.shells.size() || model.supports.size() != (clamped ? 1U : 0U) ||
            model.aero_surfaces.size() || model.masses.size())
            partition_fail(FailureCode::Unsupported);
        if (members.base.empty() || members.size() != model.beams.size())
            partition_fail(FailureCode::InvalidInput);
        auto nodes = partition_take(plan.allocate<CaseBeamWeldNode>(
            partition_index(q::partition_mul(2, members.size())), operation));
        auto edges = partition_take(
            plan.allocate<CaseBeamWeldEdge>(partition_index(model.joints.size()), operation));
        validate_members(members, model, partition_take(input.identity()), nodes.values(), math);
        connect(source, model, members, nodes.values(), edges.values(), math);
        if (clamped) {
            // The cut recurrence is valid only for this exact weld topology.
            // Coincident coordinates do not establish a connection.
            require_chain_topology(nodes.values(), orders);
        }
        const auto graph = math.info();
        m::Work work{0, limits.maximum_scalar_work, limits.cancellation};
        try {
            validate_seed(seed, nodes.values(), work);
            for (std::size_t i = 0; i < members.size(); ++i) {
                work.step();
                const auto& member = members.base[i];
                const auto& trial = members.trial(i);
                const auto map = [&](std::size_t j) {
                    const auto root = nodes.values()[2 * i + j].representative;
                    return EndpointMap{trial.placement().ends[j], current(members, root),
                                       geometry.algebra.maximum_value_bits, work};
                };
                const std::array maps{map(0), map(1)};
                std::array<BeamMassInterval, 12> direction{};
                if (!seed.empty()) {
                    for (std::size_t j = 0; j < 2; ++j)
                        maps[j].lift(seed[nodes.values()[2 * i + j].representative],
                                     std::span<BeamMassInterval, 6>{direction.data() + 6 * j, 6},
                                     work);
                }
                auto local = limits;
                local.maximum_scalar_work -= work.used;
                const auto response = partition_take(CaseBeamInertiaNewton::evaluate_initial(
                    source, member.reference, member.law, trial.placement(), generations, clock,
                    trial.trial(), trial.velocity(), {}, clock_limits, log, geometry, local,
                    workspace, plan, nullptr, nullptr, seed.empty() ? nullptr : &direction));
                if (response.used_work > local.maximum_scalar_work)
                    partition_fail(FailureCode::ResourceExceeded);
                work.used += response.used_work;
                if (clamped && i == 0) {
                    const auto support = response.constraints.rows.values();
                    if (support.size() != 6)
                        partition_fail(FailureCode::Unsupported);
                    for (const auto& row : support) {
                        if (row.endpoint != 0 || !m::exact_zero(row.position) ||
                            !m::exact_zero(row.velocity))
                            partition_fail(FailureCode::Unsupported);
                    }
                }
                for (std::size_t j = 0; j < 2; ++j) {
                    auto& node = nodes.values()[2 * i + j];
                    node.original = response.residual_at_zero_acceleration[j];
                    auto& root = nodes.values()[node.representative];
                    maps[j].transport(node.original, root, work);
                    if (root.tangent)
                        maps[j].differentiate(node.original, (*response.stationary_tangent)[j],
                                              seed[node.representative].rotation_radians,
                                              *root.tangent, work);
                }
            }
        } catch (const m::ArithmeticFailure& failure) {
            partition_fail(failure.code);
        }
        return CaseBeamWeldAssembly{std::move(nodes), std::move(edges), graph, work.used};
    });
    if (!result)
        result.error().operation = operation;
    return result;
}
} // namespace

core::Result<CaseBeamWeldAssembly> evaluate_case_beam_welds(
    const io::SiCase& source, Chain members, CaseBeamMassGenerations generations,
    const case_clock_detail::Grid& clock, const CaseFlowClockLimits& clock_limits,
    const q::BeamLogPrecision& log, const structure::PgReferenceLimits& geometry,
    const CaseBeamMassLimits& limits, CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan,
    std::span<const CaseBeamWeldStep> seed) noexcept {
    return assemble(source, {members, {}}, generations, clock, clock_limits, log, geometry, limits,
                    workspace, plan, seed, false);
}
namespace {
using R = structure::ExactRational;

template <class Field>
R quantity(const io::SiCase& source, Field field, io::SchemaDimension expected,
           q::ReferenceArithmetic& math) {
    math.charge();
    const auto recipe = partition_take(source.quantity(field)).recipe;
    if (recipe.dimensions.exponents != expected.exponents || recipe.pi_power != 0)
        partition_fail(FailureCode::Unsupported);
    return partition_take(io::materialize_rational(recipe, math.leaf_limits, math.plan));
}

// Only a straight, initially unstrained prismatic member has the selected
// invariant subspace. The stiffness may vary from member to member.
void require_uncoupled_reference(std::size_t diagonal, const CaseBeamReferenceData& ref,
                                 const q::BeamMatrix3& axes, q::ReferenceArithmetic& math) {
    const auto& stiffness = ref.section.stiffness;
    if (stiffness[7 * diagonal].times_pi || stiffness[7 * diagonal].rational.sign() <= 0 ||
        std::ranges::any_of(ref.initial_strain, [](const auto& v) { return v.sign() != 0; }))
        partition_fail(FailureCode::Unsupported);
    for (std::size_t i = 0; i < 6; ++i)
        if (i != diagonal && (stiffness[6 * diagonal + i].rational.sign() != 0 ||
                              stiffness[6 * i + diagonal].rational.sign() != 0))
            partition_fail(FailureCode::Unsupported);
    if (ref.endpoints[0].rotation != axes || ref.endpoints[1].rotation != axes)
        partition_fail(FailureCode::Unsupported);
    const auto length = math.mul(ref.material_length_metres, ref.arc_scale);
    for (std::size_t k = 0; k < 3; ++k)
        if (math.add(ref.endpoints[0].origin_metres[k], math.mul(axes[3 * k], length)) !=
            ref.endpoints[1].origin_metres[k])
            partition_fail(FailureCode::Unsupported);
}

void require_uncoupled(std::size_t diagonal, const CaseBeamWeldMember& member,
                       const q::BeamMatrix3& axes, q::ReferenceArithmetic& math) {
    const auto& ref = reference(member);
    require_uncoupled_reference(diagonal, ref, axes, math);
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& pose = member.trial.placement().ends[i];
        if (pose.rotation != axes || pose.origin_metres != ref.endpoints[i].origin_metres)
            partition_fail(FailureCode::Unsupported);
    }
}

template <class References>
void gather_loads(const io::SiCase& source, CaseBeamLoadList list, References chain,
                  std::optional<std::size_t> owner, const q::BeamMatrix3& axes, std::span<R> loads,
                  std::optional<std::size_t>& mode, std::span<R> derivatives,
                  q::ReferenceArithmetic& math, Orders orders = {}) {
    for (std::size_t j = 0; j < list.size(); ++j) {
        math.visit(1);
        const auto item = partition_take(list.at(partition_index(j))).record();
        const auto* force = std::get_if<io::schema::LoadPointForce>(&item);
        const auto* couple = std::get_if<io::schema::LoadCouple>(&item);
        const bool follower = force && !derivatives.empty() && force->frame.text() == "body";
        if (!follower && ((!force && !couple) ||
                          (force ? force->frame.text() : couple->frame.text()) != "world"))
            partition_fail(FailureCode::Unsupported);
        const auto series = force ? force->series.record() : couple->series.record();
        const auto* constant = std::get_if<io::schema::TimeSeriesConstant>(&series);
        if (!constant)
            partition_fail(FailureCode::Unsupported);
        const auto point = force ? force->target.record() : couple->target.record();
        // A beam-local load must name its owner. The index may advance to
        // the next cut only after this identity check.
        std::size_t index = owner.value_or(0);
        const auto last = owner ? index + 1 : chain.size();
        for (; index < last; ++index) {
            math.visit(1);
            if (case_beam_matches_target(point.target.record(), reference(chain[index]).beam))
                break;
        }
        if (index == last)
            partition_fail(FailureCode::InvalidInput);
        if (point.side.text() != "interior" ||
            partition_take(point.coordinates.at(1)).number().sign != 0 ||
            partition_take(point.coordinates.at(2)).number().sign != 0)
            partition_fail(FailureCode::Unsupported);
        const auto s =
            quantity(source, partition_take(point.coordinates.at(0)), {{1, 0, 0, 0}}, math);
        const bool at_end = s == reference(chain[index]).material_length_metres;
        if (!at_end && s.sign() != 0)
            partition_fail(FailureCode::Unsupported);
        if (order_at(orders, index).outgoing() == (at_end ? 1U : 0U))
            ++index;
        q::BeamVector value{};
        const auto units =
            force ? io::SchemaDimension{{1, 1, -2, 0}} : io::SchemaDimension{{2, 1, -2, 0}};
        for (std::size_t k = 0; k < 3; ++k)
            value[k] = quantity(source, partition_take(constant->value.at(partition_index(k))),
                                units, math);
        if (follower) {
            // The solved equilibrium is a pure extension in the common
            // section frame. Store the applied force, not the cut force.
            if (value[1].sign() || value[2].sign() || (mode && *mode != 0))
                partition_fail(FailureCode::Unsupported);
            mode = 0;
            derivatives[index] = math.add(derivatives[index], value[0]);
            loads[index] = math.add(loads[index], value[0]);
            continue;
        }
        for (std::size_t axis = 0; axis < 3; ++axis) {
            R component;
            for (std::size_t k = 0; k < 3; ++k)
                component = math.add(component, math.mul(axes[3 * k + axis], value[k]));
            if (component.sign() == 0)
                continue;
            const auto direction = force ? axis : 3 + axis;
            if ((couple && axis == 0) || (mode && *mode != direction))
                partition_fail(FailureCode::Unsupported);
            mode = direction;
            if (couple && !derivatives.empty())
                derivatives[index] = math.add(derivatives[index], component);
            loads[index] = math.add(loads[index], component);
        }
    }
}

CaseBeamStepTrial shifted(const CaseBeamWeldMember& member, MemberOrder order,
                          const q::BeamMatrix3& axes, const R& left, const R& right,
                          CaseBeamMassGenerations generations, core::TrialId id,
                          std::span<CaseBeamWeldStep> step, q::ReferenceArithmetic& math,
                          m::Work& work) {
    const auto& ref = reference(member);
    std::array<CaseBeamPhysicalNode, 2> nodes{};
    for (std::size_t n = 0; n < 2; ++n) {
        auto& node = nodes[n];
        const auto& end = ref.endpoints[n];
        step[n].target = member.trial.placement().target;
        for (std::size_t k = 0; k < 9; ++k) {
            node.pose.rotation[k] = math.copy(end.rotation[k]);
            node.anchor[k] = math.copy(end.rotation[k]);
        }
        for (std::size_t k = 0; k < 3; ++k) {
            const auto delta = math.mul(n == order.incoming() ? left : right, axes[3 * k]);
            node.pose.origin_metres[k] = math.add(end.origin_metres[k], delta);
            if (n == order.outgoing())
                step[n].translation_metres[k] = case_pg_intervals::rational(
                    delta, math.limits.algebra.maximum_value_bits, work);
        }
    }
    const auto& model = member.trial.trial().model();
    const auto generation = member.trial.placement().target.numerical_generation.value();
    return partition_take(CaseBeamStepTrial::initial(
        model, id, core::NumericalGeneration{q::partition_add(generation, 1)}, member.reference,
        generations, member.trial.velocity().time, std::move(nodes),
        model.requirements().front().representation, math.limits, math.plan));
}

// For a pure bending cut, Gamma is unchanged and kappa = M / EI.
// Accumulate exact rational rigid transforms. The Cayley parameter is only
// a candidate: re-evaluate the original SE(3) balances before returning it.
struct BendState {
    R angle, linear_transverse, moment;
    const CaseBeamReferenceEndpoint* last{};
    MemberOrder previous{};
};

R candidate(const m::Interval& x, q::ReferenceArithmetic& math) {
    constexpr int digits = 144;
    math.charge();
    return q::rank_materialize_dyadic(m::at_power(x.lower, -digits, false), digits,
                                      math.leaf_limits, math.plan);
}

CaseBeamStepTrial bent(const CaseBeamWeldMember& member, MemberOrder order,
                       const q::BeamMatrix3& basis, std::size_t axis, const R& moment,
                       const beam_planar::Row* transverse_load, BendState& state,
                       CaseBeamMassGenerations generations, core::TrialId id,
                       std::span<CaseBeamWeldStep> step, q::ReferenceArithmetic& math,
                       m::Work& work) {
    const auto& ref = reference(member);
    const auto& left = state.last ? *state.last : ref.endpoints[0];
    const auto transverse = 3 - axis;
    const auto oriented = [&](const R& x) { return axis == 1 ? math.sub(R{}, x) : math.copy(x); };
    const auto from = [&](const R& x) {
        return case_pg_intervals::rational(x, math.limits.algebra.maximum_value_bits, work);
    };
    const auto curvature = math.div(moment, ref.section.stiffness[7 * (3 + axis)].rational);
    const auto theta = math.mul(curvature, ref.material_length_metres);
    const auto length = math.mul(ref.material_length_metres, ref.arc_scale);
    const auto average = math.add(state.angle, math.div(theta, math.constant("2")));
    const auto pi = m::pi_constant(work);
    state.linear_transverse =
        math.add(state.linear_transverse, oriented(math.mul(length, average)));
    state.angle = math.add(state.angle, theta);
    m::Interval along, offset, angle;
    if (transverse_load) {
        along = transverse_load->along;
        offset = axis == 1 ? m::negate(transverse_load->lateral, work) : transverse_load->lateral;
        angle = axis == 1 ? m::negate(transverse_load->angle, work) : transverse_load->angle;
        const auto& shear = ref.section.stiffness[7 * transverse].rational;
        state.linear_transverse =
            math.add(state.linear_transverse,
                     math.div(math.mul(ref.material_length_metres, transverse_load->cut), shear));
    } else {
        const auto phase = from(theta);

        const auto bound = m::subtract(pi, m::divide(m::integer(1), m::integer(10000), work), work);
        if (m::compare(m::absolute(phase).upper, bound.lower) >= 0)
            partition_fail(FailureCode::ChartSingular);

        // The end-to-end chord is tangent to the circular arc at its midpoint.
        // Use sinc(theta/2), avoiding cancellation in 1-cos(theta).
        const auto half = m::scale(phase, -1);
        const auto sinc =
            theta.sign() == 0
                ? m::integer(1)
                : m::divide(m::sine_cosine(half, m::PhaseUnits::Radians, pi, work).sine, half,
                            work);
        const auto chord = m::multiply(from(length), sinc, work);
        const auto middle = m::sine_cosine(from(average), m::PhaseUnits::Radians, pi, work);
        along = m::multiply(chord, middle.cosine, work);
        offset = m::multiply(chord, middle.sine, work);

        angle = from(state.angle);
    }
    // Use the same 144 fractional bits as the beam balance evaluator.
    // Form each rotation directly from the accumulated angle. Choosing
    // tan or cot avoids a singular coordinate when the full arc crosses pi.
    const auto end = m::sine_cosine(m::scale(angle, -1), m::PhaseUnits::Radians, pi, work);
    const bool invert = m::compare(m::absolute(end.sine).lower, m::absolute(end.cosine).lower) > 0;
    const auto u = candidate(invert ? m::divide(end.cosine, end.sine, work)
                                    : m::divide(end.sine, end.cosine, work),
                             math);
    const auto square = math.mul(u, u), one = math.constant("1");
    const auto den = math.add(one, square);
    const auto cosine = math.div(invert ? math.sub(square, one) : math.sub(one, square), den);
    const auto sine = oriented(math.div(math.add(u, u), den));
    std::array<CaseBeamPhysicalNode, 2> nodes{};
    auto& right = nodes[order.outgoing()].pose;
    for (std::size_t k = 0; k < 3; ++k) {
        const auto& x = basis[3 * k];
        const auto& y = basis[3 * k + transverse];
        nodes[order.incoming()].pose.origin_metres[k] = math.copy(left.origin_metres[k]);
        const auto delta =
            m::add(m::multiply(from(x), along, work),
                   m::multiply(from(y), axis == 1 ? m::negate(offset, work) : offset, work), work);
        const auto displacement = candidate(delta, math);
        if (transverse_load)
            state.moment =
                math.add(state.moment, math.mul(transverse_load->cut, math.mul(x, displacement)));
        right.origin_metres[k] = math.add(left.origin_metres[k], displacement);
        right.rotation[3 * k] = math.add(math.mul(x, cosine), math.mul(y, sine));
        right.rotation[3 * k + transverse] = math.sub(math.mul(y, cosine), math.mul(x, sine));
        right.rotation[3 * k + axis] = math.copy(basis[3 * k + axis]);
        step[order.outgoing()].rotation_radians[k] =
            from(math.mul(state.angle, basis[3 * k + axis]));
        step[order.outgoing()].translation_metres[k] =
            from(math.mul(state.linear_transverse, basis[3 * k + transverse]));
    }
    for (std::size_t k = 0; k < 9; ++k) {
        // The incoming material frame carries the previous half-turn.
        // Convert both ends to this member's material frame before anchoring.
        auto& incoming = nodes[order.incoming()];
        incoming.pose.rotation[k] = (state.previous.reversed != order.reversed && k % 3 != 2)
                                        ? math.sub(R{}, left.rotation[k])
                                        : math.copy(left.rotation[k]);
        if (order.reversed && k % 3 != 2)
            right.rotation[k] = math.sub(R{}, right.rotation[k]);
        incoming.anchor[k] = math.copy(incoming.pose.rotation[k]);
        nodes[order.outgoing()].anchor[k] = math.copy(right.rotation[k]);
    }
    for (auto& item : step)
        item.target = member.trial.placement().target;
    const auto& model = member.trial.trial().model();
    const auto generation = member.trial.placement().target.numerical_generation.value();
    return partition_take(CaseBeamStepTrial::initial(
        model, id, core::NumericalGeneration{q::partition_add(generation, 1)}, member.reference,
        generations, member.trial.velocity().time, std::move(nodes),
        model.requirements().front().representation, math.limits, math.plan));
}

void verify_equilibrium(const io::SiCase& source, const io::schema::Case& root,
                        const CaseBeamChainEquilibrium& result, const q::BeamVector& linear_moment,
                        q::ReferenceArithmetic& math, m::Work& work) {
    const auto from = [&](const R& x) {
        return case_pg_intervals::rational(x, math.limits.algebra.maximum_value_bits, work);
    };
    const auto tolerance =
        from(quantity(source, root.numerics.record().newton.record().absolute, {}, math));
    const auto cap = enclosed_linear::finite_word(case_beam_force_balance_fraction);
    const auto lower = m::compare(cap.lower, tolerance.lower) < 0 ? cap.lower : tolerance.lower;
    const auto nodes = result.equilibrium.nodes.values();
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        const auto& final = nodes[i];
        const auto& initial = result.linearization.nodes.values()[i];
        if (i != final.representative)
            continue;
        if (!initial.tangent)
            partition_fail(FailureCode::InvalidInput);
        const auto scales = case_beam_force_scales(source, root, final.beam, math, work);
        for (std::size_t k = 0; k < 3; ++k) {
            const auto check = [&](const auto& x, std::size_t row) {
                const auto ceiling = m::multiply(scales[row], {lower, lower}, work);
                if (m::compare(m::absolute(x).upper, ceiling.lower) > 0)
                    partition_fail(FailureCode::NonlinearUnconverged);
            };
            const auto target = i == 0 ? from(result.reaction_newtons[k]) : m::integer(0);
            check(m::subtract(final.force_newtons[k], target, work), k);
            const auto couple = i == 0 ? from(result.reaction_newton_metres[k]) : m::integer(0);
            check(m::subtract(final.moment_newton_metres[k], couple, work), k + 3);
            check(m::subtract(
                      m::add(initial.force_newtons[k], initial.tangent->force_newtons[k], work),
                      target, work),
                  k);
            check(m::subtract(m::add(initial.moment_newton_metres[k],
                                     initial.tangent->moment_newton_metres[k], work),
                              i == 0 ? from(linear_moment[k]) : m::integer(0), work),
                  k + 3);
        }
    }
}
} // namespace
core::Result<CaseBeamChainReference> prepare_case_beam_chain_reference(
    const io::SiCase& source, const CaseNastranReferenceInputs* imported,
    const structure::PgReferenceLimits& limits, core::ResourcePlan& plan) noexcept {
    constexpr auto prepare = core::Operation::PrepareModel;
    return q::partition_entry([&]() -> core::Result<CaseBeamChainReference> {
        q::ReferenceArithmetic math{limits, plan};
        math.cancel();
        math.admit(512);
        const auto root = partition_take(partition_take(source.source_case()).get().root());
        const auto model = root.model.record();
        const auto analysis = root.analysis.record();
        const auto* statics = std::get_if<io::schema::AnalysisStatic>(&analysis);
        const auto count = model.beams.size();
        if (!statics || statics->physics.text() != "structural" || root.initial || root.restart ||
            !std::holds_alternative<io::schema::BranchSeedReference>(
                statics->branch.record().seed.record()) ||
            !std::holds_alternative<io::schema::ContinuationFixed>(
                statics->branch.record().continuation.record()) ||
            !std::holds_alternative<io::schema::WakeNone>(statics->wake.record()) || !count ||
            model.supports.size() != 1 || model.shells.size() || model.aero_surfaces.size() ||
            model.masses.size() || model.geometry.size() != (imported ? 1U : 0U))
            partition_fail(FailureCode::Unsupported);
        if (plan.byte_limit() > root.resources.record().maximum_memory_bytes.unsigned_value())
            partition_fail(FailureCode::ResourceExceeded);
        CaseBeamChainReference result{
            partition_take(
                plan.allocate<std::optional<CaseBeamReference>>(partition_index(count), prepare)),
            partition_take(plan.allocate<R>(partition_index(q::partition_add(count, 1)), prepare)),
            {}};
        auto nodes = partition_take(
            plan.allocate<CaseBeamWeldNode>(partition_index(q::partition_mul(2, count)), prepare));
        auto edges = partition_take(
            plan.allocate<CaseBeamWeldEdge>(partition_index(model.joints.size()), prepare));
        const auto chain = result.members.values();
        for (std::size_t i = 0; i < count; ++i) {
            math.visit(1);
            const auto id =
                partition_take(model.beams.at(partition_index(i))).record().id.unsigned_value();
            chain[i].emplace(partition_take(prepare_case_beam_reference_input(
                source, id, q::BeamSectionSymmetry::Exact, limits, plan, imported)));
            const auto& member = reference(chain[i]);
            require_uncoupled_reference(0, member, reference(chain.front()).endpoints[0].rotation,
                                        math);
            // The interval algorithm requires positive bounds. For straight beams the
            // acceptance test below is stricter: all six components must be exact.
            const auto bound = math.constant("1");
            const auto log = partition_take(
                qualify_case_beam_reference_log(*chain[i], {bound, bound}, limits, plan));
            for (std::size_t j = 0; j < 3; ++j) {
                const auto& translation = log.translation_metres[j];
                const auto& rotation = log.rotation_radians[j];
                if (translation.lower != translation.upper || rotation.lower.sign() ||
                    rotation.upper.sign() ||
                    (j == 0 ? translation.lower != member.material_length_metres
                            : translation.lower.sign() != 0))
                    partition_fail(FailureCode::PrecisionUnresolved);
            }
            for (std::size_t j = 0; j < 2; ++j) {
                auto& node = nodes.values()[2 * i + j];
                node.beam = id;
                node.representative = 2 * i + j;
            }
            if (i > 0 && reference(chain[i - 1]).endpoints[1].origin_metres !=
                             member.endpoints[0].origin_metres)
                partition_fail(FailureCode::InvalidInput);
        }
        const auto& first = reference(chain.front());
        const auto support = partition_take(model.supports.at(0)).record();
        const auto* fixed = std::get_if<io::schema::SupportConstraint>(&support);
        if (!fixed || !case_beam_matches_target(fixed->target.record().target.record(), first.beam))
            partition_fail(FailureCode::Unsupported);
        const auto selection = case_beam_fixed_support_selection(source, *fixed, first, math);
        const auto motion = fixed->motion.record();
        if (selection.size != 6 || selection.endpoint != 0 || motion.events.size())
            partition_fail(FailureCode::Unsupported);
        const auto origin = case_beam_read_frame(source, motion.origin.record(),
                                                 first.material_length_metres, math);
        const auto translation =
            std::get<io::schema::TimeSeriesConstant>(motion.translation.record());
        if (origin.rotation != first.endpoints[0].rotation ||
            origin.origin_metres != first.endpoints[0].origin_metres)
            partition_fail(FailureCode::InvalidInput);
        for (core::Index i = 0; i < 3; ++i)
            if (partition_take(translation.value.at(i)).number().sign != 0)
                partition_fail(FailureCode::Unsupported);
        // Union roots are the six independent endpoint coordinates. A legitimate
        // serial chain leaves count free representatives after applying the clamp.
        connect(source, model, chain, nodes.values(), edges.values(), math);
        require_chain_topology(nodes.values());
        const auto& axes = first.endpoints[0].rotation;
        std::optional<std::size_t> mode;
        gather_loads(source, case_beam_analysis_loads(root), chain, std::nullopt, axes,
                     result.axial_loads.values(), mode, {}, math);
        for (std::size_t i = 0; i < count; ++i) {
            math.visit(1);
            const auto member = partition_take(model.beams.at(partition_index(i))).record();
            gather_loads(source, member.loads, chain, i, axes, result.axial_loads.values(), mode,
                         {}, math);
        }
        if (mode.value_or(0) != 0)
            partition_fail(FailureCode::Unsupported);
        // FD-09: qualify every declared frame at preparation, including
        // observations omitted from this output selection. Keep the same
        // exact axes for the equilibrium sample.
        const auto observations = root.observations;
        for (std::size_t i = 0; i < observations.size(); ++i) {
            math.visit(1);
            const auto item = partition_take(observations.at(partition_index(i))).record();
            const auto basis = std::visit([](const auto& row) { return row.basis.record(); }, item);
            if (!std::holds_alternative<io::schema::BasisExplicit>(basis))
                continue;
            if (result.observation_axes.size() == 0)
                result.observation_axes =
                    partition_take(plan.allocate<core::PlannedBuffer<FlatObservationAxes>>(
                        partition_index(observations.size()), prepare));
            math.reserve_nested_rationals(math.leaf_limits, 9);
            result.observation_axes.values()[i] = read_flat_observation_axes(source, basis, math);
        }
        math.cancel();
        return result;
    });
}

namespace {
struct EndLoads {
    core::PlannedBuffer<R> values;
    std::optional<std::size_t> moment_axis;
};
core::Result<CaseBeamChainEquilibrium>
solve_chain(const io::SiCase& source, Chain chain, CaseBeamMassGenerations generations,
            const case_clock_detail::Grid& clock, const CaseFlowClockLimits& clock_limits,
            const q::BeamLogPrecision& log, const structure::PgReferenceLimits& geometry,
            const CaseBeamMassLimits& limits, CaseBeamInertiaWorkspace& workspace,
            core::ResourcePlan& plan, EndLoads* end_loads) noexcept {
    auto result = q::partition_entry([&]() -> core::Result<CaseBeamChainEquilibrium> {
        const auto start = std::chrono::steady_clock::now();
        q::ReferenceArithmetic math{geometry, plan};
        math.admit(512);
        const auto& input = partition_take(source.source_case()).get();
        const auto root = partition_take(input.root());
        const auto model = root.model.record();
        const auto resources = root.resources.record();
        if (plan.byte_limit() > resources.maximum_memory_bytes.unsigned_value())
            partition_fail(FailureCode::ResourceExceeded);
        if (geometry.cancellation != limits.cancellation)
            partition_fail(FailureCode::StaleGeneration);
        if (chain.empty() || model.beams.size() != chain.size())
            partition_fail(FailureCode::InvalidInput);
        // Validate Case order before interpreting member-local loads or supports.
        const auto identity = partition_take(input.identity());
        for (std::size_t i = 0; i < chain.size(); ++i) {
            math.visit(1);
            require_member(model, identity, reference(chain[i]), i);
        }
        if (model.supports.size() != 1)
            partition_fail(FailureCode::Unsupported);
        const auto support = partition_take(model.supports.at(0)).record();
        const auto* fixed = std::get_if<io::schema::SupportConstraint>(&support);
        if (!fixed || fixed->components.size() != 6 ||
            !case_beam_matches_target(fixed->target.record().target.record(),
                                      reference(chain.front()).beam))
            partition_fail(FailureCode::Unsupported);
        if (model.joints.size() < chain.size() - 1)
            partition_fail(FailureCode::Unsupported);
        const auto& axes = reference(chain.front()).endpoints[0].rotation;
        core::PlannedBuffer<MemberOrder> order_storage;
        for (std::size_t i = 1; i < chain.size(); ++i) {
            math.cancel();
            const auto& local = reference(chain[i]).endpoints[0].rotation;
            if (local == axes)
                continue;
            // Only the exact proper half-turn diag(-1,-1,1) is supported.
            // Preload matrices still require forward material order.
            if (end_loads)
                partition_fail(FailureCode::Unsupported);
            for (std::size_t k = 0; k < 9; ++k) {
                if (k % 3 == 2 ? local[k] != axes[k] : math.add(local[k], axes[k]).sign() != 0)
                    partition_fail(FailureCode::Unsupported);
            }
            if (order_storage.size() == 0)
                order_storage = partition_take(
                    plan.allocate<MemberOrder>(partition_index(chain.size()), operation));
            order_storage.values()[i].reversed = true;
        }
        const Orders orders = order_storage.values();
        auto load = partition_take(
            plan.allocate<R>(partition_index(q::partition_add(chain.size(), 1)), operation));
        auto values = load.values();
        std::span<R> derivatives;
        if (end_loads) {
            end_loads->values =
                partition_take(plan.allocate<R>(partition_index(values.size()), operation));
            derivatives = end_loads->values.values();
        }
        std::optional<std::size_t> mode;
        gather_loads(source, case_beam_analysis_loads(root), chain, std::nullopt, axes, values,
                     mode, derivatives, math, orders);
        for (std::size_t i = 0; i < chain.size(); ++i) {
            math.visit(1);
            const auto member = partition_take(model.beams.at(partition_index(i))).record();
            gather_loads(source, member.loads, chain, i, axes, values, mode, derivatives, math,
                         orders);
        }
        accumulate_chain_cuts(values, math);
        // Use the same ordering as the section law: three forces, then three couples.
        const auto component = mode.value_or(0);
        if ((end_loads || !orders.empty()) && (component == 1 || component == 2))
            partition_fail(FailureCode::Unsupported);
        const auto load_axis = component % 3;
        if (end_loads && component >= 3)
            end_loads->moment_axis = load_axis;
        const bool transverse = component == 1 || component == 2;
        const auto axis = transverse ? 3 - load_axis : load_axis;
        CaseBeamChainEquilibrium out{};
        auto& reaction =
            axis == 0 || transverse ? out.reaction_newtons : out.reaction_newton_metres;
        for (std::size_t k = 0; k < 3; ++k)
            reaction[k] = math.sub(R{}, math.mul(axes[3 * k + load_axis], values[0]));
        out.trials = partition_take(plan.allocate<std::optional<CaseBeamStepTrial>>(
            partition_index(chain.size()), operation));
        auto step = partition_take(plan.allocate<CaseBeamWeldStep>(
            partition_index(q::partition_mul(2, chain.size())), operation));
        std::uint64_t id = 0;
        for (const auto& member : chain)
            id = std::max(id, member.trial.placement().target.trial.value());
        m::Work work{0, limits.maximum_scalar_work, limits.cancellation};
        try {
            const auto duration =
                quantity(source, resources.maximum_wall_seconds, {{0, 0, 1, 0}}, math);
            const auto wall =
                case_pg_intervals::rational(math.mul(duration, math.constant("1000000000")),
                                            geometry.algebra.maximum_value_bits, work);
            const auto check_time = [&] {
                math.cancel();
                const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                         std::chrono::steady_clock::now() - start)
                                         .count();
                if (m::compare(m::integer(elapsed).upper, wall.lower) >= 0)
                    partition_fail(FailureCode::ResourceExceeded);
            };
            core::PlannedBuffer<beam_planar::Row> planar;
            q::BeamVector initial_moment{};
            if (transverse) {
                planar = partition_take(
                    plan.allocate<beam_planar::Row>(partition_index(chain.size()), operation));
                const auto from = [&](const R& x) {
                    return case_pg_intervals::rational(x, geometry.algebra.maximum_value_bits,
                                                       work);
                };
                R initial;
                for (auto n = chain.size(); n > 0; --n) {
                    const auto& member = chain[n - 1];
                    const auto& ref = reference(member);
                    require_uncoupled(0, member, axes, math);
                    require_uncoupled(load_axis, member, axes, math);
                    require_uncoupled(3 + axis, member, axes, math);
                    const auto& stiffness = ref.section.stiffness;
                    auto& row = planar.values()[n - 1];
                    row.length = from(ref.material_length_metres);
                    row.scale = from(ref.arc_scale);
                    row.axial = from(stiffness[0].rational);
                    row.shear = from(stiffness[7 * load_axis].rational);
                    row.bending = from(stiffness[7 * (3 + axis)].rational);
                    row.cut = std::move(values[n]);
                    row.force = from(row.cut);
                    const auto scales =
                        case_beam_placement_scales(source, root, ref.beam, math, work);
                    const auto smallest = [&](std::size_t j) {
                        auto result_scale = scales[j];
                        for (std::size_t k = 1; k < 3; ++k)
                            if (m::compare(scales[j + k].lower, result_scale.lower) < 0)
                                result_scale = scales[j + k];
                        return result_scale;
                    };
                    row.position_scale = smallest(0);
                    row.angle_scale = smallest(3);
                    const auto arm = math.mul(ref.material_length_metres, ref.arc_scale);
                    const auto change = math.mul(arm, row.cut);
                    auto midpoint = math.add(initial, math.div(change, math.constant("2")));
                    values[n] = axis == 1 ? math.sub(R{}, midpoint) : std::move(midpoint);
                    initial = math.add(initial, change);
                }
                const auto settings = root.numerics.record().newton.record();
                const auto parameter = [&](const auto& field) {
                    return from(quantity(source, field, {}, math));
                };
                const beam_planar::Policy policy{
                    std::min(settings.maximum_iterations.unsigned_value(),
                             resources.maximum_total_iterations.unsigned_value()),
                    settings.maximum_line_searches.unsigned_value(),
                    parameter(settings.minimum_step), parameter(settings.correction)};
                check_time();
                beam_planar::Chain(planar.values(), work).run(policy);
                check_time();
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto& direction = axes[3 * k + axis];
                    initial_moment[k] = math.mul(direction, axis == 1 ? math.copy(initial)
                                                                      : math.sub(R{}, initial));
                }
            } else {
                for (std::size_t k = 0; k < 3; ++k)
                    initial_moment[k] = math.copy(out.reaction_newton_metres[k]);
            }
            R left;
            BendState bend;
            for (std::size_t i = 0; i < chain.size(); ++i) {
                math.visit(1);
                const auto& member = chain[i];
                const auto& ref = reference(member);
                const auto order = order_at(orders, i);
                if (!transverse)
                    require_uncoupled(component, member, ref.endpoints[0].rotation, math);
                if (i > 0 &&
                    reference(chain[i - 1])
                            .endpoints[order_at(orders, i - 1).outgoing()]
                            .origin_metres != ref.endpoints[order.incoming()].origin_metres)
                    partition_fail(FailureCode::Unsupported);
                if (axis != 0) {
                    id = q::partition_add(id, 1);
                    auto& trial = out.trials.values()[i];
                    trial.emplace(bent(member, order, axes, axis, values[i + 1],
                                       transverse ? &planar.values()[i] : nullptr, bend,
                                       generations, core::TrialId{id},
                                       step.values().subspan(2 * i, 2), math, work));
                    bend.last = &trial->placement().ends[order.outgoing()];
                    bend.previous = order;
                    continue;
                }
                auto right = axial_right(ref, values[i + 1], left, math);
                id = q::partition_add(id, 1);
                out.trials.values()[i].emplace(
                    shifted(member, order, axes, left, right, generations, core::TrialId{id},
                            step.values().subspan(2 * i, 2), math, work));
                left = std::move(right);
            }
            if (transverse) {
                for (std::size_t k = 0; k < 3; ++k)
                    out.reaction_newton_metres[k] =
                        math.mul(axes[3 * k + axis],
                                 axis == 1 ? math.copy(bend.moment) : math.sub(R{}, bend.moment));
            }
            const auto evaluate = [&](Members members, std::span<const CaseBeamWeldStep> seed) {
                check_time();
                auto remaining = limits;
                remaining.maximum_scalar_work -= work.used;
                auto rows = partition_take(assemble(source, members, generations, clock,
                                                    clock_limits, log, geometry, remaining,
                                                    workspace, plan, seed, true, orders));
                if (rows.scalar_work > remaining.maximum_scalar_work)
                    partition_fail(FailureCode::ResourceExceeded);
                work.used += rows.scalar_work;
                return rows;
            };
            out.linearization = evaluate({chain, {}}, step.values());
            out.equilibrium = evaluate({chain, out.trials.values()}, {});
            verify_equilibrium(source, root, out, initial_moment, math, work);
            check_time();
            out.scalar_work = work.used;
        } catch (const m::ArithmeticFailure& failure) {
            partition_fail(failure.code);
        }
        return out;
    });
    if (!result)
        result.error().operation = operation;
    return result;
}
} // namespace
core::Result<CaseBeamChainEquilibrium>
solve_case_beam_chain(const io::SiCase& source, Chain chain, CaseBeamMassGenerations generations,
                      const case_clock_detail::Grid& clock, const CaseFlowClockLimits& clock_limits,
                      const q::BeamLogPrecision& log, const structure::PgReferenceLimits& geometry,
                      const CaseBeamMassLimits& limits, CaseBeamInertiaWorkspace& workspace,
                      core::ResourcePlan& plan) noexcept {
    return solve_chain(source, chain, generations, clock, clock_limits, log, geometry, limits,
                       workspace, plan, nullptr);
}
namespace {
using I = m::Interval;

} // namespace
namespace beam_newton {
// Solve only the SPD physical mass left after exact constraint elimination.
// No normal equations, diagonal perturbation or choice of multiplier is involved.
void solve_weld_mass(std::span<I> matrix, std::span<I> rhs, m::Work& work) {
    const auto n = rhs.size();
    const auto at = [&](std::size_t i, std::size_t j) -> I& { return matrix[i * n + j]; };
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            auto& entry = at(i, j);
            const auto& other = at(j, i);
            if (m::compare(entry.lower, other.lower) < 0)
                entry.lower = other.lower;
            if (m::compare(entry.upper, other.upper) > 0)
                entry.upper = other.upper;
            if (m::compare(entry.lower, entry.upper) > 0)
                partition_fail(FailureCode::PrecisionUnresolved);
            for (std::size_t k = 0; k < j; ++k)
                entry = m::subtract(entry, m::multiply(at(i, k), at(j, k), work), work);
            if (j == i) {
                if (m::compare(entry.lower, {}) <= 0)
                    partition_fail(FailureCode::FactorizationFailed);
                entry = m::square_root(entry, work);
            } else {
                entry = m::divide(entry, at(j, j), work);
                rhs[i] = m::subtract(rhs[i], m::multiply(entry, rhs[j], work), work);
            }
        }
        rhs[i] = m::divide(rhs[i], at(i, i), work);
    }
    for (std::size_t cursor = n; cursor > 0; --cursor) {
        const auto i = cursor - 1;
        for (auto j = i + 1; j < n; ++j)
            rhs[i] = m::subtract(rhs[i], m::multiply(at(j, i), rhs[j], work), work);
        rhs[i] = m::divide(rhs[i], at(i, i), work);
    }
}

} // namespace beam_newton
namespace {
void connect_clamped(const io::SiCase& source, const io::schema::Model& model,
                     const io::SchemaIdentity& identity, Members members,
                     q::ReferenceArithmetic& math, core::ResourcePlan& plan,
                     core::PlannedBuffer<CaseBeamWeldNode>& node_storage,
                     core::PlannedBuffer<CaseBeamWeldEdge>& edge_storage, bool dynamic = false) {
    node_storage = partition_take(plan.allocate<CaseBeamWeldNode>(
        partition_index(q::partition_mul(2, members.size())), operation));
    edge_storage = partition_take(
        plan.allocate<CaseBeamWeldEdge>(partition_index(model.joints.size()), operation));
    auto nodes = node_storage.values();
    const bool allow_tip_spin =
        dynamic && model.masses.size() == 1 &&
        std::holds_alternative<io::schema::MassRigid>(partition_take(model.masses.at(0)).record());
    validate_members(members, model, identity, nodes, math, allow_tip_spin);
    connect(source, model, members, nodes, edge_storage.values(), math);
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        const auto index = i > 0 && i % 2 == 0 ? i - 1 : i;
        if (nodes[i].representative != index)
            partition_fail(FailureCode::Unsupported);
    }
}

void check_cold_member(const io::SiCase& source, const CaseBeamWeldMember& member,
                       const structure::PgReferenceLimits& geometry, core::ResourcePlan& plan) {
    const auto declared =
        partition_take(prepare_case_weld_member_nodes(source, member.reference, geometry, plan));
    const auto moving = [](const auto& v) { return v.lower.sign() != 0 || v.upper.sign() != 0; };
    for (std::size_t j = 0; j < 2; ++j) {
        const auto& pose = member.trial.placement().ends[j];
        if (declared[j].pose.origin_metres != pose.origin_metres ||
            declared[j].pose.rotation != pose.rotation ||
            std::ranges::any_of(declared[j].velocity.translation_metres_per_second, moving) ||
            !std::ranges::equal(declared[j].velocity.spatial_rotation_radians_per_second,
                                member.trial.velocity().ends[j].spatial_rotation_radians_per_second,
                                [](const auto& a, const auto& b) {
                                    return a.lower == b.lower && a.upper == b.upper;
                                }))
            partition_fail(FailureCode::StaleGeneration);
    }
}

} // namespace
namespace beam_newton {
void check_clamp(const CaseBeamFixedSupportRows& support, m::Work& work) {
    std::array<bool, 6> occupied{};
    if (support.rows.size() != 6)
        partition_fail(FailureCode::Unsupported);
    for (const auto& row : support.rows.values()) {
        if (row.endpoint != 0 || row.component >= 6 || occupied[row.component] ||
            !m::exact_zero(row.position) || !m::exact_zero(row.velocity) ||
            !m::exact_zero(row.acceleration_rhs))
            partition_fail(FailureCode::Unsupported);
        occupied[row.component] = true;
        // G a = 0 implies all six accelerations vanish if the support
        // Jacobian is invertible. Bound off-diagonal sums instead of
        // demanding a point interval for the derivative of the rotation log.
        auto outside = m::integer(0);
        for (std::size_t k = 0; k < 12; ++k) {
            if (k >= 6 && !m::exact_zero(row.chart_gradient[k]))
                partition_fail(FailureCode::Unsupported);
            if (k != row.component)
                outside = m::add(outside, m::absolute(row.chart_gradient[k]), work);
        }
        if (m::compare(m::absolute(row.chart_gradient[row.component]).lower, outside.upper) <= 0)
            partition_fail(FailureCode::RankUnresolved);
    }
}
} // namespace beam_newton

namespace {
core::PlannedBuffer<CaseBeamWeldParticle>
particle_ledger(const io::SiCase& source, const io::schema::Model& model, Chain chain,
                q::ReferenceArithmetic& math, const CaseBeamReferenceData* member = nullptr) {
    if (!model.masses.size())
        return {};
    auto result = partition_take(
        math.plan.allocate<CaseBeamWeldParticle>(partition_index(model.masses.size()), operation));
    for (std::size_t i = 0; i < result.size(); ++i) {
        math.visit(1);
        const auto item = partition_take(model.masses.at(partition_index(i))).record();
        const auto* particle = std::get_if<io::schema::MassParticle>(&item);
        if (!particle)
            partition_fail(FailureCode::Unsupported);
        const auto entry = particle->ledger.record();
        const auto* add = std::get_if<io::schema::LedgerAdd>(&entry);
        if (!add)
            partition_fail(FailureCode::Unsupported);
        const auto target = particle->target.record();
        const auto point = target.target.record();
        if (target.side.text() != "interior" || point.kind.text() != "beam")
            partition_fail(FailureCode::Unsupported);
        auto& row = result.values()[i];
        row.beam = point.id.unsigned_value();
        if (member && member->beam != row.beam)
            continue;
        row.mass_id = particle->id.unsigned_value();
        for (; row.member < chain.size(); ++row.member) {
            math.visit(1);
            if (row.beam == reference(chain[row.member]).beam)
                break;
        }
        const auto name = add->source.text();
        if ((!member && row.member == chain.size()) ||
            !case_beam_matches_target(add->owner.record(), row.beam) || name.empty() ||
            partition_take(target.coordinates.at(1)).number().sign != 0 ||
            partition_take(target.coordinates.at(2)).number().sign != 0)
            partition_fail(FailureCode::InvalidInput);
        const auto& ref = member ? *member : reference(chain[row.member]);
        row.mass_kg = quantity(source, particle->mass, {{0, 1, 0, 0}}, math);
        row.station_metres =
            quantity(source, partition_take(target.coordinates.at(0)), {{1, 0, 0, 0}}, math);
        math.charge(name.size());
        if (row.mass_kg.sign() <= 0 || row.station_metres.sign() < 0 ||
            math.compare(row.station_metres, ref.material_length_metres) > 0 ||
            std::ranges::equal(name, ref.declared_section_source.values()))
            partition_fail(FailureCode::InvalidInput);
        for (const auto& previous : result.values().first(i)) {
            math.visit(1);
            if (member && previous.beam != row.beam)
                continue;
            if (previous.beam == row.beam)
                math.charge(name.size());
            if (previous.mass_id == row.mass_id ||
                (previous.beam == row.beam && std::ranges::equal(name, previous.source.values())))
                partition_fail(FailureCode::InvalidInput);
        }
        row.source =
            partition_take(math.plan.allocate<char>(partition_index(name.size()), operation));
        std::ranges::copy(name, row.source.values().begin());
    }
    return result;
}

} // namespace

core::Result<core::PlannedBuffer<CaseBeamWeldParticle>>
case_beam_member_particles(const io::SiCase& source, const io::schema::Model& model,
                           const CaseBeamReferenceData& ref,
                           q::ReferenceArithmetic& math) noexcept {
    return q::partition_entry([&]() -> core::Result<core::PlannedBuffer<CaseBeamWeldParticle>> {
        return particle_ledger(source, model, {}, math, &ref);
    });
}

core::Result<CaseBeamWeldAcceleration> recover_case_weld_acceleration(
    const io::SiCase& source, Chain chain, CaseBeamMassGenerations generations,
    const case_clock_detail::Grid& clock, const CaseFlowClockLimits& clock_limits,
    const q::BeamLogPrecision& log, const structure::PgReferenceLimits& geometry,
    const CaseBeamMassLimits& limits, const CaseBeamInitialStateAccuracy& accuracy,
    CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan) noexcept {
    auto result = q::partition_entry([&]() -> core::Result<CaseBeamWeldAcceleration> {
        try {
            const auto start = std::chrono::steady_clock::now();
            q::ReferenceArithmetic math{geometry, plan};
            math.admit(512);
            if (geometry.cancellation != limits.cancellation)
                partition_fail(FailureCode::StaleGeneration);
            const auto& checked = partition_take(source.source_case()).get();
            const auto root = partition_take(checked.root());
            const auto model = root.model.record();
            const auto resources = root.resources.record();
            if (plan.byte_limit() > resources.maximum_memory_bytes.unsigned_value())
                partition_fail(FailureCode::ResourceExceeded);
            if (chain.empty() || chain.size() != model.beams.size())
                partition_fail(FailureCode::InvalidInput);
            if (model.supports.size() != 1 || model.shells.size() || model.aero_surfaces.size())
                partition_fail(FailureCode::Unsupported);
            m::Work work{0, limits.maximum_scalar_work, limits.cancellation};
            const auto from = [&](const R& value) {
                return case_pg_intervals::rational(value, geometry.algebra.maximum_value_bits,
                                                   work);
            };
            const auto wall = from(
                math.mul(quantity(source, resources.maximum_wall_seconds, {{0, 0, 1, 0}}, math),
                         math.constant("1000000000")));
            const auto check_time = [&] {
                math.cancel();
                const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                         std::chrono::steady_clock::now() - start)
                                         .count();
                if (m::compare(m::integer(elapsed).upper, wall.lower) >= 0)
                    partition_fail(FailureCode::ResourceExceeded);
            };
            CaseBeamWeldAcceleration out{};
            auto& balance = out.balance;
            const Members members{chain, {}};
            connect_clamped(source, model, partition_take(checked.identity()), members, math, plan,
                            balance.nodes, balance.edges, true);
            // Qualify every owner before projecting the ledger onto individual members.
            if (model.masses.size() == 1) {
                const auto only = partition_take(model.masses.at(0)).record();
                if (const auto* body = std::get_if<io::schema::MassRigid>(&only))
                    static_cast<void>(partition_take(
                        case_beam_tip_body(source, root, *body, reference(chain.back()), math)));
                else
                    static_cast<void>(particle_ledger(source, model, chain, math));
            } else
                static_cast<void>(particle_ledger(source, model, chain, math));
            auto nodes = balance.nodes.values();
            balance.graph_work = math.info();
            const auto order = q::partition_mul(6, chain.size());
            auto storage = partition_take(
                plan.allocate<I>(partition_index(q::partition_mul(order, order)), operation));
            auto rhs = partition_take(plan.allocate<I>(partition_index(order), operation));
            out.world = partition_take(plan.allocate<CaseBeamWorldAccelerationBounds>(
                partition_index(nodes.size()), operation));
            const auto evaluate = [&](std::size_t i,
                                      const std::array<CaseBeamAccelerationDirection, 2>& direction,
                                      const CaseBeamInitialDenseScales* dense) {
                check_time();
                const auto& member = chain[i];
                const auto& trial = member.trial;
                auto local = limits;
                local.maximum_scalar_work -= work.used;
                auto response = partition_take(CaseBeamInertiaNewton::evaluate_initial(
                    source, member.reference, member.law, trial.placement(), generations, clock,
                    trial.trial(), trial.velocity(), direction, clock_limits, log, geometry, local,
                    workspace, plan, dense, i == 0 ? &accuracy : nullptr));
                if (response.used_work > local.maximum_scalar_work)
                    partition_fail(FailureCode::ResourceExceeded);
                work.used += response.used_work;
                if (i == 0)
                    beam_newton::check_clamp(response.constraints, work);
                else if (response.constraints.rows.size() != 0)
                    partition_fail(FailureCode::Unsupported);
                return response;
            };
            const auto map = [&](std::size_t n) {
                return EndpointMap{current(members, n), current(members, nodes[n].representative),
                                   geometry.algebra.maximum_value_bits, work};
            };
            // Build J^T M J one element at a time, retaining the exact weld
            // offsets. The first six world coordinates are fixed.
            for (std::size_t i = 0; i < chain.size(); ++i) {
                check_cold_member(source, chain[i], geometry, plan);
                std::array<I, 6> clamp_scales;
                clamp_scales.fill(m::integer(1));
                CaseBeamInitialDenseScales dense{
                    {}, std::span<const I>{clamp_scales}.first(i == 0 ? 6 : 0)};
                dense.acceleration.fill(m::integer(1));
                const auto response = evaluate(i, {}, &dense);
                if (!response.dense_mass)
                    partition_fail(FailureCode::InvalidInput);
                const auto mass = response.dense_mass->row_major.values();
                const std::array maps{map(2 * i), map(2 * i + 1)};
                std::array<std::array<I, 6>, 12> basis{};
                for (std::size_t j = 0; j < 12; ++j) {
                    CaseBeamWeldStep unit{};
                    (j % 6 < 3 ? unit.translation_metres : unit.rotation_radians)[j % 3] =
                        m::integer(1);
                    maps[j / 6].lift(unit, basis[j], work);
                }
                const auto first = i == 0 ? 6U : 0U;
                for (std::size_t j = first; j < 12; ++j) {
                    const auto row = 6 * i + j - 6;
                    const auto& original = response.residual_at_zero_acceleration[j / 6];
                    for (std::size_t k = 0; k < 6; ++k) {
                        const auto& coeff = basis[j][k];
                        if (m::exact_zero(coeff))
                            continue;
                        const auto& force = k < 3 ? original.world_newtons[k]
                                                  : original.right_chart_newton_metres[k - 3];
                        rhs.values()[row] =
                            m::subtract(rhs.values()[row], m::multiply(coeff, force, work), work);
                        for (std::size_t l = first; l < 12; ++l) {
                            auto& entry = storage.values()[row * order + 6 * i + l - 6];
                            for (std::size_t h = 0; h < 6; ++h) {
                                if (m::exact_zero(basis[l][h]))
                                    continue;
                                const auto term = m::multiply(
                                    coeff, mass[12 * (6 * (j / 6) + k) + 6 * (l / 6) + h], work);
                                entry = m::add(entry, m::multiply(term, basis[l][h], work), work);
                            }
                        }
                    }
                }
            }
            beam_newton::solve_weld_mass(storage.values(), rhs.values(), work);
            // Re-evaluate the original inertia action independently of the
            // dense columns. Recover the clamp reaction without a multiplier.
            for (std::size_t i = 0; i < chain.size(); ++i) {
                std::array<CaseBeamAccelerationDirection, 2> direction{};
                for (std::size_t j = 0; j < 2; ++j) {
                    CaseBeamWeldStep step{};
                    if (i + j != 0)
                        for (std::size_t k = 0; k < 3; ++k) {
                            const auto base = 6 * (i + j - 1);
                            step.translation_metres[k] = rhs.values()[base + k];
                            step.rotation_radians[k] = rhs.values()[base + 3 + k];
                        }
                    std::array<I, 6> local{};
                    map(2 * i + j).lift(step, local, work);
                    auto& physical = out.world.values()[2 * i + j];
                    physical.spatial_rotation_radians_per_second_squared = step.rotation_radians;
                    for (std::size_t k = 0; k < 3; ++k) {
                        physical.translation_metres_per_second_squared[k] = local[k];
                        direction[j].world_metres_per_second_squared[k] = local[k];
                        direction[j].right_chart_radians_per_second_squared[k] = local[k + 3];
                    }
                }
                // The acceleration part of the inertia operator is linear. Keep
                // its jet coefficients within the kernel's generator bound by
                // rescaling the entire seed by one exact power of two.
                int power = 0;
                for (const auto& end : direction) {
                    const auto include = [&](const auto& values) {
                        for (const auto& value : values) {
                            const auto bound = m::absolute(value).upper;
                            if (bound.mantissa != 0)
                                power = std::max(
                                    power, m::exponent(static_cast<std::int64_t>(bound.power) +
                                                       m::bits(bound.mantissa)));
                        }
                    };
                    include(end.world_metres_per_second_squared);
                    include(end.right_chart_radians_per_second_squared);
                }
                for (auto& end : direction) {
                    for (auto& v : end.world_metres_per_second_squared)
                        v = m::scale(v, -power);
                    for (auto& v : end.right_chart_radians_per_second_squared)
                        v = m::scale(v, -power);
                }
                const auto response = evaluate(i, direction, nullptr);
                for (std::size_t j = 0; j < 2; ++j) {
                    auto& node = nodes[2 * i + j];
                    node.original = response.residual_at_zero_acceleration[j];
                    const auto& action = response.mass_action[j];
                    for (std::size_t k = 0; k < 3; ++k) {
                        node.original.world_newtons[k] =
                            m::add(node.original.world_newtons[k],
                                   m::scale(action.world_newtons[k], power), work);
                        node.original.right_chart_newton_metres[k] =
                            m::add(node.original.right_chart_newton_metres[k],
                                   m::scale(action.right_chart_newton_metres[k], power), work);
                    }
                    map(2 * i + j).transport(node.original, nodes[node.representative], work);
                }
            }
            const auto tolerance =
                from(quantity(source, root.numerics.record().newton.record().absolute, {}, math));
            const auto cap = enclosed_linear::finite_word(case_beam_force_balance_fraction);
            const auto lower =
                m::compare(cap.lower, tolerance.lower) < 0 ? cap.lower : tolerance.lower;
            for (std::size_t j = 1; j < nodes.size(); j += 2) {
                const auto& node = nodes[j];
                const auto scales = case_beam_force_scales(source, root, node.beam, math, work);
                for (std::size_t k = 0; k < 6; ++k) {
                    const auto& value =
                        k < 3 ? node.force_newtons[k] : node.moment_newton_metres[k - 3];
                    const auto bound = m::multiply(scales[k], {lower, lower}, work);
                    if (m::compare(m::absolute(value).upper, bound.lower) > 0)
                        partition_fail(FailureCode::LinearUnconverged);
                }
            }
            check_time();
            balance.scalar_work = work.used;
            out.scalar_work = work.used;
            return out;
        } catch (const m::ArithmeticFailure& failure) {
            partition_fail(failure.code);
        }
    });
    if (!result)
        result.error().operation = operation;
    return result;
}

namespace {
// Reuse only for exact translations. Every pose is already checked against
// its reference and every anchor against its current rotation. No world
// force or other position-dependent term is admitted.
bool translated_copy(const CaseBeamReferenceData& a, const CaseBeamReferenceData& b,
                     q::ReferenceArithmetic& math) {
    if (a.material_length_metres != b.material_length_metres ||
        a.initial_strain != b.initial_strain || a.viscosity != b.viscosity ||
        a.residual_energy_per_metre != b.residual_energy_per_metre ||
        a.section_kind != b.section_kind || a.section.envelope != b.section.envelope ||
        a.section_symmetry_policy != b.section_symmetry_policy)
        return false;
    const auto same = [](const auto& x, const auto& y) {
        return x.rational == y.rational && x.times_pi == y.times_pi;
    };
    if (!std::ranges::equal(a.section.stiffness, b.section.stiffness, same) ||
        !std::ranges::equal(a.section.spatial_inertia, b.section.spatial_inertia, same))
        return false;
    for (std::size_t j = 0; j < 2; ++j)
        if (a.endpoints[j].rotation != b.endpoints[j].rotation)
            return false;
    for (std::size_t j = 0; j < 3; ++j) {
        const auto delta = [&](const auto& member) {
            return math.sub(member.endpoints[1].origin_metres[j],
                            member.endpoints[0].origin_metres[j]);
        };
        if (delta(a) != delta(b))
            return false;
    }
    return true;
}

CaseBeamWeldTipBody tip_body_ledger(const io::SiCase& source, const io::schema::Case& root,
                                    const io::schema::MassRigid& input,
                                    const CaseBeamReferenceData& ref,
                                    q::ReferenceArithmetic& math) {
    const auto ledger = input.ledger.record();
    const auto* add = std::get_if<io::schema::LedgerAdd>(&ledger);
    const auto target = input.target.record();
    if (!add || !case_beam_matches_target(target.target.record(), ref.beam) ||
        target.side.text() != "interior")
        partition_fail(FailureCode::Unsupported);
    const auto station =
        quantity(source, partition_take(target.coordinates.at(0)), {{1, 0, 0, 0}}, math);
    if (station != ref.material_length_metres)
        partition_fail(FailureCode::Unsupported);
    const auto name = add->source.text();
    math.charge(name.size());
    if (!case_beam_matches_target(add->owner.record(), ref.beam) || name.empty() ||
        std::ranges::equal(name, ref.declared_section_source.values()) ||
        partition_take(target.coordinates.at(1)).number().sign != 0 ||
        partition_take(target.coordinates.at(2)).number().sign != 0)
        partition_fail(FailureCode::InvalidInput);
    CaseBeamWeldTipBody out{};
    out.beam = ref.beam;
    out.mass_id = input.id.unsigned_value();
    out.source = partition_take(math.plan.allocate<char>(partition_index(name.size()), operation));
    std::ranges::copy(name, out.source.values().begin());
    out.mass_kg = quantity(source, input.mass, {{0, 1, 0, 0}}, math);
    if (out.mass_kg.sign() <= 0)
        partition_fail(FailureCode::InvalidInput);
    const auto& end = ref.endpoints[1];
    const auto frame =
        case_beam_read_frame(source, input.frame.record(), ref.material_length_metres, math);
    if (frame.origin_metres != end.origin_metres || frame.rotation != end.rotation)
        partition_fail(FailureCode::Unsupported);
    if (!root.initial)
        partition_fail(FailureCode::Unsupported);
    const auto cold_input = root.initial->record();
    const auto* cold = std::get_if<io::schema::InitialCold>(&cold_input);
    if (!cold || cold->state.record().rigids.size() != 1)
        partition_fail(FailureCode::InvalidInput);
    const auto rigid = partition_take(cold->state.record().rigids.at(0)).record();
    if (rigid.rigid.unsigned_value() != out.mass_id)
        partition_fail(FailureCode::InvalidInput);
    // Both angular velocities are expressed in the common body frame.
    // Match by beam id because the initial records need not follow model order.
    const auto beams = cold->state.record().beams;
    std::optional<core::Index> selected;
    for (std::size_t i = 0; i < beams.size(); ++i) {
        math.visit(1);
        const auto index = partition_index(i);
        if (partition_take(beams.at(index)).record().beam.unsigned_value() == ref.beam) {
            if (selected)
                partition_fail(FailureCode::InvalidInput);
            selected = index;
        }
    }
    if (!selected)
        partition_fail(FailureCode::InvalidInput);
    const auto tip =
        partition_take(partition_take(beams.at(*selected)).record().nodes.at(1)).record();
    const auto state = rigid.state.record();
    for (std::size_t i = 0; i < 3; ++i) {
        const auto r = partition_index(i);
        out.centre_metres[i] =
            quantity(source, partition_take(input.center.at(r)), {{1, 0, 0, 0}}, math);
        if (quantity(source, partition_take(state.position.at(r)), {{1, 0, 0, 0}}, math) !=
                end.origin_metres[i] ||
            quantity(source, partition_take(tip.position.at(r)), {{1, 0, 0, 0}}, math) !=
                end.origin_metres[i] ||
            partition_take(tip.linear_velocity.at(r)).number().sign != 0 ||
            partition_take(state.linear_velocity.at(r)).number().sign != 0 ||
            quantity(source, partition_take(state.angular_velocity.at(r)), {{0, 0, -1, 1}}, math) !=
                quantity(source, partition_take(tip.angular_velocity.at(r)), {{0, 0, -1, 1}}, math))
            partition_fail(FailureCode::InvalidInput);
        const auto inertia = partition_take(input.inertia.at(r));
        const auto rotation = partition_take(state.rotation.at(r));
        const auto tip_rotation = partition_take(tip.rotation.at(r));
        for (std::size_t j = 0; j < 3; ++j) {
            const auto c = partition_index(j);
            out.central_inertia_kg_m2[3 * i + j] =
                quantity(source, partition_take(inertia.at(c)), {{2, 1, 0, 0}}, math);
            if (quantity(source, partition_take(rotation.at(c)), {{0, 0, 0, 0}}, math) !=
                    end.rotation[3 * i + j] ||
                quantity(source, partition_take(tip_rotation.at(c)), {{0, 0, 0, 0}}, math) !=
                    end.rotation[3 * i + j])
                partition_fail(FailureCode::InvalidInput);
        }
    }
    q::check_beam_central_inertia(out.central_inertia_kg_m2, math);
    return out;
}

// At rest the last chart is anchored at the specified tip frame.
// World translation is pulled back by R^T. Right angular rates are body rates.
void add_tip_inertia(CaseBeamWeldRest::Block& block, const CaseBeamWeldTipBody& body,
                     const q::BeamMatrix3& rotation, q::ReferenceArithmetic& math, m::Work& work) {
    std::array<q::BeamVector, 6> columns;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t k = 0; k < 3; ++k)
            columns[i][k] = math.copy(rotation[3 * i + k]);
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        columns[3 + i][j] = math.neg(body.centre_metres[k]);
        columns[3 + i][k] = math.copy(body.centre_metres[j]);
    }
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j) {
            auto entry = math.constant("0");
            for (std::size_t k = 0; k < 3; ++k)
                entry = math.add(entry, math.mul(columns[i][k], columns[j][k]));
            entry = math.mul(entry, body.mass_kg);
            if (i >= 3 && j >= 3)
                entry = math.add(entry, body.central_inertia_kg_m2[(i - 3) * 3 + j - 3]);
            const auto value =
                case_pg_intervals::rational(entry, math.leaf_limits.maximum_value_bits, work);
            block[6 * i + j] = m::add(block[6 * i + j], value, work);
        }
}

void add_particle_mass(std::span<CaseBeamWeldRest::Block> blocks, const CaseBeamFrameResult& point,
                       const I& mass, std::size_t start, m::Work& work) {
    const auto columns = point.columns.values();
    for (std::size_t i = 0; i < 12; ++i)
        for (std::size_t j = 0; j < 12; ++j) {
            auto dot = m::integer(0);
            for (std::size_t k = 0; k < 3; ++k)
                dot = m::add(dot,
                             m::multiply(columns[i].gradient.world_metres[k],
                                         columns[j].gradient.world_metres[k], work),
                             work);
            auto& entry = blocks[3 * start + 2 * (i / 6) + j / 6][6 * (i % 6) + j % 6];
            entry = m::add(entry, m::multiply(mass, dot, work), work);
        }
}

void add_rest_blocks(std::span<CaseBeamWeldRest::Block> blocks, std::span<const I> element,
                     std::size_t start, m::Work& work) {
    for (std::size_t i = 0; i < 12; ++i)
        for (std::size_t j = 0; j < 12; ++j) {
            auto& entry = blocks[3 * start + 2 * (i / 6) + j / 6][6 * (i % 6) + j % 6];
            entry = m::add(entry, element[12 * i + j], work);
        }
}
} // namespace
core::Result<CaseBeamWeldTipBody> case_beam_tip_body(const io::SiCase& source,
                                                     const io::schema::Case& root,
                                                     const io::schema::MassRigid& body,
                                                     const CaseBeamReferenceData& ref,
                                                     q::ReferenceArithmetic& math) noexcept {
    return q::partition_entry([&]() -> core::Result<CaseBeamWeldTipBody> {
        return tip_body_ledger(source, root, body, ref, math);
    });
}

core::Result<CaseBeamWeldRest>
CaseBeamWeldRest::assemble(const io::SiCase& source, Chain chain,
                           CaseBeamMassGenerations generations, const q::BeamLogPrecision& log,
                           const structure::PgReferenceLimits& geometry,
                           const CaseBeamMassLimits& limits, CaseBeamInertiaWorkspace& workspace,
                           core::ResourcePlan& plan) noexcept {
    auto result = q::partition_entry([&]() -> core::Result<CaseBeamWeldRest> {
        try {
            const auto start = std::chrono::steady_clock::now();
            q::ReferenceArithmetic math{geometry, plan};
            math.admit(512);
            if (geometry.cancellation != limits.cancellation)
                partition_fail(FailureCode::StaleGeneration);
            const auto& checked = partition_take(source.source_case()).get();
            const auto root = partition_take(checked.root());
            const auto model = root.model.record();
            const auto resources = root.resources.record();
            if (plan.byte_limit() > resources.maximum_memory_bytes.unsigned_value())
                partition_fail(FailureCode::ResourceExceeded);
            if (chain.empty() || chain.size() != model.beams.size())
                partition_fail(FailureCode::InvalidInput);
            if (model.supports.size() != 1 || model.shells.size() || model.aero_surfaces.size())
                partition_fail(FailureCode::Unsupported);
            m::Work work{0, limits.maximum_scalar_work, limits.cancellation};
            const auto from = [&](const R& value) {
                return case_pg_intervals::rational(value, geometry.algebra.maximum_value_bits,
                                                   work);
            };
            const auto wall = from(
                math.mul(quantity(source, resources.maximum_wall_seconds, {{0, 0, 1, 0}}, math),
                         math.constant("1000000000")));
            const auto check_time = [&] {
                math.cancel();
                const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                         std::chrono::steady_clock::now() - start)
                                         .count();
                if (m::compare(m::integer(elapsed).upper, wall.lower) >= 0)
                    partition_fail(FailureCode::ResourceExceeded);
            };
            CaseBeamWeldRest out{};
            const Members members{chain, {}};
            connect_clamped(source, model, partition_take(checked.identity()), members, math, plan,
                            out.nodes, out.edges);
            if (model.masses.size() == 1) {
                const auto item = partition_take(model.masses.at(0)).record();
                if (const auto* body = std::get_if<io::schema::MassRigid>(&item))
                    out.tip_body.emplace(
                        tip_body_ledger(source, root, *body, reference(chain.back()), math));
            }
            if (!out.tip_body)
                out.added_particles = particle_ledger(source, model, chain, math);
            const auto support = partition_take(model.supports.at(0)).record();
            const auto* fixed = std::get_if<io::schema::SupportConstraint>(&support);
            if (!fixed)
                partition_fail(FailureCode::Unsupported);
            const auto& base = reference(chain.front());
            const auto selection = case_beam_fixed_support_selection(source, *fixed, base, math);
            if (selection.endpoint != 0 || selection.size != 6)
                partition_fail(FailureCode::Unsupported);
            const auto motion = fixed->motion.record();
            const auto frame = case_beam_read_frame(source, motion.origin.record(),
                                                    base.material_length_metres, math);
            const auto declared = motion.translation.record();
            const auto& offset = std::get<io::schema::TimeSeriesConstant>(declared);
            const auto& start_pose = base.endpoints[0];
            if (start_pose.rotation != frame.rotation)
                partition_fail(FailureCode::Unsupported);
            for (std::size_t i = 0; i < 3; ++i) {
                auto position = math.copy(frame.origin_metres[i]);
                for (std::size_t j = 0; j < 3; ++j) {
                    const auto value =
                        quantity(source, partition_take(offset.value.at(partition_index(j))),
                                 {{1, 0, 0, 0}}, math);
                    position = math.add(position, math.mul(frame.rotation[3 * i + j], value));
                }
                if (start_pose.origin_metres[i] != position)
                    partition_fail(FailureCode::Unsupported);
            }
            for (std::size_t i = 0; i < chain.size(); ++i) {
                check_time();
                check_cold_member(source, chain[i], geometry, plan);
                const auto& ref = reference(chain[i]);
                if (i &&
                    (ref.endpoints[0].origin_metres !=
                         reference(chain[i - 1]).endpoints[1].origin_metres ||
                     ref.endpoints[0].rotation != reference(chain[i - 1]).endpoints[1].rotation))
                    partition_fail(FailureCode::Unsupported);
                for (std::size_t j = 0; j < 2; ++j) {
                    const auto& pose = current(members, 2 * i + j);
                    if (pose.origin_metres != ref.endpoints[j].origin_metres ||
                        pose.rotation != ref.endpoints[j].rotation)
                        partition_fail(FailureCode::Unsupported);
                }
            }
            const auto count =
                partition_index(q::partition_add(q::partition_mul(chain.size(), 3), 1));
            out.stiffness = partition_take(plan.allocate<Block>(count, operation));
            out.mass = partition_take(plan.allocate<Block>(count, operation));
            out.damping = partition_take(plan.allocate<Block>(count, operation));
            std::optional<CaseBeamRestOperators> first;
            for (std::size_t i = 0; i < chain.size(); ++i) {
                check_time();
                const auto& member = chain[i];
                auto local = limits;
                local.maximum_scalar_work -= work.used;
                std::uint64_t used{};
                const auto* reuse =
                    first && translated_copy(base, reference(member), math) ? &*first : nullptr;
                auto matrices = partition_take(CaseBeamInertiaNewton::stationary_member(
                    source, member.trial.placement(), member.trial.velocity(), member.reference,
                    member.law, generations, log, geometry, local, workspace, plan, used, reuse));
                work.used = q::partition_add(work.used, used);
                if (!reuse)
                    ++out.evaluations;
                add_rest_blocks(out.stiffness.values(), matrices.stiffness.values(), i, work);
                add_rest_blocks(out.mass.values(), matrices.mass.values(), i, work);
                add_rest_blocks(out.damping.values(), matrices.damping.values(), i, work);
                if (!i)
                    first.emplace(std::move(matrices));
            }
            // Reuse applies only to distributed section operators. Each
            // particle belongs to exactly one member, including at a weld.
            for (const auto& particle : out.added_particles.values()) {
                check_time();
                const auto& member = chain[particle.member];
                const auto& ref = reference(member);
                const CaseBeamFrameInput request{
                    math.div(particle.station_metres, ref.material_length_metres), {}};
                auto local = limits;
                local.maximum_scalar_work -= work.used;
                const auto point = partition_take(CaseBeamInertiaNewton::section_frame(
                    member.reference, member.trial, generations, request, log, geometry, local,
                    workspace, plan));
                work.used = q::partition_add(work.used, point.used_work);
                add_particle_mass(out.mass.values(), point, from(particle.mass_kg), particle.member,
                                  work);
            }
            if (out.tip_body)
                add_tip_inertia(out.mass.values().back(), *out.tip_body,
                                reference(chain.back()).endpoints[1].rotation, math, work);
            check_time();
            out.scalar_work = work.used;
            return out;
        } catch (const m::ArithmeticFailure& failure) {
            partition_fail(failure.code);
        }
    });
    if (!result)
        result.error().operation = operation;
    return result;
}

core::Result<CaseBeamWeldPreload> CaseBeamWeldPreload::solve(
    const io::SiCase& source, Chain chain, CaseBeamMassGenerations generations,
    const case_clock_detail::Grid& clock, const CaseFlowClockLimits& clock_limits,
    const q::BeamLogPrecision& log, const structure::PgReferenceLimits& geometry,
    const CaseBeamMassLimits& limits, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan) noexcept {
    auto result = q::partition_entry([&]() -> core::Result<CaseBeamWeldPreload> {
        const auto start = std::chrono::steady_clock::now();
        CaseBeamWeldPreload owner{};
        auto& out = owner.data_;
        EndLoads end_loads;
        out.state = partition_take(solve_chain(source, chain, generations, clock, clock_limits, log,
                                               geometry, limits, workspace, plan, &end_loads));
        try {
            q::ReferenceArithmetic math{geometry, plan};
            math.admit(512);
            const auto root = partition_take(partition_take(source.source_case()).get().root());
            const auto resources = root.resources.record();
            m::Work work{out.state.scalar_work, limits.maximum_scalar_work, limits.cancellation};
            const auto from = [&](const R& value) {
                return case_pg_intervals::rational(value, geometry.algebra.maximum_value_bits,
                                                   work);
            };
            const auto wall = from(
                math.mul(quantity(source, resources.maximum_wall_seconds, {{0, 0, 1, 0}}, math),
                         math.constant("1000000000")));
            const auto check_time = [&] {
                math.cancel();
                const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                         std::chrono::steady_clock::now() - start)
                                         .count();
                if (m::compare(m::integer(elapsed).upper, wall.lower) >= 0)
                    partition_fail(FailureCode::ResourceExceeded);
            };
            check_time();
            using Block = CaseBeamWeldRest::Block;
            const auto count =
                partition_index(q::partition_add(q::partition_mul(chain.size(), 3), 1));
            out.stiffness = partition_take(plan.allocate<Block>(count, operation));
            out.mass = partition_take(plan.allocate<Block>(count, operation));
            out.damping = partition_take(plan.allocate<Block>(count, operation));
            // Equal frames and coincident welds make the chart lift an identity.
            for (std::size_t i = 0; i < chain.size(); ++i) {
                check_time();
                const auto& member = chain[i];
                const auto& trial = out.state.trials.values()[i];
                const auto& target = out.state.equilibrium.nodes.values()[2 * i].target;
                if (!trial || !target ||
                    target != out.state.equilibrium.nodes.values()[2 * i + 1].target)
                    partition_fail(FailureCode::StaleGeneration);
                auto local = limits;
                local.maximum_scalar_work -= work.used;
                std::uint64_t used{};
                const auto matrices = partition_take(CaseBeamInertiaNewton::stationary_member(
                    source, trial->placement(), trial->velocity(), member.reference, member.law,
                    generations, log, geometry, local, workspace, plan, used, nullptr, &*target));
                work.used = q::partition_add(work.used, used);
                add_rest_blocks(out.stiffness.values(), matrices.stiffness.values(), i, work);
                add_rest_blocks(out.mass.values(), matrices.mass.values(), i, work);
                add_rest_blocks(out.damping.values(), matrices.damping.values(), i, work);
            }
            const auto& axes = reference(chain.front()).endpoints[0].rotation;
            out.time_zero =
                clock.intervals.size() != 0 && clock.intervals.values().front().begin.sign() == 0;
            out.conservative = !end_loads.moment_axis;
            for (std::size_t n = 0; n < end_loads.values.size(); ++n) {
                const auto& amplitude = end_loads.values.values()[n];
                if (amplitude.sign() == 0)
                    continue;
                out.conservative = false;
                const auto p = from(amplitude);
                auto& block = out.stiffness.values()[3 * n];
                if (end_loads.moment_axis) {
                    // The bend preserves the common moment axis. For a
                    // world couple the chart force is J_l(theta)^T R^T M.
                    // Its negative derivative at zero is -[R^T M]x / 2.
                    const auto axis = *end_loads.moment_axis;
                    const auto i = 3 + (axis + 1) % 3, j = 3 + (axis + 2) % 3;
                    const auto half = m::scale(p, -1);
                    block[6 * i + j] = m::add(block[6 * i + j], half, work);
                    block[6 * j + i] = m::subtract(block[6 * j + i], half, work);
                    continue;
                }
                // A centreline follower force contributes -R (dtheta x f)
                // in the translation rows only.
                for (std::size_t i = 0; i < 3; ++i) {
                    auto& y = block[6 * i + 4];
                    auto& z = block[6 * i + 5];
                    y = m::add(y, m::multiply(p, from(axes[3 * i + 2]), work), work);
                    z = m::subtract(z, m::multiply(p, from(axes[3 * i + 1]), work), work);
                }
            }
            check_time();
            out.scalar_work = work.used;
            return owner;
        } catch (const m::ArithmeticFailure& failure) {
            partition_fail(failure.code);
        }
    });
    if (!result)
        result.error().operation = operation;
    return result;
}
} // namespace uvlas::coupling::detail
