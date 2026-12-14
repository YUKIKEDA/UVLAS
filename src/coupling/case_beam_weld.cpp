#include "case_beam_weld.hpp"

#include "case_pg_interval_private.hpp"
#include "io/si_case_detail.hpp"

#include <algorithm>

namespace uvlas::coupling::detail {
namespace {
namespace q = structure::detail;
namespace m = aero::detail::p1;
using core::FailureCode;
using q::partition_fail;
using q::partition_index;
using q::partition_take;
using Members = std::span<const CaseBeamWeldMember>;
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
    return members[n / 2].trial.placement().ends[n % 2];
}

void validate_members(Members members, const io::schema::Model& model,
                      const io::SchemaIdentity& source, std::span<CaseBeamWeldNode> nodes,
                      q::ReferenceArithmetic& math) {
    for (std::size_t i = 0; i < members.size(); ++i) {
        math.visit(1);
        const auto& member = members[i];
        const auto& ref = reference(member);
        const auto& trial = member.trial;
        const auto& time = trial.velocity().time;
        const auto target = trial.trial().target();
        if (ref.beam !=
                partition_take(model.beams.at(partition_index(i))).record().id.unsigned_value() ||
            !io::detail::same_identity(source, ref.case_source) || target.parent ||
            time.interval != 0 || time.step != 0 ||
            time.side != aero::detail::pchip::RequestedSide::Right)
            partition_fail(FailureCode::StaleGeneration);
        for (std::size_t j = 0; j < 2; ++j) {
            const auto& velocity = trial.velocity().ends[j];
            const auto moving = [](const auto& v) {
                return v.lower.sign() != 0 || v.upper.sign() != 0;
            };
            if (trial.placement().chart_anchors[j] != trial.placement().ends[j].rotation ||
                std::ranges::any_of(velocity.translation_metres_per_second, moving) ||
                std::ranges::any_of(velocity.spatial_rotation_radians_per_second, moving))
                partition_fail(FailureCode::Unsupported);
            const auto n = 2 * i + j;
            nodes[n].beam = ref.beam;
            nodes[n].target = target;
            nodes[n].representative = n;
        }
    }
}

void connect(const io::SiCase& source, const io::schema::Model& model, Members members,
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
        const auto& first = reference(members[a / 2]);
        const auto& second = reference(members[b / 2]);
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
        require_relative(current(members, a), current(members, b), relative, math);
        const auto u = root(a), v = root(b);
        edges[i] = {weld->id.unsigned_value(), a, b, u != v};
        nodes[std::max(u, v)].representative = std::min(u, v);
    }
    for (auto& node : nodes)
        node.representative = root(node.representative);
}

// Virtual work under a common world twist at the representative. At the
// current anchor the right-chart moment is conjugate to body rotation.
void transport(const CaseBeamReferenceEndpoint& pose, const CaseBeamReferenceEndpoint& origin,
               const CaseBeamMassRow& row, CaseBeamWeldNode& result, std::uint64_t bits,
               m::Work& work) {
    const auto from = [&](const auto& x) { return case_pg_intervals::rational(x, bits, work); };
    std::array<m::Interval, 3> arm{};
    for (std::size_t i = 0; i < 3; ++i)
        arm[i] = m::subtract(from(pose.origin_metres[i]), from(origin.origin_metres[i]), work);
    const auto& force = row.world_newtons;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        auto moment = m::subtract(m::multiply(arm[j], force[k], work),
                                  m::multiply(arm[k], force[j], work), work);
        for (std::size_t col = 0; col < 3; ++col)
            moment = m::add(moment,
                            m::multiply(from(pose.rotation[3 * i + col]),
                                        row.right_chart_newton_metres[col], work),
                            work);
        result.moment_newton_metres[i] = m::add(result.moment_newton_metres[i], moment, work);
        result.force_newtons[i] = m::add(result.force_newtons[i], force[i], work);
    }
}
} // namespace

core::Result<CaseBeamWeldAssembly>
evaluate_case_beam_welds(const io::SiCase& source, Members members,
                         CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
                         const CaseFlowClockLimits& clock_limits, const q::BeamLogPrecision& log,
                         const structure::PgReferenceLimits& geometry,
                         const CaseBeamMassLimits& limits, CaseBeamInertiaWorkspace& workspace,
                         core::ResourcePlan& plan) noexcept {
    auto result = q::partition_entry([&]() -> core::Result<CaseBeamWeldAssembly> {
        q::ReferenceArithmetic math{geometry, plan};
        math.admit(512);
        const auto& input = partition_take(source.source_case()).get();
        const auto model = partition_take(input.root()).model.record();
        if (model.shells.size() || model.supports.size() || model.aero_surfaces.size() ||
            model.masses.size())
            partition_fail(FailureCode::Unsupported);
        if (members.empty() || members.size() != model.beams.size())
            partition_fail(FailureCode::InvalidInput);
        auto nodes = partition_take(plan.allocate<CaseBeamWeldNode>(
            partition_index(q::partition_mul(2, members.size())), operation));
        auto edges = partition_take(
            plan.allocate<CaseBeamWeldEdge>(partition_index(model.joints.size()), operation));
        validate_members(members, model, partition_take(input.identity()), nodes.values(), math);
        connect(source, model, members, nodes.values(), edges.values(), math);
        const auto graph = math.info();
        m::Work work{0, limits.maximum_scalar_work, limits.cancellation};
        try {
            for (std::size_t i = 0; i < members.size(); ++i) {
                work.step();
                const auto& member = members[i];
                const auto& trial = member.trial;
                auto local = limits;
                local.maximum_scalar_work -= work.used;
                const auto response = partition_take(CaseBeamInertiaNewton::evaluate_initial(
                    source, member.reference, member.law, trial.placement(), generations, clock,
                    trial.trial(), trial.velocity(), {}, clock_limits, log, geometry, local,
                    workspace, plan));
                if (response.used_work > local.maximum_scalar_work)
                    partition_fail(FailureCode::ResourceExceeded);
                work.used += response.used_work;
                for (std::size_t j = 0; j < 2; ++j) {
                    auto& node = nodes.values()[2 * i + j];
                    node.original = response.residual_at_zero_acceleration[j];
                    transport(trial.placement().ends[j], current(members, node.representative),
                              node.original, nodes.values()[node.representative],
                              geometry.algebra.maximum_value_bits, work);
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
} // namespace uvlas::coupling::detail
