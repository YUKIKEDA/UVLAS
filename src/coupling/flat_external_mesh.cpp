#include "flat_external_mesh.hpp"

#include "case_external_pg_chart.hpp"
#include "structure/pg_partition_common.hpp"

#include <algorithm>
#include <utility>

namespace uvlas::coupling::detail {
namespace {
namespace rd = io::detail;
using structure::detail::partition_fail;
using structure::detail::partition_take;

template <typename Chart>
CasePgChart take_verified_chart(Chart&& prepared) {
    if (prepared.shells.size() != 1 || !prepared.shells.values().front())
        partition_fail(core::FailureCode::InvalidInput);
    return std::move(prepared.chart);
}
} // namespace

core::Result<CasePgChart>
prepare_external_flat_chart(const io::SiCase& source, const rd::ReferencedCase& graph,
                            const CasePgRuleBinding& rule, const CasePgChartLimits& limits,
                            core::Workspace& workspace, core::ResourcePlan& plan,
                            const std::stop_token& stop) noexcept {
    return structure::detail::partition_entry([&]() -> core::Result<CasePgChart> {
        if (stop.stop_requested())
            partition_fail(core::FailureCode::Cancelled);
        const auto& schema = partition_take(source.source_case()).get();
        const auto model = partition_take(schema.root()).model.record();
        const auto geometry = model.geometry;
        if (geometry.size() != 2 || model.shells.size() != 1)
            partition_fail(core::FailureCode::Unsupported);
        const auto first = partition_take(geometry.at(0)).record();
        const auto second = partition_take(geometry.at(1)).record();
        const bool pg_first = std::holds_alternative<io::schema::GeometryPg>(first);
        if (pg_first == std::holds_alternative<io::schema::GeometryPg>(second))
            partition_fail(core::FailureCode::Unsupported);
        const auto& external = pg_first ? second : first;
        const auto* nastran = std::get_if<io::schema::GeometryNastran>(&external);
        const auto* gmsh = std::get_if<io::schema::GeometryGmsh>(&external);
        if (!nastran && !gmsh)
            partition_fail(core::FailureCode::Unsupported);
        const auto id = nastran ? nastran->id.unsigned_value() : gmsh->id.unsigned_value();
        const auto bytes = plan.byte_limit();
        const auto nodes = std::min<std::uint64_t>(bytes, 256ULL * 1024);
        const auto work = limits.maximum_input_work;
        const auto cap = std::min<std::uint64_t>(bytes, 32ULL * 1024 * 1024);
        const rd::MeshSidecarBindingLimits binding_limits{
            {{cap,
              128,
              nodes,
              nodes,
              64ULL * 1024,
              1024,
              cap,
              {io::ParserAllocationMode::EstimateAdmission, bytes}},
             limits.patch.algebra,
             nodes,
             nodes,
             work},
            {cap, nodes, nodes, 4 * nodes, nodes, nodes, work},
            {cap, 64ULL * 1024, nodes, nodes, 8 * nodes, work},
            {nodes, nodes, nodes, work},
            {nodes, nodes, work},
            {nodes, nodes, work},
            nodes,
            work};
        const auto binding = partition_take(rd::bind_external_mesh_sidecar(
            schema, graph, rd::MeshGeometryId{id}, binding_limits, plan, stop, nullptr));
        const rd::ExternalSidecarPgLimits correspondence{
            {limits.patch, nodes}, {nodes, 4 * nodes, 4 * nodes, nodes, work}, nodes, work};
        const std::span<const CasePgRuleBinding> rules{&rule, 1};
        if (gmsh) {
            const CaseGmshPgChartLimits request{
                limits, correspondence, {1, work, work}, {limits.patch, 1}, 0, 0};
            return take_verified_chart(partition_take(prepare_case_gmsh_pg_chart(
                source, binding, rules, request, workspace, plan, stop)));
        }
        const io::SourceId deck{nastran->deck.record().source_id.unsigned_value()};
        auto input = partition_take(rd::prepare_referenced_nastran_deck(
            graph, partition_take(schema.identity()), deck, binding_limits.nastran, plan, stop));
        auto coordinates = partition_take(rd::NastranCoordinateCards::prepare(
            std::move(input), binding_limits.coordinates, plan, stop));
        auto shells = partition_take(rd::NastranShellCards::prepare(
            std::move(coordinates), binding_limits.shells, plan, stop));
        auto mats = partition_take(
            rd::NastranIsotropicShellCards::prepare(std::move(shells), {nodes, work}, plan, stop));
        auto cards = partition_take(
            rd::NastranLaminateCards::prepare(std::move(mats), {nodes, work}, plan, stop));
        const CaseNastranPgChartLimits request{limits, correspondence, {1, work, nodes}};
        return take_verified_chart(partition_take(prepare_case_nastran_pg_chart(
            source, binding, cards, rules, request, workspace, plan, stop)));
    });
}
} // namespace uvlas::coupling::detail
