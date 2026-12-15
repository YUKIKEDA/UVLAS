#include "flat_external_mesh.hpp"

#include "case_external_pg_chart.hpp"
#include "case_nastran_reference_inputs.hpp"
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
rd::MeshSidecarBindingLimits mesh_limits(const structure::ExactLimits& algebra, std::uint64_t work,
                                         std::uint64_t nodes, std::uint64_t bytes) {
    const auto cap = std::min<std::uint64_t>(bytes, 32ULL * 1024 * 1024);
    return {{{cap,
              128,
              nodes,
              nodes,
              64ULL * 1024,
              1024,
              cap,
              {io::ParserAllocationMode::EstimateAdmission, bytes}},
             algebra,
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
}
rd::NastranLaminateCards nastran_cards(const rd::ReferencedCase& graph,
                                       const io::SchemaCase& schema, io::SourceId deck,
                                       const rd::MeshSidecarBindingLimits& binding_limits,
                                       std::uint64_t nodes, core::ResourcePlan& plan,
                                       const std::stop_token& stop) {
    const auto work = binding_limits.work;
    auto input = partition_take(rd::prepare_referenced_nastran_deck(
        graph, partition_take(schema.identity()), deck, binding_limits.nastran, plan, stop));
    auto coordinates = partition_take(rd::NastranCoordinateCards::prepare(
        std::move(input), binding_limits.coordinates, plan, stop));
    auto shells = partition_take(
        rd::NastranShellCards::prepare(std::move(coordinates), binding_limits.shells, plan, stop));
    auto mats = partition_take(
        rd::NastranIsotropicShellCards::prepare(std::move(shells), {nodes, work}, plan, stop));
    return partition_take(
        rd::NastranLaminateCards::prepare(std::move(mats), {nodes, work}, plan, stop));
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
        const auto binding_limits = mesh_limits(limits.patch.algebra, work, nodes, bytes);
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
        const auto cards = nastran_cards(graph, schema, deck, binding_limits, nodes, plan, stop);
        const CaseNastranPgChartLimits request{limits, correspondence, {1, work, nodes}};
        return take_verified_chart(partition_take(prepare_case_nastran_pg_chart(
            source, binding, cards, rules, request, workspace, plan, stop)));
    });
}
core::Result<CaseBeamChainReference>
prepare_static_beam_chain(const io::SiCase& source, const rd::ReferencedCase& graph,
                          const CasePgReferenceLimits& limits, core::Workspace& workspace,
                          core::ResourcePlan& plan, const std::stop_token& stop) noexcept {
    return structure::detail::partition_entry([&]() -> core::Result<CaseBeamChainReference> {
        if (stop.stop_requested())
            partition_fail(core::FailureCode::Cancelled);
        const auto& schema = partition_take(source.source_case()).get();
        const auto model = partition_take(schema.root()).model.record();
        if (!model.geometry.size())
            return prepare_case_beam_chain_reference(source, nullptr, limits.geometry, plan);
        if (model.geometry.size() != 1 || model.shells.size() || model.masses.size() ||
            !model.beams.size())
            partition_fail(core::FailureCode::Unsupported);
        const auto external = partition_take(model.geometry.at(0)).record();
        const auto* nastran = std::get_if<io::schema::GeometryNastran>(&external);
        if (!nastran || nastran->excluded_cards.size())
            partition_fail(core::FailureCode::Unsupported);
        const auto nodes = std::min<std::uint64_t>(plan.byte_limit(), 256ULL * 1024);
        const auto work = limits.maximum_input_work;
        const auto binding_limits =
            mesh_limits(limits.geometry.algebra, work, nodes, plan.byte_limit());
        const auto binding = partition_take(rd::bind_external_mesh_sidecar(
            schema, graph, rd::MeshGeometryId{nastran->id.unsigned_value()}, binding_limits, plan,
            stop, nullptr));
        const auto* rows = std::get_if<rd::NastranSidecar>(&binding.sidecar().payload());
        if (!rows || rows->shells.size() || rows->supports.size() || rows->materials.size() ||
            rows->masses.size() || rows->joints.size())
            partition_fail(core::FailureCode::Unsupported);
        if (rows->beams.size() != model.beams.size())
            partition_fail(core::FailureCode::InvalidInput);
        const io::SourceId deck{nastran->deck.record().source_id.unsigned_value()};
        const auto cards = nastran_cards(graph, schema, deck, binding_limits, nodes, plan, stop);
        const auto view = cards.view();
        if (!view)
            partition_fail(core::FailureCode::StaleGeneration);
        const auto& bulk = view->input.input.input.bulk;
        std::uint64_t count = 0;
        for (const auto& card : bulk.cards) {
            if (stop.stop_requested())
                partition_fail(core::FailureCode::Cancelled);
            const auto name = bulk.text(card.name);
            if (name == "CBEAM")
                ++count;
            else if (name != "PBEAM" && name != "MAT1" && name != "GRID" && name != "CORD2R" &&
                     name != "CORD2C" && name != "CORD2S")
                partition_fail(core::FailureCode::Unsupported);
        }
        if (count != rows->beams.size())
            partition_fail(core::FailureCode::InvalidInput);
        const rd::ExternalSidecarPgLimits correspondence{
            {limits.geometry, nodes}, {nodes, 4 * nodes, 4 * nodes, nodes, work}, nodes, work};
        const CaseNastranReferenceInputLimits native_limits{
            {1, work, nodes},        {nodes, nodes, work},           {nodes, nodes, work},
            {nodes, work},           {nodes, nodes, work},           {limits.geometry, work, nodes},
            {limits.geometry, work}, {limits.geometry, work, nodes}, count};
        const auto imported = partition_take(
            CaseNastranReferenceInputs::prepare(source, binding, cards, limits, correspondence,
                                                native_limits, workspace, plan, nullptr));
        return prepare_case_beam_chain_reference(source, &imported, limits.geometry, plan);
    });
}
} // namespace uvlas::coupling::detail
