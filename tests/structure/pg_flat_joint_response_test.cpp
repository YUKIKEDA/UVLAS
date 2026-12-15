#include "../numerics/sparse_test_support.hpp"
#include "pg_flat_joint_response.hpp"
#include "pg_joint_fold.hpp"
#include "pg_joint_panel.hpp"

namespace {
using namespace pg_trace_test;
using namespace uvlas::structure::detail;
using pg_joint_panel::exact;
using pg_joint_panel::panel_at;
TEST_CASE("Three flat patches return a qualified static KKT response",
          "[V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][N4-04][N4-05][verification][negative]") {
    Fixture f;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    core::ResourcePlan plan{profile};
    auto limits = query_limits();
    limits.maximum_scalar_operations = 5000000000ULL;
    limits.maximum_partition_visits = 500000000;
    limits.algebra.maximum_value_bits = 65536;
    limits.algebra.maximum_work_bits = 262144;
    const Q h = Q{1} / 10;
    const auto zero = f.r("0"), one = f.r("1"), half = f.r("1", "2");
    const auto a = panel_at(1 - h, h, 0, 0, false, workspace, plan),
               b = panel_at(h, h, 1 - h, 0, false, workspace, plan),
               c = panel_at(Q{1} / 2, h, 1 - h / 2, h / 2, true, workspace, plan);
    const auto start = vertical_edges(f, a, 0, 1);
    const auto support = edge_spans(start, zero, one);
    const auto root = take(PgFullTrace::prepare_support(a, support, take(a.info()).identity,
                                                        a.reference_coordinates(), {limits, 100000},
                                                        workspace, plan));
    const auto ab = take(PgFullTrace::prepare(a, edge_spans(vertical_edges(f, a, 1, 1), zero, one),
                                              b, edge_spans(vertical_edges(f, b, 0, 1), zero, one),
                                              {limits, 100000}, workspace, plan));
    const auto bc = take(PgFullTrace::prepare_flat_branch(b, PgFlatSurface::Upper, half, c,
                                                          {limits, 100000}, workspace, plan));
    std::vector patches{PgConstraintPatchBinding{numerics::PatchId{1}, a},
                        PgConstraintPatchBinding{numerics::PatchId{2}, b},
                        PgConstraintPatchBinding{numerics::PatchId{3}, c}};
    std::vector traces{PgConstraintTraceBinding{PgConstraintId{1}, root, 0, {}},
                       PgConstraintTraceBinding{PgConstraintId{2}, ab, 0, core::Index{1}},
                       PgConstraintTraceBinding{PgConstraintId{3}, bc, 1, core::Index{2}}};
    auto global = take(PgGlobalConstraints::prepare(patches, traces, {limits, 3, 3, 8192, 200000},
                                                    workspace, plan));
    auto chart = take(
        PgSparseChart::prepare(std::move(global), {limits, 400, 400, 100000}, workspace, plan));
    const auto id = take(chart.identity());
    const auto law = take(PgShellElasticLaw::prepare(PgIsotropicElasticity{f.r("1000"), zero},
                                                     f.r("2"), limits, plan));
    const auto n = c.reference_coordinates().size();
    REQUIRE(a.reference_coordinates().size() == n);
    REQUIRE(b.reference_coordinates().size() == n);
    REQUIRE(chart.pivots().size() == 131);
    // Uniform unit resultant at s=1. Integrate the width cell and depth;
    // mean of z^2/2 on [-1/4,1/4] is 1/96.
    const auto* rank = take(take(c.conditioning().reference_basis())->rank());
    const auto rows = take(rank->rows());
    std::vector<PgCartesianExactPosition> load(3 * n);
    for (std::size_t j = 0; j < n; ++j) {
        Q weight{};
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto& row = rows[i];
            if (row.cell.first != 1 || row.powers.second % 2 || row.field == PgCoefficientField::P)
                continue;
            const auto coeff = take(c.conditioning().coefficient(
                {static_cast<core::Index>(j)}, static_cast<core::Index>(i), limits, plan));
            const Q scale = row.field == PgCoefficientField::C ? Q{1} / 96 : Q{1};
            weight += q(coeff) * scale / (2 * (row.powers.second + 1));
        }
        load[2 * n + j][0] = exact(f, weight);
    }
    const auto order = 3 * (load.size() + chart.pivots().size());
    sparse_test::Fixture model(static_cast<core::Index>(order));
    namespace ls = numerics::linear;
    constexpr ls::UnitDimensions m{1}, force{1, 1, -2};
    for (std::size_t i = 0; i < order; ++i) {
        model.unknown_units[i] = i < 3 * load.size() ? m : force;
        model.residual_units[i] = i < 3 * load.size() ? force : m;
    }
    const auto scales = model.scales();
    const auto precision = model.precision();
    auto accuracy = sparse_test::accuracy();
    accuracy.absolute_tolerance = 1e-9;
    accuracy.componentwise_backward_tolerance = 1e-10;
    auto backend = sparse_test::limits(static_cast<core::Index>(order), 1);
    backend.backend_memory = ls::EstimateAdmission{profile};
    const auto gap = f.r("1", "1000000000"), balance = f.r("1", "100000000"),
               work = f.r("1", "100000000");
    const PgFlatJointRequest request{scales,
                                     precision,
                                     accuracy,
                                     backend,
                                     core::RhsGeneration{21},
                                     core::NumericalGeneration{22},
                                     165000,
                                     1000000,
                                     gap,
                                     balance,
                                     work};
    const auto reject = [&](PgSparseChartIdentity identity, const auto& input,
                            const auto& parameters, const auto& arithmetic, std::uint64_t bytes) {
        core::ResourcePlan memory{bytes};
        const auto result = solve_pg_flat_joint_response(chart, input, law, {identity, load},
                                                         parameters, arithmetic, workspace, memory);
        REQUIRE_FALSE(result);
        return result.error().code;
    };
    auto stale = id;
    stale.bytes[0] ^= std::byte{1};
    CHECK(reject(stale, patches, request, limits, profile) == core::FailureCode::StaleGeneration);
    auto foreign = patches;
    foreign.front().id = numerics::PatchId{31};
    CHECK(reject(id, foreign, request, limits, profile) == core::FailureCode::StaleGeneration);
    model.residual_units.back() = force;
    CHECK(reject(id, patches, request, limits, profile) == core::FailureCode::InvalidInput);
    model.residual_units.back() = m;
    auto stopped = limits;
    stopped.cancellation = requested_stop_token();
    CHECK(reject(id, patches, request, stopped, profile) == core::FailureCode::Cancelled);
    CHECK(reject(id, patches, request, limits, 0) == core::FailureCode::ResourceExceeded);
    auto small = request;
    small.maximum_native_entries = 1;
    CHECK(reject(id, patches, small, limits, profile) == core::FailureCode::ResourceExceeded);
    const auto single = std::span{patches}.first(1);
    auto free_patch = take(
        PgGlobalConstraints::prepare(single, {}, {limits, 1, 1, 8192, 200000}, workspace, plan));
    const auto unsupported = take(
        PgSparseChart::prepare(std::move(free_patch), {limits, 400, 400, 100000}, workspace, plan));
    const ls::Scales first{scales.unknown.first(3 * n), scales.residual.first(3 * n),
                           scales.unknown_units.first(3 * n), scales.residual_units.first(3 * n),
                           scales.context};
    const PgFlatJointRequest detached{
        first,  precision, accuracy, backend, request.rhs, request.load_generation,
        165000, 1000000,   gap,      balance, work};
    const auto unanchored = solve_pg_flat_joint_response(
        unsupported, single, law, {take(unsupported.identity()), std::span{load}.first(n)},
        detached, limits, workspace, plan);
    REQUIRE_FALSE(unanchored);
    CHECK(unanchored.error().code == core::FailureCode::RankUnresolved);
    CHECK(take(chart.identity()) == id);
    const auto response = take(solve_pg_flat_joint_response(chart, patches, law, {id, load},
                                                            request, limits, workspace, plan));
    CHECK(response.chart == id);
    REQUIRE(response.displacement_metres.size() == load.size());
    REQUIRE(response.reaction_newtons.size() == load.size());
    const auto& original = chart.original();
    REQUIRE(response.original_multipliers_newtons.size() == original.original_rows().size());
    REQUIRE(response.gap_metres.size() == original.original_rows().size());
    REQUIRE(response.pivot_row_divisors.size() == chart.pivots().size());
    const auto& reaction = response.reaction_newtons;
    const auto& u = response.displacement_metres;
    using Triple = std::array<Q, 3>;
    std::vector<Triple> combined(load.size());
    Q joint_work{}, external{}, max_gap{}, max_residual{};
    const auto check = [&](const Q& x) { CHECK(abs(x) < q(balance)); };
    for (std::size_t s = 0; s < original.sources().size(); ++s) {
        const auto& source = original.sources()[s];
        std::array<Triple, 3> forces{}, moments{};
        Q face_work{};
        for (core::Index j = 0; j < source.rows; ++j) {
            const auto row = source.first_row + j;
            const auto index = static_cast<std::size_t>(row);
            Triple g{};
            for (const auto& entry : take(original.row(row))) {
                const auto i = static_cast<std::size_t>(entry.column);
                const auto panel = i / n, local = i % n;
                const auto& patch = patches.at(panel).patch;
                const auto& position = patch.reference_coordinates()[local];
                for (std::size_t d = 0; d < 3; ++d) {
                    const Q f_i = q(entry.coefficient) *
                                  q(response.original_multipliers_newtons.values()[index][d]);
                    combined[i][d] += f_i;
                    g[d] += q(entry.coefficient) * q(u.values()[i][d]);
                    face_work += q(u.values()[i][d]) * f_i;
                    forces.at(panel)[d] += q(patch.translation()[local]) * f_i;
                    moments.at(panel)[(d + 1) % 3] += q(position[(d + 2) % 3]) * f_i;
                    moments.at(panel)[(d + 2) % 3] -= q(position[(d + 1) % 3]) * f_i;
                }
            }
            for (std::size_t d = 0; d < 3; ++d) {
                CHECK(g[d] == q(response.gap_metres.values()[index][d]));
                max_gap = std::max(max_gap, Q{abs(g[d])});
                joint_work += g[d] * q(response.original_multipliers_newtons.values()[index][d]);
            }
        }
        CHECK(abs(face_work) < q(work));
        // Cut the structure at each joint and balance the uniform +x tip force.
        for (std::size_t j = 0; j < 3; ++j) {
            const int sign = s == j ? -1 : s == j + 1 ? 1 : 0;
            check(forces[j][0] - sign);
            check(forces[j][1]);
            check(forces[j][2]);
            check(moments[j][0]);
            check(moments[j][1] - sign * Q{11} / 20);
            check(moments[j][2] + sign * Q{1} / 10);
        }
    }
    REQUIRE(response.imbalance_newtons.size() == load.size());
    for (std::size_t i = 0; i < load.size(); ++i)
        for (std::size_t d = 0; d < 3; ++d) {
            CHECK(combined[i][d] == q(reaction.values()[i][d]));
            external += q(load[i][d]) * q(u.values()[i][d]);
            max_residual =
                std::max(max_residual, Q{abs(q(response.imbalance_newtons.values()[i][d]))});
        }
    CHECK(external == q(response.load_work_joules));
    CHECK(joint_work == q(response.constraint_work_joules));
    CHECK(max_gap < q(gap));
    CHECK(max_residual < q(balance));
    CHECK(abs(external - q(response.twice_strain_energy_joules)) < q(work));
    const auto expected = pg_fold::single_layer_response();
    CHECK(expected.gap < 1e-9);
    CHECK(expected.residual < 1e-8);
    const auto tip = external.convert_to<double>();
    const auto difference = std::abs(tip / expected.tip - 1);
    CAPTURE(tip, expected.tip, difference, max_gap.convert_to<double>(),
            max_residual.convert_to<double>(), joint_work.convert_to<double>());
    CHECK(difference < 1e-8);
    CHECK(take(chart.identity()) == id);
}
} // namespace
