#include "../numerics/sparse_test_support.hpp"
#include "pg_flat_elastic_action.hpp"
#include "pg_flat_joint_response.hpp"
#include "pg_joint_fold.hpp"
#include "pg_joint_panel.hpp"
#include "pg_sparse_scaled_elimination.hpp"
#include "pg_surface_row_translation.hpp"

namespace {
using namespace pg_trace_test;
using namespace uvlas::structure::detail;
using pg_joint_panel::exact;
using pg_joint_panel::panel_at;
void verify(int twentieths, std::size_t layers, core::Index mesh) {
    CAPTURE(twentieths, layers, mesh);
    Fixture f;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    core::ResourcePlan plan{profile};
    auto limits = query_limits();
    limits.maximum_scalar_operations = 5000000000ULL;
    limits.maximum_partition_visits = mesh == 4 ? 1000000000ULL : 500000000ULL;
    limits.algebra.maximum_value_bits = 65536;
    limits.algebra.maximum_work_bits = 262144;
    const Q h = Q{twentieths} / 20, depth = h / layers;

    for (std::size_t j_layer = 0; j_layer < layers; ++j_layer) {
        const Q offset = (2 * j_layer + 1) * depth / 2;
        const auto c =
            panel_at(Q{1} / 2, depth, 1 - h + offset, h / 2, true, workspace, plan, mesh);
        const auto n = c.reference_coordinates().size();
        std::vector<PgCartesianExactPosition> load(n);
        const auto* rank = take(take(c.conditioning().reference_basis())->rank());
        const auto rows = take(rank->rows());

        Q resultant{}, moment_y{}, moment_z{};
        for (std::size_t j = 0; j < n; ++j) {
            Q weight{};
            for (std::size_t i = 0; i < rows.size(); ++i) {
                const auto& row = rows[i];
                if (row.cell.first != 2 * mesh - 1 || row.powers.second % 2 ||
                    row.field == PgCoefficientField::P)
                    continue;
                const auto coeff = take(c.conditioning().coefficient(
                    {static_cast<core::Index>(j)}, static_cast<core::Index>(i), limits, plan));
                const Q scale =
                    row.field == PgCoefficientField::C ? Q{25} * depth * depth / 24 : Q{1};
                weight += q(coeff) * scale / (2 * mesh * (row.powers.second + 1));
            }
            load[j][0] = exact(f, weight / layers);
            const auto force_x = q(load[j][0]);
            resultant += force_x * q(c.translation()[j]);
            moment_y += force_x * q(c.reference_coordinates()[j][2]);
            moment_z -= force_x * q(c.reference_coordinates()[j][1]);
        }
        REQUIRE(resultant == Q{1} / layers);
        REQUIRE(moment_y == (1 + h) / (2 * layers));
        REQUIRE(moment_z == -Q{1} / (10 * layers));
    }
}
} // namespace
TEST_CASE("Load 2 4 1", "[V-JOINT][verification]") {
    verify(1, 4, 2);
}
TEST_CASE("Load 2 4 2", "[V-JOINT][verification]") {
    verify(2, 4, 2);
}
TEST_CASE("Load 4 1 1", "[V-JOINT][verification]") {
    verify(1, 1, 4);
}
TEST_CASE("Load 4 1 2", "[V-JOINT][verification]") {
    verify(2, 1, 4);
}
TEST_CASE("Load 4 2 1", "[V-JOINT][verification]") {
    verify(1, 2, 4);
}
TEST_CASE("Load 4 2 2", "[V-JOINT][verification]") {
    verify(2, 2, 4);
}
TEST_CASE("Load 4 4 1", "[V-JOINT][verification]") {
    verify(1, 4, 4);
}
TEST_CASE("Load 4 4 2", "[V-JOINT][verification]") {
    verify(2, 4, 4);
}
