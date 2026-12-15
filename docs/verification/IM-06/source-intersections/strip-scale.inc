#include <iostream>
TEST_CASE("Planar strip sizing", "[IO4-04]") {
    for (const std::uint64_t n : {4U, 16U, 64U}) {
        Fixture f;
        core::ResourcePlan plan{budget};
        const auto target = gmsh_bound_target(f, plan, false);
        std::vector<PgPartitionPoint> points;
        std::vector<std::array<ExternalPgCorner, 4>> rows;
        std::vector<ExternalPgFace> faces;
        std::vector<std::uint64_t> tags;
        const auto m = 2 * (n + 1);
        const auto count = std::to_string(m);
        std::string text = "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$Nodes\n1 " + count + " 1 " +
                           count + "\n2 17 0 " + count + "\n";
        for (std::uint64_t i = 1; i <= m; ++i)
            text += std::to_string(i) + "\n";
        for (std::uint64_t i = 0; i <= n; ++i) {
            const auto x = std::to_string(i * 1000000 / n);
            text += x + "e-3 0 0\n" + x + "e-3 1000 0\n";
            for (auto y : {"0", "1"})
                points.push_back(
                    PgPartitionPoint{f.r(std::to_string(i), std::to_string(n)), f.r(y)});
        }
        const auto size = std::to_string(n);
        text += "$EndNodes\n$Elements\n1 " + size + " 1 " + size + "\n2 17 3 " + size + "\n";
        for (std::uint64_t i = 0; i < n; ++i) {
            const auto k = i * 2;
            text += std::to_string(i + 1);
            for (auto id : {k + 1, k + 3, k + 4, k + 2})
                text += " " + std::to_string(id);
            text += "\n";
            rows.push_back(
                {ExternalPgCorner{k + 1, points[k]}, ExternalPgCorner{k + 3, points[k + 2]},
                 ExternalPgCorner{k + 4, points[k + 3]}, ExternalPgCorner{k + 2, points[k + 1]}});
        }
        text += "$EndElements\n";
        for (std::uint64_t i = 0; i < n; ++i) {
            tags.push_back(i + 1);
            faces.emplace_back(i + 1, Winding::Forward, rows[i]);
        }
        const auto raw = snapshot(text, SourceId{17}, ReferenceRole::GmshMesh, plan);
        const auto msh =
            take(GmshMesh::prepare(raw, {65536, 0, 0, 0, 256, 256, 1000000}, plan, {}));
        const auto topology =
            take(GmshSurfaceTopology::prepare(msh, tags, {n, 4 * n, 4 * n, 1, 1000000}, plan, {}));
        const auto result = GmshPgBounds::prepare(target, msh, topology, SiLengthUnit::Millimetre,
                                                  faces, {{reference_limits(), n}, 5000000}, plan);
        REQUIRE(result);
        const auto sample = take(result->view());
        const auto& w = sample.chart_work;
        std::cout << n << " " << w.scalar_operations << " " << w.partition_visits << " "
                  << w.allocated_owned_payload_bytes << " " << sample.directed_work << "\n";
    }
}
