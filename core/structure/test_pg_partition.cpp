#include "structure/pg_partition.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <utility>

namespace {
using namespace uvlas::structure;
using uvlas::numeric::Code;
using Q = Rational;
using Domain = std::vector<PgPoint>;
constexpr PgPartitionLimits budget{1000, 10000, 10000, 1'000'000, 10'000'000, 4096, 128};
Domain square() {
    return {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
}
PgRank basis(const Domain& domain, unsigned n = 1) {
    const auto d =
        PgDictionary::make({n, 0, 1, 0, {}}, {21, 933, 10'000'000, 1'000'000, 2'000'000'000});
    REQUIRE(d);
    auto rank = PgRank::make(*d, domain, {100, 10000, 1'000'000'000, 128, 4});
    REQUIRE(rank);
    return std::move(*rank);
}
PgMesh mesh() {
    // H=(1+max(s,t))/8. Split only the upper triangle at the
    // diagonal midpoint; its T-junction must split both traces.
    return {{{0, 0}, {1, 0}, {1, 1}, {0, 1}, {Q(1, 2), Q(1, 2)}},
            {Q(1, 8), Q(1, 4), Q(1, 4), Q(1, 4), Q(3, 16)},
            {{0, 1, 2}, {0, 3, 4}, {4, 2, 3}},
            {{11, -1, -Q(1, 3)}, {19, -Q(1, 3), 1}},
            {{"rim", {Q(3, 4), 0}, {Q(1, 4), 0}}, {"base", {0, 0}, {1, 0}}},
            {{33, 2, {0, Q(1, 3)}, {1, Q(2, 3)}}}};
}
Q thickness(const PgPoint& p) {
    return (1 + std::max(p.s, p.t)) / 8;
}
Q exact(const PgRadical& v) {
    return v.a + v.b;
}
void check(const PgRank& rank, const PgPartitionData& d) {
    const PgFrame frame{{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, {0, 0, 0}, 1};
    REQUIRE(d.cells.size() == 4);
    for (const auto& cell : d.cells) {
        REQUIRE(cell.area == Q(1, 4));
        REQUIRE(cell.components == 1);
    }
    REQUIRE(d.volumes.size() == 2 * d.triangles.size());
    REQUIRE(d.horizontal.size() == 2 * d.volumes.size());
    std::array<Q, 2> volume{};
    std::array<Q, 4> area{};
    Q perimeter = 0, side_area = 0, flux = 0, duplicate = 0;
    for (std::size_t i = 0; i < d.volumes.size(); ++i) {
        const auto& v = d.volumes[i];
        const auto& tri = d.triangles.at(i / 2);
        REQUIRE(tri.twice_area > 0);
        REQUIRE(tri.piece == v.piece);
        REQUIRE(v.layer == (i % 2 == 0 ? 11 : 19));
        REQUIRE(v.lower == (i % 2 == 0 ? Q(-1) : -Q(1, 3)));
        REQUIRE(v.upper == (i % 2 == 0 ? -Q(1, 3) : Q(1)));
        for (unsigned j = 0; j < 3; ++j) {
            REQUIRE(v.vertices[j] == d.vertices.at(tri.vertices[j]));
            REQUIRE(v.thickness[j] == thickness(v.vertices[j]));
        }
        const auto center =
            pg_reference(rank, {0}, frame, v, {Q(1, 3), Q(1, 3), Q(1, 2)}, {10000, 4096});
        REQUIRE(center);
        REQUIRE(exact(center->determinant) == thickness(center->chart) / 2);
        volume[i % 2] += exact(center->determinant) * (v.upper - v.lower) * tri.twice_area / 2;
        for (unsigned j = 0; j < 2; ++j) {
            const auto& face = d.horizontal[2 * i + j];
            REQUIRE(face.volume == i);
            REQUIRE(face.upper == (j == 1));
            REQUIRE(face.zeta == (j == 1 ? v.upper : v.lower));
            REQUIRE(face.exterior == (abs(face.zeta) == 1));
            area[2 * (i % 2) + j] += tri.twice_area / 2;
        }
    }
    // Integrate the two affine pieces analytically: E[max(s,t)]=2/3.
    REQUIRE(volume[0] == Q(5, 72));
    REQUIRE(volume[1] == Q(5, 36));
    for (const auto& a : area)
        REQUIRE(a == 1);
    std::size_t exterior = 0;
    for (const auto& edge : d.edges) {
        REQUIRE(edge.first < edge.second);
        REQUIRE(edge.domain.has_value() == (edge.left.has_value() != edge.right.has_value()));
        if (!edge.domain) {
            REQUIRE(edge.named.empty());
            continue;
        }
        ++exterior;
        REQUIRE(edge.domain->forward == (edge.left.has_value() != d.clockwise));
        if (edge.named.size() == 2) {
            REQUIRE_FALSE(edge.named[0].forward);
            REQUIRE(edge.named[1].forward);
            duplicate += d.vertices[edge.second].s - d.vertices[edge.first].s;
        }
    }
    REQUIRE(duplicate == Q(1, 2));
    REQUIRE(d.lateral.size() == 2 * exterior);
    for (const auto& face : d.lateral) {
        const auto& e = d.edges.at(face.edge);
        REQUIRE(e.domain);
        const auto& layer = d.mesh.layers.at(face.layer_index);
        const auto& a = d.vertices.at(e.left ? e.first : e.second);
        const auto& b = d.vertices.at(e.left ? e.second : e.first);
        const auto& v = d.volumes.at(face.volume);
        REQUIRE(v.layer == layer.id);
        REQUIRE(v.piece == face.piece);
        const auto& u = face.start_uv;
        const auto& w = face.end_uv;
        const PgVolumeLocation middle{(u.s + w.s) / 2, (u.t + w.t) / 2, Q(1, 2)};
        const auto at = pg_reference(rank, {0}, frame, v, middle, {10000, 4096});
        REQUIRE(at);
        REQUIRE(at->chart == PgPoint{(a.s + b.s) / 2, (a.t + b.t) / 2});
        REQUIRE(at->thickness == (face.start_thickness + face.end_thickness) / 2);
        REQUIRE(face.start_thickness == thickness(a));
        REQUIRE(face.end_thickness == thickness(b));
        REQUIRE(face.delta.s == b.s - a.s);
        REQUIRE(face.delta.t == b.t - a.t);
        const Q ds = abs(face.delta.s) + abs(face.delta.t);
        const Q weight = (layer.upper - layer.lower) / 2;
        flux += weight * (a.s * face.delta.t - a.t * face.delta.s);
        perimeter += weight * ds;
        side_area += weight * ds * (face.start_thickness + face.end_thickness) / 2;
    }
    REQUIRE(perimeter == 4);
    REQUIRE(flux == 2);
    REQUIRE(side_area == Q(7, 8));
}
TEST_CASE("PG volumes and both face families share one exact arrangement", "[pg][SH-D07]") {
    for (const bool clockwise : {false, true}) {
        auto domain = square();
        if (clockwise)
            std::ranges::reverse(domain);
        const auto rank = basis(domain);
        auto input = mesh();
        const auto result = PgPartition::make(rank, input, budget);
        REQUIRE(result);
        input.nodes.clear();
        REQUIRE(result->data().clockwise == clockwise);
        check(rank, result->data());
    }
}
TEST_CASE("PG partition preserves disconnected components, closed contacts and tiny areas",
          "[pg][SH-D07]") {
    const Q h = Q(1, 8);
    const Domain shape{{0, 0},     {1, 0},     {1, h},     {h, h},
                       {h, 3 * h}, {1, 3 * h}, {1, 4 * h}, {0, 4 * h}};
    auto m = mesh();
    m.boundaries.clear();
    const auto domain = basis(shape);
    const auto result = PgPartition::make(domain, m, budget);
    REQUIRE(result);
    const auto& cells = result->data().cells;
    REQUIRE(cells[0].components == 1);
    REQUIRE(cells[0].area == Q(5, 32));
    REQUIRE(cells[2].components == 2);
    REQUIRE(cells[2].area == Q(1, 8));
    for (const unsigned i : {1U, 3U}) {
        REQUIRE(cells[i].area == 0);
        REQUIRE(cells[i].components == 0);
        REQUIRE_FALSE(cells[i].contacts.empty());
    }
    // The two adjacent cells meet the patch only at single vertices.
    const auto corner = basis({{0, 0}, {Q(1, 2), 0}, {0, Q(1, 2)}});
    const auto contact = PgPartition::make(corner, m, budget);
    REQUIRE(contact);
    for (const unsigned i : {1U, 2U}) {
        const auto& cell = contact->data().cells.at(i);
        REQUIRE(cell.area == 0);
        REQUIRE(cell.contacts.size() == 2);
        const PgPoint expected = i == 1 ? PgPoint{0, Q(1, 2)} : PgPoint{Q(1, 2), 0};
        for (const auto& c : cell.contacts) {
            REQUIRE(c.start == expected);
            REQUIRE(c.end == expected);
        }
    }
    REQUIRE(contact->data().cells.at(3).contacts.empty());
    const Q tiny(1, boost::multiprecision::cpp_int(1) << 180);
    const auto thin = basis({{0, 0}, {tiny, 0}, {0, tiny}});
    const auto sliver = PgPartition::make(thin, m, budget);
    REQUIRE(sliver);
    REQUIRE(sliver->data().cells.front().area == tiny * tiny / 2);
}
TEST_CASE("PG rejects gaps, overlaps, discontinuities and invalid boundary traces",
          "[pg][SH-D07]") {
    const auto b = basis(square());
    const auto reject = [&](const PgMesh& m, Code code) {
        const auto result = PgPartition::make(b, m, budget);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
    };
    auto m = mesh();
    m.triangles.pop_back();
    reject(m, Code::GeometryInvalid);
    m = mesh();
    m.triangles.push_back({0, 1, 2});
    reject(m, Code::GeometryInvalid);
    m = mesh();
    m.thickness[4] += Q(1, 4096);
    reject(m, Code::GeometryInvalid);
    m = mesh();
    m.thickness[4] = 0;
    reject(m, Code::InvalidInput);
    m = mesh();
    m.triangles[2][0] = 77;
    reject(m, Code::InvalidInput);
    m = mesh();
    m.layers[1].lower = 0;
    reject(m, Code::InvalidInput);
    m = mesh();
    m.layers[1].lower = -Q(1, 2);
    reject(m, Code::InvalidInput);
    m = mesh();
    m.boundaries[1].name = "rim";
    reject(m, Code::GeometryInvalid);
    m = mesh();
    m.boundaries[1].end = {1, 1};
    reject(m, Code::GeometryInvalid);
    m = mesh();
    m.boundaries[0].name = "\xc0\x80";
    reject(m, Code::InvalidInput);
    m = mesh();
    m.cuts[0].end = m.cuts[0].start;
    reject(m, Code::InvalidInput);
}
TEST_CASE("PG owns ordered provenance and enforces inclusive budgets", "[pg][N4-02][N4-08]") {
    const auto b = basis(square());
    auto m = mesh();
    const auto result = PgPartition::make(b, m, budget);
    REQUIRE(result);
    const auto& d = result->data();
    auto cap = budget;
    cap.lines = d.lines.size();
    cap.vertices = d.vertices.size();
    cap.records = d.records;
    cap.visits = d.visits;
    cap.text_bytes = 7;
    const auto second = PgPartition::make(b, m, cap);
    REQUIRE(second);
    REQUIRE(second->data().identity == d.identity);
    REQUIRE(second->data().vertices == d.vertices);
    for (auto field :
         {&PgPartitionLimits::lines, &PgPartitionLimits::vertices, &PgPartitionLimits::records,
          &PgPartitionLimits::visits, &PgPartitionLimits::text_bytes,
          &PgPartitionLimits::integer_bits, &PgPartitionLimits::pieces}) {
        auto small = cap;
        if (field == &PgPartitionLimits::integer_bits || field == &PgPartitionLimits::pieces)
            small.*field = 1;
        else
            --(small.*field);
        const auto failed = PgPartition::make(b, m, small);
        REQUIRE_FALSE(failed);
        REQUIRE(failed.error().code == Code::ResourceExceeded);
    }
    const std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = PgPartition::make(b, m, budget, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    ++m.cuts.front().version;
    const auto changed = PgPartition::make(b, m, budget);
    REQUIRE(changed);
    REQUIRE(changed->data().identity != d.identity);
    REQUIRE(changed->data().vertices == d.vertices);
    REQUIRE(d.mesh.cuts.front().version == 2);
}
TEST_CASE("Refined half-cell grids conserve the exact physical measure", "[pg][SH-D07]") {
    for (const unsigned n : {2U, 4U}) {
        CAPTURE(n);
        const auto b = basis(square(), n);
        auto m = mesh();
        m.boundaries[0].name = "翼";
        const auto result = PgPartition::make(b, m, budget);
        REQUIRE(result);
        const auto& d = result->data();
        REQUIRE(d.cells.size() == 4 * n * n);
        Q physical = 0;
        for (const auto& cell : d.cells) {
            REQUIRE(cell.components == 1);
            REQUIRE(cell.area == Q(1, 4 * n * n));
        }
        for (std::size_t i = 0; i < d.volumes.size(); ++i) {
            const auto& v = d.volumes[i];
            const auto& h = v.thickness;
            physical +=
                (h[0] + h[1] + h[2]) * (v.upper - v.lower) * d.triangles[i / 2].twice_area / 12;
        }
        REQUIRE(physical == Q(5, 24));
    }
}
} // namespace
