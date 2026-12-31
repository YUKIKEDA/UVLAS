#include "io/pg_patch.hpp"
#include "io/prepare_static_plate.hpp"
#include "io/static_execution.hpp"
#include "io/static_numerics.hpp"
#include "io/static_observations.hpp"
#include "structure/pg_spar.hpp"

#include <boost/math/quadrature/gauss.hpp>
#include <catch2/catch_test_macros.hpp>

#include <bit>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <string>
#include <tuple>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;

TEST_CASE("Clamped plate input owns the quantity evidence", "[CS-03]") {
    STATIC_REQUIRE(!std::is_copy_constructible_v<StaticPlate>);
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<StaticPlate>);
}
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
using Text = std::string_view;
constexpr TokenLimits tokens{4096, 4096, 16, 1000000};
constexpr CatalogLimits limits{tokens, 128, 1000000, 10000, 10000, 10000, 2048, 1000000};
std::string file(const std::string& name) {
    std::ifstream in(std::filesystem::path(UVLAS_PLATE_INPUTS) / name, std::ios::binary);
    REQUIRE(in.good());
    return {std::istreambuf_iterator<char>{in}, {}};
}
InputDocument read(Text source, Envelope kind = Envelope::Case) {
    DocumentBudget budget{500000000};
    std::optional<InputDiagnostic> diag;
    auto doc = read_document(
        std::as_bytes(std::span{source}), {13}, kind,
        {1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000},
        budget, diag);
    REQUIRE(doc);
    return std::move(*doc);
}
FieldCatalog scan(Text source) {
    DocumentBudget budget{500000000};
    std::optional<CatalogIssue> diag;
    auto catalog = catalog_fields(read(source), limits, budget, {}, diag);
    if (diag)
        FAIL(diag->family << " at " << diag->node);
    REQUIRE(catalog);
    return std::move(*catalog);
}
constexpr StaticPlateLimits cap{{tokens, 10000, 2048, 1000000, 100000000, 10000000, 10000000, 512},
                                {tokens, {16384, 100000}, 100000},
                                1000000};
PgPatchLimits patch_limits() {
    return {cap.match,
            cap.each,
            1000000,
            {21, 933, 10000000, 1000000, 2000000000},
            {16, 1000, 100000000000ULL, 128, 4, uvlas::structure::PgRank::denominator_bytes()},
            {200, 5000, 5000, 100000, 10000000, 4096, 128}};
}
auto patch(const std::string& label, std::uint64_t id = 1) {
    auto catalog = scan(file(label + ".json"));
    auto request = read(file(label + ".si"), Envelope::SiRequirements);
    DocumentBudget budget{500000000};
    std::optional<PgPatchIssue> issue;
    auto result = prepare_pg_patch(catalog, request, id, patch_limits(), budget, {}, issue);
    if (issue && issue->requirements) {
        const auto& d = *issue->requirements;
        FAIL(static_cast<int>(d.field)
             << " " << d.target.value_or(999999) << " " << Text(d.path.get(), d.length));
    }
    REQUIRE(issue.has_value() == !result.has_value());
    return result;
}
TEST_CASE("PG Case geometry and eight layers survive the input lifetime", "[CS-02][SH-D05]") {
    auto result = patch("patch-valid");
    if (!result)
        FAIL(result.error().operation.data() << " " << static_cast<int>(result.error().code));
    const auto& rank = result->rank.data();
    REQUIRE(result->frame.length == Rational(3, 40));
    REQUIRE(rank.graph.sweep == Rational(0x1.74b49cf3902d4p-2));
    REQUIRE(rank.graph.width == Rational(4, 3));
    REQUIRE(rank.graph.height.size() == 4);
    REQUIRE(rank.graph.height.at({1, 0}) == Rational(8, 75));
    REQUIRE(rank.graph.height.at({0, 1}) == Rational(1, 25));
    REQUIRE(rank.graph.height.at({2, 0}) == Rational(-2, 75));
    REQUIRE(rank.graph.height.at({1, 1}) == Rational(-1, 300));
    REQUIRE(rank.domain[2].s == Rational(31, 32));
    const auto& partition = result->partition.data();
    REQUIRE(partition.mesh.layers.size() == 8);
    REQUIRE(partition.mesh.layers[5].upper == Rational(1, 2));
    REQUIRE(partition.mesh.thickness[0] == Rational(1, 1000));
    REQUIRE(partition.mesh.nodes == rank.domain);
    REQUIRE(partition.volumes.size() == 8 * partition.triangles.size());
    REQUIRE_FALSE(partition.volumes.empty());
    for (auto name : {"zero", "millimetres"}) {
        auto flat = patch(name);
        REQUIRE(flat);
        REQUIRE(flat->frame.length == 1);
        REQUIRE(flat->partition.data().mesh.thickness.front() == Rational(1, 50));
    }
    auto other = patch("shifted", 81);
    REQUIRE(other);
    REQUIRE(other->frame.origin[1] == -3);
    REQUIRE(other->rank.data().graph.x0 == Rational(-1, 2));
}
TEST_CASE("PG Case rejects inconsistent geometry and exhausted stages", "[CS-03][SH-D05]") {
    for (auto name : {"patch-degree", "patch-duplicate", "patch-index", "patch-frame"}) {
        CAPTURE(name);
        auto result = patch(name);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code ==
                (Text(name) == "patch-frame" ? Code::GeometryInvalid : Code::InvalidInput));
    }
    REQUIRE_FALSE(patch("shifted", 1));
    auto catalog = scan(file("zero.json"));
    auto request = read(file("zero.si"), Envelope::SiRequirements);
    std::optional<PgPatchIssue> issue;
    auto check = [&](const InputDocument& si, PgPatchLimits l, std::stop_token stop = {}) {
        DocumentBudget budget{500000000};
        return prepare_pg_patch(catalog, si, 1, l, budget, stop, issue);
    };
    auto l = patch_limits();
    REQUIRE_FALSE(check(read(file("plus.si"), Envelope::SiRequirements), l));
    REQUIRE(issue->requirements);
    std::stop_source cancelled;
    cancelled.request_stop();
    const auto stopped = check(request, l, cancelled.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    for (unsigned stage = 0; stage < 4; ++stage) {
        auto small = l;
        if (stage == 0)
            small.actions = 0;
        if (stage == 1)
            small.dictionary.terms = 0;
        if (stage == 2)
            small.rank.actions = 0;
        if (stage == 3)
            small.partition.visits = 0;
        const auto denied = check(request, small);
        REQUIRE_FALSE(denied);
        REQUIRE(denied.error().code == Code::ResourceExceeded);
    }
    REQUIRE(check(request, l));
    REQUIRE_FALSE(issue);
}
auto wing_tiles(bool tail) {
    using uvlas::structure::shell::WingTile;
    std::vector<WingTile> out;
    for (unsigned row = 0; row < (tail ? 7U : 16U); ++row)
        for (unsigned col = 0; col < 4; ++col) {
            const auto name = std::string(tail ? "mass-tail-" : "mass-main-") +
                              std::to_string(row) + "-" + std::to_string(col);
            CAPTURE(name);
            auto catalog = scan(file(name + ".json"));
            auto si = read(file(name + ".si"), Envelope::SiRequirements);
            DocumentBudget budget{500000000};
            std::optional<PgPatchIssue> issue;
            auto result = read_wing_tile(catalog, si, 1, patch_limits(), budget, {}, issue);
            REQUIRE(result);
            REQUIRE_FALSE(issue);
            REQUIRE(result->density == 1600);
            out.push_back(std::move(*result));
        }
    return out;
}
template <unsigned Columns = 4>
auto with_wing_inputs(const std::string& stem, std::size_t count, const auto& inspect,
                      Text old_text = {}, Text new_text = {}) {
    static_assert(Columns == 4 || Columns == 5);
    constexpr unsigned quantities = Columns == 4 ? 50000 : 60000;
    DocumentBudget budget{500000000};
    auto large = [&](const std::string& raw, Envelope kind) {
        std::optional<InputDiagnostic> issue;
        auto doc = read_document(std::as_bytes(std::span{raw}), {13}, kind,
                                 {8000000, 128, 1000000, 500000, 2048, 256, 8000000,
                                  Admission::EstimateAdmission, 2147483648ULL},
                                 budget, issue);
        if (!doc)
            FAIL("document " << stem << " code " << static_cast<int>(doc.error().code) << " quota "
                             << (issue && issue->quota ? static_cast<int>(*issue->quota) : -1));
        return std::move(*doc);
    };
    std::optional<CatalogIssue> diagnostic;
    auto raw = file(stem + ".json");
    if (!old_text.empty()) {
        auto pos = raw.find(old_text);
        REQUIRE(pos != std::string::npos);
        REQUIRE(old_text.size() == new_text.size());
        raw.replace(pos, old_text.size(), new_text);
    }
    auto catalog = catalog_fields(large(raw, Envelope::Case),
                                  {tokens, 128, 100000000, 10000, 10000, quantities, 2048, 4000000},
                                  budget, {}, diagnostic);
    if (!catalog) {
        if (diagnostic)
            FAIL(diagnostic->family << " " << diagnostic->node);
        FAIL("catalog " << static_cast<int>(catalog.error().code));
    }
    REQUIRE(catalog->quantities().size() == count);
    auto request = file(stem + ".si");
    if (!old_text.empty()) {
        constexpr Text prefix = R"("source_sha256":")";
        const auto pos = request.find(prefix);
        REQUIRE(pos != std::string::npos);
        constexpr Text alphabet = "0123456789abcdef";
        std::string hex;
        const auto identity = catalog->identity();
        for (auto byte : identity->digest) {
            hex.push_back(alphabet[byte / 16]);
            hex.push_back(alphabet[byte % 16]);
        }
        request.replace(pos + prefix.size(), 64, hex);
    }
    auto si = large(request, Envelope::SiRequirements);
    auto cap_skin = patch_limits();
    cap_skin.match = {tokens, quantities, 2048, 8000000, 100000000, 10000000, 50000000, 512};
    std::array<std::uint64_t, 16 * Columns> main_ids{};
    std::array<std::uint64_t, 7 * Columns> tail_ids{};
    for (unsigned i = 0; i < main_ids.size(); ++i)
        main_ids[i] = 1 + i;
    for (unsigned i = 0; i < tail_ids.size(); ++i)
        tail_ids[i] = 1 + main_ids.size() + i;
    const std::array layout{PgSkinLayout{16, Columns, main_ids},
                            PgSkinLayout{7, Columns, tail_ids}};
    std::optional<PgPatchIssue> issue;
    return inspect(catalog, si, layout, cap_skin, budget, issue, main_ids, tail_ids);
}
PgCaseSkins combined_skins() {
    return with_wing_inputs(
        "wing", 40856,
        [](const auto& catalog, const auto& si, const auto& layout, auto cap_skin, auto& budget,
           auto& issue, const auto& main_ids, auto& tail_ids) {
            auto result = read_wing_skins(*catalog, si, layout, cap_skin, budget, {}, issue);
            if (!result) {
                if (issue && issue->requirements) {
                    const auto& d = *issue->requirements;
                    FAIL("match " << static_cast<int>(d.field) << " " << d.target.value_or(999999)
                                  << " " << Text(d.path.get(), d.length));
                }
                FAIL("tile " << (issue ? issue->node.value_or(-1) : -1) << " "
                             << static_cast<int>(result.error().code) << " "
                             << result.error().operation.data());
            }
            REQUIRE_FALSE(issue);
            REQUIRE(result->source.digest == catalog->identity()->digest);
            REQUIRE(result->requirements.digest == si.identity()->digest);
            REQUIRE(result->skins.size() == 2);
            // A repeated physical shell across two wings would otherwise add
            // its mass twice even if the total slot count is still correct.
            tail_ids[0] = main_ids[0];
            DocumentBudget duplicate_budget{500000000};
            const auto duplicate =
                read_wing_skins(*catalog, si, layout, cap_skin, duplicate_budget, {}, issue);
            REQUIRE_FALSE(duplicate);
            REQUIRE(duplicate.error().code == Code::InvalidInput);
            tail_ids[0] = 65;
            for (unsigned wing = 0; wing < 2; ++wing) {
                const auto& group = result->skins[wing];
                REQUIRE(group.bindings.size() == layout[wing].shells.size());
                REQUIRE(group.tiles.size() == group.bindings.size());
                for (unsigned j = 0; j < group.bindings.size(); ++j) {
                    const auto& binding = group.bindings[j];
                    const auto id = layout[wing].shells[j];
                    REQUIRE(binding.shell == id);
                    REQUIRE(binding.geometry == 1000 + id);
                    REQUIRE(binding.layers.size() == 8);
                    for (unsigned k = 0; k < 8; ++k) {
                        const auto& layer = binding.layers[k];
                        REQUIRE(layer.id == 8 * (id - 1) + k + 1);
                        REQUIRE(layer.lower == Rational(k, 4) - 1);
                        REQUIRE(layer.upper == Rational(k + 1, 4) - 1);
                    }
                }
            }
            return std::move(*result);
        });
}
TEST_CASE("A single Case rejects missing or duplicated skin assignments", "[CS-03][CN-D06]") {
    auto catalog = scan(file("patch-valid.json"));
    const auto si = read(file("patch-valid.si"), Envelope::SiRequirements);
    const std::array<std::uint64_t, 1> ids{1}, missing{2};
    const PgSkinLayout one{1, 1, ids};
    auto attempt = [&](std::span<const PgSkinLayout> groups, PgPatchLimits l,
                       std::stop_token stop = {}) {
        DocumentBudget budget{500000000};
        std::optional<PgPatchIssue> issue;
        auto result = read_wing_skins(catalog, si, groups, l, budget, stop, issue);
        REQUIRE(issue.has_value() != result.has_value());
        return result;
    };
    REQUIRE(attempt(std::array{one}, patch_limits()));
    REQUIRE_FALSE(attempt(std::array{one, one}, patch_limits()));
    REQUIRE_FALSE(attempt(std::array{PgSkinLayout{1, 1, missing}}, patch_limits()));
    REQUIRE_FALSE(attempt(std::array{PgSkinLayout{2, 1, ids}}, patch_limits()));
    REQUIRE_FALSE(attempt({}, patch_limits()));
    auto small = patch_limits();
    small.actions = 5;
    const auto failure = attempt(std::array{one}, small);
    REQUIRE_FALSE(failure);
    REQUIRE(failure.error().code == Code::ResourceExceeded);
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = attempt(std::array{one}, patch_limits(), cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
}
namespace spar_test {
using namespace uvlas::structure::shell;
namespace beam = uvlas::structure::beam;
using S = Scalar;
using Directions = std::array<beam::Increment, 6>;
Directions rigid(const SparSegment& seg) {
    Directions modes{};
    for (unsigned i = 0; i < 2; ++i) {
        const auto p = seg.element.point(seg.nodes, i * seg.length, 0, 0, {});
        REQUIRE(p);
        for (unsigned j = 0; j < 3; ++j) {
            modes[j][6 * i + j] = 1;
            const unsigned k = (j + 1) % 3, l = (j + 2) % 3;
            modes[j + 3][6 * i + k] = -p->position[l];
            modes[j + 3][6 * i + l] = p->position[k];
            for (unsigned r = 0; r < 3; ++r)
                modes[j + 3][6 * i + 3 + r] = p->rotation[j][r];
        }
    }
    return modes;
}
void compare_tile(const WingTile& tile, const SparTrace& p) {
    const auto& g = tile.graph;
    const S width(g.width), skew(g.sweep), length(tile.frame.length);
    const S u = p.s, v = p.t;
    REQUIRE(u >= 0);
    REQUIRE(u <= 1 + (S(tile.tip_width) - 1) * v);
    S z{}, du{}, dv{};
    for (const auto& [exp, value] : g.height) {
        const auto [i, j] = exp;
        z += S(value) * pow(u, i) * pow(v, j);
        if (i)
            du += i * S(value) * pow(u, i - 1) * pow(v, j);
        if (j)
            dv += j * S(value) * pow(u, i) * pow(v, j - 1);
    }
    const S gx = du / width, gy = dv - skew * gx;
    const S h = S(tile.thickness) / (2 * sqrt(1 + gx * gx + gy * gy));
    const Vec point{S(tile.frame.origin[0]) + length * (S(g.x0) + width * u + skew * v) + h * gx,
                    S(tile.frame.origin[1]) + length * v + h * gy,
                    S(tile.frame.origin[2]) + length * z - h};
    for (unsigned i = 0; i < 3; ++i)
        REQUIRE(abs(point[i] - p.position[i]) < S("2e-16"));
}
S verify_trace(const PgSparMesh& mesh, const WingGrid& grid, unsigned row, const Directions& modes,
               const S& squared_tolerance) {
    const auto& seg = mesh.segments()[row];
    S peak{};
    for (unsigned i = 0; i <= 2; ++i)
        for (int side = -1; side <= 1; ++side) {
            const S t = S(i) / 2;
            const auto trace = mesh.trace(row, t, S(".002") * side);
            REQUIRE(trace);
            const auto& p = *trace;
            REQUIRE(p.row == row);
            if (side != 0)
                REQUIRE(p.column == (side > 0 ? 0U : 1U));
            compare_tile(grid.tiles[4 * row + p.column], p);
            const auto response = seg.element.attachment(seg.nodes, p.coordinate, p.eta, modes[5]);
            REQUIRE(response);
            for (unsigned j = 0; j < 3; ++j)
                REQUIRE(abs(response->position[j] - p.position[j]) < S("1e-70"));
            REQUIRE(abs(response->velocity[0] + p.position[1]) < S("1e-70"));
            REQUIRE(abs(response->velocity[1] - p.position[0]) < S("1e-70"));
            REQUIRE(abs(response->velocity[2]) < S("1e-70"));
            if (side == 0) {
                const auto origin = seg.element.point(seg.nodes, p.coordinate, 0, 0, {});
                REQUIRE(origin);
                S norm{};
                for (unsigned j = 0; j < 3; ++j) {
                    const S delta =
                        p.position[j] - origin->position[j] - (j == 2 ? S(".0125") : S(0));
                    norm += delta * delta;
                }
                if (i == 1)
                    peak = sqrt(norm);
                else {
                    REQUIRE(norm < squared_tolerance);
                    REQUIRE(abs(p.eta[0]) > S("0.0003"));
                }
            }
        }
    // Independent metric from the two directions on the contact surface.
    const S h("1e-18"), mid(".5");
    const auto t0 = mesh.trace(row, mid - h, 0), t1 = mesh.trace(row, mid + h, 0);
    const auto w0 = mesh.trace(row, mid, -h), w1 = mesh.trace(row, mid, h);
    const auto centre = mesh.trace(row, mid, 0);
    REQUIRE(t0);
    REQUIRE(t1);
    REQUIRE(w0);
    REQUIRE(w1);
    REQUIRE(centre);
    Vec u{}, v{};
    for (unsigned j = 0; j < 3; ++j) {
        u[j] = (t1->position[j] - t0->position[j]) / (2 * h);
        v[j] = (w1->position[j] - w0->position[j]) / (2 * h);
    }
    S squared{};
    for (unsigned j = 0; j < 3; ++j) {
        const unsigned k = (j + 1) % 3, l = (j + 2) % 3;
        const S x = u[k] * v[l] - u[l] * v[k];
        squared += x * x;
    }
    REQUIRE(abs(centre->area - sqrt(squared)) < S("1e-34"));
    return peak;
}
void verify_chain(const PgSparMesh* mesh, const WingGrid& grid, const S& squared_tolerance) {
    REQUIRE(mesh->segments().size() == 16);
    S peak{};
    beam::Matrix<6> spatial{};
    for (unsigned row = 0; row < 16; ++row) {
        CAPTURE(row);
        const auto& seg = mesh->segments()[row];
        if (row > 0) {
            const auto& previous = mesh->segments()[row - 1].nodes[1];
            REQUIRE(previous.origin == seg.nodes[0].origin);
            REQUIRE(previous.orientation.quaternion() == seg.nodes[0].orientation.quaternion());
        }
        auto modes = rigid(seg);
        peak = std::max(peak, verify_trace(*mesh, grid, row, modes, squared_tolerance));
        using Rule = boost::math::quadrature::gauss<S, 7>;
        std::array<beam::Station, 7> rule{};
        for (unsigned i = 0; i < 7; ++i) {
            const unsigned j = (i + 1) / 2;
            const S r = (i % 2 ? 1 : -1) * Rule::abscissa()[j];
            rule[i] = {seg.length * (1 + r) / 2, seg.length * Rule::weights()[j] / 2};
        }
        const auto inertia = seg.element.inertia(seg.nodes, {}, rule);
        REQUIRE(inertia);
        for (unsigned i = 0; i < 6; ++i)
            for (unsigned j = 0; j < 6; ++j)
                for (unsigned a = 0; a < 12; ++a)
                    for (unsigned b = 0; b < 12; ++b)
                        spatial[i][j] += modes[i][a] * inertia->mass[a][b] * modes[j][b];
    }
    // Independent planar circular arc and four-point section integration.
    // docs/verification/G5/spar_mesh.py
    const std::array expected{"3.4061669076600339832682189314529242681533e-1",
                              "9.9933211761212068655405581451075102108211e-2",
                              "2.0437733027658433636158981994388174535536e-1",
                              "4.9390673802745780449488871578685248300452e-3",
                              "3.3565731880632072475854325133134337053781e-2",
                              "7.3135884670725985579763269162644241344653e-2",
                              "1.9264384900592408969040129546595732033884e-3",
                              "1.6350516505765674499161866061243327511330e-1",
                              "4.4446661347903952353153074234818408431076e-3",
                              "1.4305385711701622091046533626726285604544e-4"};
    REQUIRE(abs(peak - S("5.2134348266351508000203896222499369813e-8")) < S("1e-39"));
    const auto& e = expected;
    const Vec first{S(e[1]), S(e[2]), S(e[3])};
    const Tensor q{
        {{S(e[4]), S(e[5]), S(e[6])}, {S(e[5]), S(e[7]), S(e[8])}, {S(e[6]), S(e[8]), S(e[9])}}};
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            const S mass = i == j ? S(e[0]) : S(0);
            const S moment =
                i == j ? S(0) : ((i + 1) % 3 == j ? first[3 - i - j] : -first[3 - i - j]);
            const S inertia = i == j ? q[0][0] + q[1][1] + q[2][2] - q[i][j] : -q[i][j];
            REQUIRE(abs(spatial[i][j] - mass) < S("1e-36"));
            REQUIRE(abs(spatial[i][j + 3] - moment) < S("1e-36"));
            REQUIRE(abs(spatial[j + 3][i] - moment) < S("1e-36"));
            REQUIRE(abs(spatial[i + 3][j + 3] - inertia) < S("1e-36"));
        }
    REQUIRE_FALSE(mesh->trace(16, 0, 0));
    REQUIRE_FALSE(mesh->trace(0, 2, 0));
    REQUIRE_FALSE(mesh->trace(0, 0, S(".00201")));
}
TEST_CASE("A5 spar connects 16 SE3 segments to adjacent Case skin columns",
          "[BM-D01][BM-D02][BM-D05][CN-D02]") {
    const auto skins = combined_skins();
    const auto grid = skins.skins[0].grid(S("2e-16"));
    const WingSkin skin{0,        0,       S("1.2"),  S(".4"), S(1) / 6, S(0x1.74b49cf3902d4p-2),
                        S(".04"), S(".2"), S(".001"), 1600};
    const WingSpar front{S(".25"), S(".004"), S(".025"), S(".0125")};
    // Explicit test-only shear areas; no implicit value in beam preparation.
    const S shear = front.width * front.height * 5 / 6;
    const auto section = beam::rectangular_section(
        {front.width, front.height, 2700, S("70e9"), S(".33"), shear, shear, "A5 inertia test"});
    if (!section)
        FAIL(section.error().operation.data());
    const auto mesh = PgSparMesh::make(skin, grid, front, 2700, *section);
    if (!mesh)
        FAIL(mesh.error().operation.data());
    verify_chain(&*mesh, grid, S("1e-130"));
}
beam::Frame station(const S& arc, bool bend) {
    const Vec axis = bend ? Vec{0, -arc / 2, 0} : Vec{arc, 0, 0};
    const auto rotation = beam::Rotation::exponential(axis);
    REQUIRE(rotation);
    const Vec p = bend ? Vec{2 * sin(arc / 2), 0, 2 * (1 - cos(arc / 2))} : Vec{arc, 0, 0};
    return {p, *rotation};
}
void verify_bond(const PgSparMesh& mesh) {
    S start{};
    Vec low{1, 1, 1}, high{-1, -1, -1};
    for (unsigned row = 0; row < 16; ++row) {
        const auto& seg = mesh.segments()[row];
        const S end = start + seg.length;
        const beam::Nodes bend{station(start, true), station(end, true)};
        const beam::Nodes twist{station(start, false), station(end, false)};
        beam::Increment rates{};
        rates[3] = start;
        rates[9] = end;
        for (unsigned i = 0; i <= 2; ++i) {
            const S t = S(i) / 2, arc = start + t * seg.length;
            const auto bands = mesh.bands(row, t);
            REQUIRE(bands);
            REQUIRE(bands->size() == 2);
            REQUIRE(bands->front().column == 1);
            REQUIRE(bands->back().column == 0);
            REQUIRE(bands->front().lower == S("-.002"));
            REQUIRE(bands->back().upper == S(".002"));
            REQUIRE(bands->front().upper == bands->back().lower);
            const S split = bands->front().upper;
            for (int side = -1; side <= 1; ++side) {
                CAPTURE(row, i, side);
                const S width = side * S(".002");
                const auto p = mesh.bond(row, t, width, twist, rates);
                const auto q = mesh.bond(row, t, width, bend, {});
                REQUIRE(p);
                REQUIRE(q);
                REQUIRE(p->reference.column == (width < split ? 1U : 0U));
                const Vec sample{p->local_gap[0], p->local_gap[2], split};
                REQUIRE(abs(p->local_gap[1]) < S("1e-42"));
                for (unsigned j = 0; j < 3; ++j) {
                    low[j] = std::min(low[j], sample[j]);
                    high[j] = std::max(high[j], sample[j]);
                }
                const S c = cos(arc), s = sin(arc), h(".0125");
                const Vec top{arc, c * width - s * h, s * width + c * h};
                const auto& eta = p->reference.eta;
                const S y = c * eta[1] - s * eta[2], z = s * eta[1] + c * eta[2];
                // Twist rate and angular acceleration are both arc.
                const BondKinematics skin{{arc + eta[0], y, z},
                                          {0, -arc * z, arc * y},
                                          {0, -arc * z - arc * arc * y, arc * y - arc * arc * z}};
                const auto residual = p->residual(skin, rates);
                REQUIRE(residual);
                const S a = cos(arc / 2), b = sin(arc / 2);
                const Vec curved{2 * b + a * eta[0] - b * eta[2], eta[1],
                                 2 * (1 - a) + b * eta[0] + a * eta[2]};
                const Vec force{3, -4, 7};
                auto reaction = p->reaction(force);
                REQUIRE(reaction);
                S work{};
                for (unsigned j = 0; j < 3; ++j) {
                    REQUIRE(abs(p->top.position[j] - top[j]) < S("1e-70"));
                    REQUIRE(abs(q->attached.position[j] - curved[j]) < S("1e-70"));
                    REQUIRE(abs(residual->position[j]) < S("1e-70"));
                    REQUIRE(abs(residual->velocity[j]) < S("1e-70"));
                    REQUIRE(abs(residual->acceleration[j]) < S("1e-70"));
                    work += force[j] * skin.velocity[j];
                }
                for (unsigned j = 0; j < 12; ++j)
                    work += rates[j] * (*reaction)[j];
                REQUIRE(abs(work) < S("1e-70"));
            }
        }
        start = end;
    }
    // Decimal circular arc and Newton intersection in spar_bond.py.
    const Vec minimum{S("-0.000231023696273034945338008749181271349148574"),
                      S("-0.000070370915376520870431729001120676259581885"),
                      S("-0.000015628452952439074704493857872113094249451")};
    const Vec maximum{S("0.001091655315853864173906210347475605446361894"),
                      S("0.000054745085663240889933124076211539810325504"),
                      S("-0.000004751503911993093136268849779327443941923")};
    for (unsigned j = 0; j < 3; ++j) {
        REQUIRE(abs(low[j] - minimum[j]) < S("1e-42"));
        REQUIRE(abs(high[j] - maximum[j]) < S("1e-42"));
    }
    REQUIRE_FALSE(mesh.bands(16, 0));
    REQUIRE_FALSE(mesh.bands(0, -1));
    REQUIRE_FALSE(mesh.bond(0, 0, S(".00201"), mesh.segments()[0].nodes, {}));
}
TEST_CASE("A5 spar affine shear fits the independent PG trace everywhere",
          "[SH-D02][SH-D03][CN-D01]") {
    using uvlas::structure::PgField;
    using uvlas::structure::PgRow;
    const auto prepared = patch("patch-valid");
    REQUIRE(prepared);
    const auto& basis = prepared->rank.data();
    // Recover the span coordinate from the independent columns. This is
    // coefficient equality on every half cell, including through thickness.
    std::map<PgRow, Rational> recovered, expected;
    for (const auto& w : basis.coordinates.at(1))
        for (const auto& entry : basis.basis.at(w.column))
            recovered[basis.rows.at(entry.column)] += w.weight * entry.weight;
    std::erase_if(recovered, [](const auto& pair) { return pair.second == 0; });
    const auto n = 2 * basis.graph.n;
    for (unsigned i = 0; i < n; ++i)
        for (unsigned j = 0; j < n; ++j) {
            expected[{PgField::R, i, j, {0, 0}}] = Rational(2 * j + 1, 2 * n);
            expected[{PgField::R, i, j, {0, 1}}] = Rational(1, 2 * n);
        }
    REQUIRE(recovered == expected);
}
void verify_shear(const PgSparMesh& mesh) {
    // The beam reference is planar. An extra end translation along
    // its fixed binormal commutes with its relative rotation.
    const S slope = S(0x1.74b49cf3902d4p-2) - S(1) / 24;
    const S scale = S(".001") / sqrt(1 + slope * slope);
    const Vec increment{-scale, slope * scale, 0};
    for (unsigned row = 0; row < 16; ++row) {
        const auto& seg = mesh.segments()[row];
        const auto modes = rigid(seg);
        for (unsigned k = 0; k < 6; ++k) {
            const auto bond = mesh.bond(row, S(1) / 3, S("-.001"), seg.nodes, modes[k]);
            REQUIRE(bond);
            Vec expected{};
            if (k < 3)
                expected[k] = 1;
            else {
                const auto j = (k + 1) % 3, l = (k + 2) % 3;
                expected[j] = -bond->reference.position[l];
                expected[l] = bond->reference.position[j];
            }
            for (unsigned j = 0; j < 3; ++j)
                REQUIRE(abs(bond->attached.velocity[j] - expected[j]) < S("1e-70"));
        }
        auto nodes = seg.nodes;
        beam::Increment rates{};
        for (unsigned i = 0; i < 2; ++i)
            for (unsigned j = 0; j < 3; ++j) {
                rates[6 * i + j] = (row + i) * increment[j];
                nodes[i].origin[j] += rates[6 * i + j];
            }
        for (const S& t : std::array{S(0), S(1) / 3, S(1)})
            for (int side = -1; side <= 1; ++side) {
                CAPTURE(row, t, side);
                const auto bond = mesh.bond(row, t, side * S(".002"), nodes, rates);
                REQUIRE(bond);
                BondKinematics skin{bond->reference.position, {}, {}};
                for (unsigned j = 0; j < 3; ++j) {
                    skin.velocity[j] = (row + t) * increment[j];
                    skin.position[j] += skin.velocity[j];
                }
                const auto diff = bond->residual(skin, {});
                REQUIRE(diff);
                for (unsigned j = 0; j < 3; ++j) {
                    REQUIRE(abs(diff->position[j]) < S("1e-42"));
                    REQUIRE(abs(diff->velocity[j]) < S("1e-42"));
                    REQUIRE(abs(diff->acceleration[j]) < S("1e-42"));
                }
            }
    }
}
TEST_CASE("A5 welded spar uses explicit beam ends and material frames from the Case",
          "[CS-02][BM-D02][CN-D02][CN-D03][CN-D04]") {
    auto prepare = [](const auto& catalog, const auto& si, const auto& layout, auto cap_skin,
                      auto& budget, auto& issue, const auto&, const auto&) {
        std::array<std::uint64_t, 16> ids{};
        for (unsigned i = 0; i < 16; ++i)
            ids[i] = 301 + i;
        const PgSparLayout plan{0,
                                ids,
                                {0, 0, S("1.2"), S(".4"), S(1) / 6, S(0x1.74b49cf3902d4p-2),
                                 S(".04"), S(".2"), S(".001"), 1600},
                                {S(".25"), S(".004"), S(".025"), S(".0125")},
                                2700,
                                S("2e-16")};
        auto result = read_wing_spar(*catalog, si, layout, plan, cap_skin, budget, {}, issue);
        if (issue && issue->requirements) {
            const auto& d = *issue->requirements;
            FAIL("match " << static_cast<int>(d.field) << " " << d.target.value_or(999999) << " "
                          << Text(d.path.get(), d.length));
        }
        REQUIRE(issue.has_value() != result.has_value());
        return result;
    };
    const auto assembly = with_wing_inputs("spar", 42267, prepare);
    if (!assembly)
        FAIL(assembly.error().operation.data() << " " << static_cast<int>(assembly.error().code));
    REQUIRE(assembly->beams.size() == 16);
    REQUIRE(assembly->welds.size() == 15);
    for (unsigned i = 0; i < 16; ++i)
        REQUIRE(assembly->beams[i] == 301 + i);
    for (unsigned i = 0; i < 15; ++i)
        REQUIRE(assembly->welds[i] == 501 + i);
    REQUIRE(abs(assembly->rectangle.shear_area_y - S(1) / 12000) < S("1e-50"));
    REQUIRE(abs(assembly->rectangle.shear_area_z - S(1) / 12000) < S("1e-50"));
    verify_shear(assembly->mesh);
    verify_bond(assembly->mesh);
    verify_chain(&assembly->mesh, assembly->skins.skins[0].grid(S("2e-16")), S("1e-94"));
    for (auto [before, after] :
         std::array{std::pair{R"("first_end":"end","second_end":"start")",
                              R"("first_end":"start","second_end":"end")"},
                    std::pair{R"("relative":{"origin":[0,0,0])", R"("relative":{"origin":[1,0,0])"},
                    std::pair{R"("torsion":4.)", R"("torsion":5.)"},
                    std::pair{R"("coordinate":{"kind":"arclength","length":7.)",
                              R"("coordinate":{"kind":"arclength","length":6.)"},
                    std::pair{R"("nodes":[{"origin":[4.)", R"("nodes":[{"origin":[3.)"}}) {
        CAPTURE(before);
        const auto bad = with_wing_inputs("spar", 42267, prepare, before, after);
        REQUIRE_FALSE(bad);
        REQUIRE((bad.error().code == Code::InvalidInput || bad.error().code == Code::Unsupported ||
                 bad.error().code == Code::GeometryInvalid));
    }
}
using TraceRow = std::tuple<bool, unsigned, unsigned>;
using TraceColumn = std::map<TraceRow, Rational>;
using TraceBasis = std::map<TraceRow, TraceColumn>;
bool extend_trace(TraceBasis& pivots, TraceColumn col) {
    while (!col.empty()) {
        const auto [key, scale] = *col.rbegin();
        if (scale == 0) {
            col.erase(key);
            continue;
        }
        auto it = pivots.find(key);
        if (it == pivots.end()) {
            for (auto& entry : col)
                entry.second /= scale;
            pivots.emplace(key, std::move(col));
            return true;
        }
        for (const auto& [k, x] : it->second) {
            auto& v = col[k];
            v -= x * scale;
            if (v == 0)
                col.erase(k);
        }
    }
    return false;
}
TEST_CASE("A5 spar tangent bend requires an absent cubic on an active skin cell",
          "[.spar-trace][SH-D03][CN-D01][CN-D07]") {
    const auto skins = combined_skins();
    const auto grid = skins.skins[0].grid(S("2e-16"));
    for (unsigned row = 0; row < 16; ++row) {
        CAPTURE(row);
        const auto& graph = grid.tiles[4 * row + 1].graph;
        REQUIRE(graph.height.at({0, 2}) != 0);
        const auto dict =
            uvlas::structure::PgDictionary::make(graph, {21, 933, 10000000, 1000000, 2000000000});
        REQUIRE(dict);
        const auto& cell = dict->data().cells.front();
        REQUIRE(cell.s == 0);
        REQUIRE(cell.t == 0);
        // On the lower face with constant nonzero thickness, absorb
        // constant multipliers into independent P-only and C-only columns.
        // Paired R/P columns retain the same relative scaling by scaling
        // the whole P block. g is not a polynomial square.
        TraceBasis pivots;
        for (const auto& item : cell.columns) {
            TraceColumn col;
            REQUIRE((item.c.empty() || (item.r.empty() && item.p.empty())));
            for (const auto& [p, x] : item.r)
                col[{false, p.first, p.second}] += x;
            for (const auto& [p, x] : item.p)
                col[{true, p.first, p.second}] += x;
            for (const auto& [p, x] : item.c)
                col[{false, p.first, p.second}] += x;
            extend_trace(pivots, std::move(col));
        }
        REQUIRE(pivots.size() == 87);
        // t is affine in local v. Its lower powers are already present.
        for (unsigned j = 0; j <= 2; ++j)
            REQUIRE_FALSE(extend_trace(pivots, {{{false, 0, j}, 1}}));
        REQUIRE(extend_trace(pivots, {{{false, 0, 3}, 1}}));
        REQUIRE(pivots.size() == 88);
    }
}
// Invert both world coordinates together, independently of the fixed-width
// material-span map. Return the material span and underside elevation.
std::pair<S, S> underside(const S& x, const S& y) {
    const S sweep(0x1.74b49cf3902d4p-2);
    S u = x, v = y, z{};
    for (unsigned i = 0; i < 32; ++i) {
        const S a = u - sweep * v, c = S(".4") - v / 6;
        const S p = (c - 2 * a) / 5, q = S(".04") - sweep * p - a / 30;
        const S h = S(".0005") / sqrt(1 + p * p + q * q);
        z = S(".04") * v + a * (c - a) / 5 - h;
        u = x - p * h;
        v = y - q * h;
    }
    return {v, z};
}
void verify_rib_attachment(const PgSparMesh& mesh, const RibAttachment& contact) {
    const auto& seg = mesh.segments()[contact.edge.row];
    const auto rate = rigid(seg)[5];
    const auto motion = contact.motion(seg.nodes, rate);
    REQUIRE(motion);
    const auto& p = contact.face.position;
    const BondKinematics expected{p, {-p[1], p[0], 0}, {-p[0], -p[1], 0}};
    beam::Increment acceleration{};
    for (unsigned i = 0; i < 2; ++i)
        for (unsigned j = 0; j < 2; ++j)
            acceleration[6 * i + j] = -seg.nodes[i].origin[j];
    const auto residual = motion->residual(expected, acceleration);
    REQUIRE(residual);
    const Vec force{3, -4, 7};
    const auto reaction = motion->reaction(force);
    REQUIRE(reaction);
    S work{};
    for (unsigned j = 0; j < 3; ++j) {
        REQUIRE(abs(residual->position[j]) < S("1e-70"));
        REQUIRE(abs(residual->velocity[j]) < S("1e-70"));
        REQUIRE(abs(residual->acceleration[j]) < S("1e-70"));
        work += force[j] * expected.velocity[j];
    }
    for (unsigned j = 0; j < 12; ++j)
        work += rate[j] * (*reaction)[j];
    REQUIRE(abs(work) < S("1e-70"));
}
void verify_rib_faces(const PgCaseWeb& box) {
    const auto& mesh = box.spar.mesh;
    const auto& web = box.section;
    const S sweep(0x1.74b49cf3902d4p-2);
    const Vec spans{S(".3"), S(".6"), S(".9")};
    REQUIRE_FALSE(box.members.front().rib);
    for (unsigned i = 1; i <= 3; ++i) {
        REQUIRE(box.members[i].rib);
        const auto& rib = *box.members[i].rib;
        REQUIRE(rib.y == spans[i - 1]);
        for (auto side : {CutSide::Leading, CutSide::Trailing})
            for (int j = -1; j <= 1; ++j)
                for (int k = 0; k < 3; ++k) {
                    CAPTURE(i, side, j, k);
                    const S offset = j * S(".0004"), y = rib.y + offset, d = k * S(".0125");
                    const auto front = mesh.rib_attachment(web, rib, side, offset, d);
                    const auto rear = mesh.rib_web(web, rib, side, offset, d);
                    REQUIRE(front);
                    REQUIRE(rear);
                    const BondKinematics shared{rear->position, {1, 2, 3}, {4, 5, 6}};
                    const auto joined = shared.difference(shared);
                    REQUIRE(joined);
                    REQUIRE(joined->position == Vec{});
                    REQUIRE(joined->velocity == Vec{});
                    REQUIRE(joined->acceleration == Vec{});
                    const auto open = shared.difference({{}, {}, {}});
                    REQUIRE(open);
                    REQUIRE(open->position == shared.position);
                    REQUIRE(open->velocity == shared.velocity);
                    REQUIRE(open->acceleration == shared.acceleration);
                    for (bool forward : {false, true}) {
                        const S f = forward ? S(".25") : S(".65"), b = sweep - f / 6;
                        const S half = forward ? S(".002") : S(".0004");
                        const S x = f * S(".4") + b * y +
                                    (side == CutSide::Leading ? -1 : 1) * half * sqrt(1 + b * b);
                        const auto [v, z] = underside(x, y);
                        const auto& face = forward ? front->face : *rear;
                        REQUIRE(abs(face.position[0] - x) < S("1e-60"));
                        REQUIRE(abs(face.position[1] - y) < S("1e-60"));
                        REQUIRE(abs(face.position[2] - z + d) < S("1e-60"));
                        REQUIRE(abs(face.area - sqrt(1 + b * b)) < S("1e-60"));
                        if (forward) {
                            const auto& edge = front->edge;
                            REQUIRE(edge.row == 4 * i - (j < 1 ? 1U : 0U));
                            const auto& seg = mesh.segments()[edge.row];
                            REQUIRE(abs(S(".075") * (edge.row + edge.coordinate / seg.length) - v) <
                                    S("1e-60"));
                            REQUIRE(abs(edge.position[2] - z) < S("1e-60"));
                            if (k == 0)
                                REQUIRE(edge.eta == front->eta);
                            if (k == 2)
                                REQUIRE(abs(edge.eta[0] - front->eta[0]) > S(".0007"));
                            verify_rib_attachment(mesh, *front);
                        }
                    }
                }
    }
    const auto& rib = *box.members[1].rib;
    REQUIRE_FALSE(mesh.rib_attachment(web, rib, CutSide::Leading, S(".000401"), 0));
    REQUIRE_FALSE(mesh.rib_attachment(web, rib, CutSide::Trailing, 0, S(".0251")));
    REQUIRE_FALSE(mesh.rib_web(web, rib, CutSide::Leading, 0, -1));
}
void verify_root(const PgCaseWeb& box) {
    const auto& mesh = box.spar.mesh;
    const auto& web = box.section;
    const S b = S(0x1.74b49cf3902d4p-2) - S(".65") / 6, g = 1 + b * b;
    const S radius = S(".0004") * sqrt(g), h("1e-18");
    REQUIRE(abs(box.root_split) < radius);
    for (const auto& r : std::array<S, 5>{-radius, (box.root_split - radius) / 2, box.root_split,
                                          (box.root_split + radius) / 2, radius}) {
        for (const auto& d : std::array<S, 3>{0, S(".0125"), S(".025")}) {
            const auto root = mesh.web_root(web, r, d);
            REQUIRE(root);
            const Vec p = root->face.position;
            const auto [v, z] = underside(p[0], p[1]);
            const S l = p[1] + b * r / g;
            REQUIRE(abs(p[0] - S(".26") - b * p[1] - r) < S("1e-60"));
            REQUIRE(abs(p[2] + d - z) < S("1e-60"));
            REQUIRE(v >= -S("1e-60"));
            REQUIRE(l >= -S("1e-60"));
            if (r <= box.root_split)
                REQUIRE(abs(l) < S("1e-60"));
            if (r >= box.root_split)
                REQUIRE(abs(v) < S("1e-60"));
            const auto fixed = root->residual({p, {}, {}});
            REQUIRE(fixed);
            REQUIRE(fixed->position == Vec{});
            auto shifted = BondKinematics{p, {0, 1, 0}, {0, 0, 2}};
            shifted.position[0] += 1;
            const auto moved = root->residual(shifted);
            REQUIRE(moved);
            REQUIRE(abs(moved->position[0] - 1) < S("1e-60"));
            REQUIRE(moved->velocity == shifted.velocity);
            REQUIRE(moved->acceleration == shifted.acceleration);
            if (abs(r) < radius && r != box.root_split) {
                REQUIRE(root->trimmed == (r > box.root_split));
                const auto a = mesh.web_root(web, r - h, d), c = mesh.web_root(web, r + h, d);
                REQUIRE(a);
                REQUIRE(c);
                const S dx = (c->face.position[0] - a->face.position[0]) / (2 * h);
                const S dy = (c->face.position[1] - a->face.position[1]) / (2 * h);
                REQUIRE(abs(root->face.area - sqrt(dx * dx + dy * dy)) < S("1e-34"));
            }
        }
    }
    REQUIRE_FALSE(mesh.web_root(web, radius * 2, 0));
    REQUIRE_FALSE(mesh.web_root(web, 0, std::numeric_limits<S>::quiet_NaN()));
}
auto box_reader() {
    auto prepare = [](const auto& catalog, const auto& si, const auto& layout, auto cap_skin,
                      auto& budget, auto& issue, const auto&, const auto&) {
        std::array<std::uint64_t, 16> beams{};
        for (unsigned i = 0; i < 16; ++i)
            beams[i] = 301 + i;
        const PgSparLayout plan{0,
                                beams,
                                {0, 0, S("1.2"), S(".4"), S(1) / 6, S(0x1.74b49cf3902d4p-2),
                                 S(".04"), S(".2"), S(".001"), 1600},
                                {S(".25"), S(".004"), S(".025"), S(".0125")},
                                2700,
                                S("2e-16")};
        const std::array ribs{WingRib{S(".3"), S(".1"), S(".9")},
                              WingRib{S(".6"), S(".1"), S(".9")},
                              WingRib{S(".9"), S(".1"), S(".9")}};
        std::array<std::uint64_t, 4> members{705, 702, 701, 709};
        const PgWebLayout web{2, members, S(".65"), S(".0008"), S(".025"), ribs};
        auto result = read_wing_web(*catalog, si, layout, plan, web, cap_skin, budget, {}, issue);
        REQUIRE(issue.has_value() != result.has_value());
        if (result) {
            REQUIRE(result->members.size() == 4);
            for (unsigned i = 0; i < 4; ++i)
                REQUIRE(result->members[i].member == members[i]);
            members[3] = members[0];
            DocumentBudget duplicate_budget{500000000};
            const auto duplicate = read_wing_web(*catalog, si, layout, plan, web, cap_skin,
                                                 duplicate_budget, {}, issue);
            REQUIRE_FALSE(duplicate);
            REQUIRE(duplicate.error().code == Code::InvalidInput);
        }
        return result;
    };
    return prepare;
}
auto second_box() {
    auto result = with_wing_inputs<5>("five/box", 52449, box_reader());
    if (!result)
        FAIL(result.error().operation.data() << " " << static_cast<int>(result.error().code));
    return std::move(*result);
}
TEST_CASE("A5 second Case trims the webs against 115 skin patches", "[.five-box][CN-D06][CS-02]") {
    const auto box = second_box();
    REQUIRE(box.spar.skins.skins.size() == 2);
    REQUIRE(box.spar.skins.skins[0].tiles.size() == 80);
    REQUIRE(box.spar.skins.skins[1].tiles.size() == 35);
    REQUIRE(box.spar.beams.size() == 16);
    REQUIRE(box.spar.welds.size() == 15);
    verify_rib_faces(box);
    verify_root(box);
}
void second_column(unsigned j) {
    using namespace uvlas::structure;
    const auto box = second_box();
    const auto cap_pg = patch_limits();
    for (const auto& group : box.spar.skins.skins) {
        REQUIRE(group.columns == 5);
        REQUIRE(group.tiles.size() == group.rows * 5);
        REQUIRE(group.bindings.size() == group.tiles.size());
        for (unsigned i = 0; i < group.rows; ++i) {
            const unsigned slot = i * 5 + j;
            const auto& tile = group.tiles[slot];
            const auto& binding = group.bindings[slot];
            CAPTURE(i, j, binding.shell);
            REQUIRE(binding.layers.size() == 8);
            const auto dict = PgDictionary::make(tile.graph, cap_pg.dictionary);
            REQUIRE(dict);
            const std::array<PgPoint, 4> domain{{{0, 0}, {1, 0}, {tile.tip_width, 1}, {0, 1}}};
            const auto rank = PgRank::make(*dict, domain, cap_pg.rank);
            if (!rank)
                FAIL(rank.error().operation.data() << " " << static_cast<int>(rank.error().code));
            const auto& data = rank->data();
            REQUIRE(data.basis.size() == (j ? 325 : 295));
            std::uint64_t entries = 0;
            for (const auto& col : data.basis)
                entries += col.size();
            std::cout << "basis," << binding.shell << ',' << data.rows.size() << ','
                      << data.basis.size() << ',' << entries << ',' << data.actions << '\n'
                      << std::flush;
        }
    }
}
TEST_CASE("A5 second column 0", "[.five-column][SH-D05][CS-02]") {
    second_column(0);
}
TEST_CASE("A5 second column 1", "[.five-column][SH-D05][CS-02]") {
    second_column(1);
}
TEST_CASE("A5 second column 2", "[.five-column][SH-D05][CS-02]") {
    second_column(2);
}
TEST_CASE("A5 second column 3", "[.five-column][SH-D05][CS-02]") {
    second_column(3);
}
TEST_CASE("A5 second column 4", "[.five-column][SH-D05][CS-02]") {
    second_column(4);
}
TEST_CASE("A5 box shares the spar material with trimmed web and ribs",
          "[CN-D01][CN-D02][CN-D06][CS-02]") {
    const auto prepare = box_reader();
    const auto result = with_wing_inputs("box", 42270, prepare);
    if (!result)
        FAIL(result.error().operation.data() << " " << static_cast<int>(result.error().code));
    REQUIRE(result->material == 2);
    REQUIRE(result->law.young == S("70e9"));
    REQUIRE(result->law.poisson == S(".33"));
    REQUIRE(result->density == 2700);
    verify_rib_faces(*result);
    verify_root(*result);
    // Independent integration of the web and the three retained ribs.
    const std::array expected{
        S("6.68809667081398088763199292119740e-2"), S("1.48484689162649583508796303951929e-2"),
        S("1.26884689162649583508796303951929e-2"), S("1.05284689162649583508796303951929e-2")};
    for (unsigned i = 0; i < 4; ++i)
        REQUIRE(abs(result->members[i].moments.mass - expected[i]) < S("1e-29"));
    for (auto [before, after] : std::array{
             std::pair{R"("id":"2","young":70000000000)", R"("id":"2","young":71000000000)"},
             std::pair{R"("poisson":0.33,"density":2700)", R"("poisson":0.32,"density":2700)"},
             std::pair{R"("poisson":0.33,"density":2700)", R"("poisson":0.33,"density":2701)"}}) {
        const auto bad = with_wing_inputs("box", 42270, prepare, before, after);
        REQUIRE_FALSE(bad);
        REQUIRE(bad.error().code == Code::InvalidInput);
    }
}
} // namespace spar_test
TEST_CASE("A5 mass reads each of the 92 Case and SI pairs into its own slot",
          "[CS-02][CN-D06][SH-D07]") {
    using namespace uvlas::structure::shell;
    using S = Scalar;
    auto a = wing_tiles(false), b = wing_tiles(true);
    const WingSkin main_skin{
        0,        0,       S("1.2"),  S(".4"), S(1) / 6, S(0x1.74b49cf3902d4p-2),
        S(".04"), S(".2"), S(".001"), 1600};
    const WingSkin tail_skin{
        S("1.2"), S(".15"), S(".5"),    S(".16"), S(".096"), S(0x1.665a8349d55e1p-4),
        0,        S(".10"), S(".0006"), 1600};
    const std::array ribs{WingRib{S(".3"), S(".1"), S(".9")}, WingRib{S(".6"), S(".1"), S(".9")},
                          WingRib{S(".9"), S(".1"), S(".9")}};
    const WingBox box{S(".65"), S(".0008"), S(".025"),
                      2700,     ribs,       WingSpar{S(".25"), S(".004"), S(".025"), S(".0125")}};
    const WingGrid main_grid{a, 16, 4, S("2e-16")}, tail_grid{b, 7, 4, S("2e-16")};
    const auto main = pg_tiled_wing_mass(main_skin, main_grid, box);
    const auto tail = pg_tiled_wing_mass(tail_skin, tail_grid, std::nullopt);
    if (!main)
        FAIL(static_cast<int>(main.error().code));
    if (!tail)
        FAIL(static_cast<int>(tail.error().code));
    const auto all = pg_mass_sum(std::array{main->total, tail->total});
    REQUIRE(all);
    // Decimal reference, generated independently in docs/verification/G5/wing_mass.py.
    const auto& x = all->first;
    const auto& q = all->second;
    const std::array v{all->mass, x[0],    x[1],    x[2],    q[0][0],
                       q[0][1],   q[0][2], q[1][1], q[1][2], q[2][2]};
    const std::array target{
        "1.08760804530039571477601918471394e+0", "4.27137532963683622212000116807775e-1",
        "5.88975068704003009337962661238365e-1", "3.05057589338925508062810541199095e-2",
        "2.40028212826031992283831742088360e-1", "2.46269875779904532417106457437734e-1",
        "2.09374678301338438438408317360938e-2", "4.45658861108209847464307901583298e-1",
        "1.80441488659146631439184205368800e-2", "2.10066624645483225645908666947761e-3"};
    for (unsigned i = 0; i < 10; ++i) {
        CAPTURE(i);
        REQUIRE(abs(v[i] - S(target[i])) < S("1e-16"));
    }
    const auto inertia = pg_wing_inertia(*all);
    REQUIRE(inertia);
    const Vec centre{S(".3927311266309260104"), S(".5415324677387146181"),
                     S(".02804848590970739448")};
    const Tensor expected{
        {{S(".12795476461318472866"), S("-.0149610334902543795"), S("-.0089569067552947860")},
         {S("-.0149610334902543795"), S(".0735230341756828432"), S("-.0015242899502014901")},
         {S("-.0089569067552947860"), S("-.0015242899502014901"), S(".19898774699520233875")}}};
    for (unsigned i = 0; i < 3; ++i) {
        REQUIRE(abs(inertia->centre[i] - centre[i]) < S("1e-16"));
        for (unsigned j = 0; j < 3; ++j)
            REQUIRE(abs(inertia->about_centre[i][j] - expected[i][j]) < S("1e-16"));
    }
    const auto combined = combined_skins();
    const auto unified_main =
        pg_tiled_wing_mass(main_skin, combined.skins[0].grid(S("2e-16")), box);
    const auto unified_tail =
        pg_tiled_wing_mass(tail_skin, combined.skins[1].grid(S("2e-16")), std::nullopt);
    REQUIRE(unified_main);
    REQUIRE(unified_tail);
    const auto unified = pg_mass_sum(std::array{unified_main->total, unified_tail->total});
    REQUIRE(unified);
    REQUIRE(unified->mass == all->mass);
    REQUIRE(unified->first == all->first);
    REQUIRE(unified->second == all->second);
    const auto unified_inertia = pg_wing_inertia(*unified);
    REQUIRE(unified_inertia);
    REQUIRE(unified_inertia->centre == inertia->centre);
    REQUIRE(unified_inertia->about_centre == inertia->about_centre);
    REQUIRE_FALSE(pg_tiled_wing_mass(main_skin, {a, 15, 4, S("2e-16")}, box));
    a[0] = a[1];
    REQUIRE_FALSE(pg_tiled_wing_mass(main_skin, main_grid, box));
    b[0].graph.height[{1, 1}] += 1;
    REQUIRE_FALSE(pg_tiled_wing_mass(tail_skin, tail_grid, std::nullopt));
}
void check_column(unsigned j) {
    for (unsigned row = 0; row < 23; ++row) {
        const bool tail = row >= 16;
        const unsigned i = tail ? row - 16 : row;
        const auto name = std::string(tail ? "skin-tail-" : "skin-main-") + std::to_string(i) +
                          "-" + std::to_string(j);
        CAPTURE(name);
        auto result = patch(name);
        if (!result)
            FAIL(result.error().operation.data() << " " << static_cast<int>(result.error().code));
        const auto& rank = result->rank.data();
        // Compare with the stored 92-patch local recovery, plus the A5-04
        // physical equations at an independent set of interior points.
        REQUIRE(rank.basis.size() == (j ? 325 : 295));
        const auto& mesh = result->partition.data().mesh;
        REQUIRE(mesh.layers.size() == 8);
        REQUIRE(mesh.thickness.front() == (tail ? Rational(3, 5000) : Rational(1, 1000)));
        const Rational dy = tail ? Rational(1, 14) : Rational(3, 40);
        const Rational slope = tail ? Rational(12, 125) : Rational(1, 6);
        const Rational c = (tail ? Rational(4, 25) : Rational(2, 5)) - dy * i * slope;
        const Rational shear =
            tail ? Rational(0x1.665a8349d55e1p-4) : Rational(0x1.74b49cf3902d4p-2);
        const Rational a0 = c * j / 4;
        REQUIRE(rank.domain[2].s == 1 - dy * slope / c);
        for (unsigned k = 1; k < 5; ++k) {
            const Rational t(k, 5), fraction(5 - k, 5), chord = c - slope * dy * t;
            const Rational a = chord * (j + fraction) / 4, s = fraction * chord / c;
            const auto& g = rank.graph;
            REQUIRE(dy * (g.x0 + g.width * s + g.sweep * t) == shear * dy * t + a - a0);
            Rational height{};
            for (const auto& [powers, value] : g.height) {
                Rational term = value;
                for (unsigned r = 0; r < powers.first; ++r)
                    term *= s;
                for (unsigned r = 0; r < powers.second; ++r)
                    term *= t;
                height += term;
            }
            REQUIRE(dy * height == (tail ? Rational(0) : Rational(dy * t / 25)) +
                                       (a * (chord - a) - a0 * (c - a0)) / (tail ? 10 : 5));
        }
    }
}
TEST_CASE("A5 skin input strip 0", "[.skin-input][CS-02][SH-D05]") {
    check_column(0);
}
TEST_CASE("A5 skin input strip 1", "[.skin-input][CS-02][SH-D05]") {
    check_column(1);
}
TEST_CASE("A5 skin input strip 2", "[.skin-input][CS-02][SH-D05]") {
    check_column(2);
}
TEST_CASE("A5 skin input strip 3", "[.skin-input][CS-02][SH-D05]") {
    check_column(3);
}
auto load(std::string name) {
    CAPTURE(name);
    auto catalog = scan(file(name + ".json"));
    auto request = read(file(name + ".si"), Envelope::SiRequirements);
    DocumentBudget budget{500000000};
    std::optional<StaticPlateIssue> issue;
    auto plate = read_static_plate(catalog, request, cap, budget, {}, issue);
    if (!plate && issue && issue->requirements) {
        auto& d = *issue->requirements;
        FAIL(static_cast<int>(d.field)
             << " " << d.target.value_or(999999) << " " << Text(d.path.get(), d.length));
    }
    return plate;
}
TEST_CASE("A clamped plate in metres and millimetres supplies the same physical fields",
          "[CS-02][IO4-01]") {
    for (auto label : {"zero", "millimetres"}) {
        CAPTURE(label);
        auto plate = load(label);
        if (!plate)
            FAIL(plate.error().operation.data() << " " << static_cast<int>(plate.error().code));
        auto& d = plate->data();
        REQUIRE(d.frame.length == 1);
        REQUIRE(d.graph.width == 1);
        REQUIRE(d.mesh.thickness[0] == Rational(1, 50));
        REQUIRE(d.mesh.layers[0].id == 1);
        REQUIRE(d.shell == 1);
        REQUIRE(d.root_boundary == 2);
        REQUIRE(d.mesh.boundaries[2].start.s == 0);
        REQUIRE(d.mesh.boundaries[2].end.s == 0);
        REQUIRE(d.young == 100000000);
        REQUIRE(d.poisson == Rational(1, 4));
        REQUIRE(d.density == 7850);
        REQUIRE(d.fluid_density == Rational(5, 4));
        REQUIRE(d.core_radius == Rational(1, 100));
        REQUIRE(d.speed == 8);
        REQUIRE(d.area == 1);
        REQUIRE(d.quantities.size() == 290);
        REQUIRE(d.law.young == 100000000);
        REQUIRE(d.law.poisson == 0.25);
        auto dictionary =
            uvlas::structure::PgDictionary::make(d.graph, {21, 933, 10000000, 1000000, 2000000000});
        REQUIRE(dictionary);
        auto rank =
            uvlas::structure::PgRank::make(*dictionary, d.domain, {4, 4, 1000000000, 128, 4});
        REQUIRE(rank);
        auto partition = uvlas::structure::PgPartition::make(
            *rank, d.mesh, {100, 1000, 1000, 10000, 1000000, 4096, 128});
        REQUIRE(partition);
        REQUIRE(partition->data().mesh.layers[0].id == d.layer);
        auto c = plate->conditions({3, 5, 1, 7, 11}, Rational(1, 2));
        REQUIRE(c);
        REQUIRE(c->step == Rational(1, 2));
        REQUIRE(c->chordwise == 1);
        REQUIRE(c->spanwise == 2);
        REQUIRE(c->wind[1].hi == -8);
        REQUIRE(c->transport[1] == -8);
        REQUIRE(c->core_radius.hi == 0.01);
        REQUIRE(c->core_radius.lo < 0);
        REQUIRE(c->density == 1.25);
        REQUIRE_FALSE(plate->conditions({3, 5, 1, 7, 11}, 0));
        REQUIRE_FALSE(plate->conditions({3, 5, 8, 7, 11}, 1));
    }
}
TEST_CASE("Signed one-degree inflow is independent of the prescribed transport", "[CS-02]") {
    auto positive = load("plus"), negative = load("minus");
    REQUIRE(positive);
    REQUIRE(negative);
    auto a = positive->conditions({1, 2, 1, 3, 4}, 1), b = negative->conditions({1, 2, 1, 3, 4}, 1);
    REQUIRE(a);
    REQUIRE(b);
    REQUIRE(a->wind[2].hi == 0.1396192514982681);
    REQUIRE(a->wind[2].lo != 0.);
    REQUIRE(a->wind[2].hi == -b->wind[2].hi);
    REQUIRE(a->wind[2].lo == -b->wind[2].lo);
    REQUIRE(a->transport == b->transport);
    REQUIRE(a->transport[2] == 0);
}
TEST_CASE("Refuse mismatched physical assumptions and uncertified projections", "[CS-02]") {
    for (auto label :
         {"tip", "partial", "moving", "prestrain", "map", "grid", "free", "unsteady"}) {
        CAPTURE(label);
        auto r = load(label);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == Code::Unsupported);
    }
    for (auto label : {"poisson", "core", "repeated", "missing", "coverage"}) {
        CAPTURE(label);
        auto r = load(label);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == Code::InvalidInput);
    }
    for (auto label : {"density", "core-tolerance"}) {
        CAPTURE(label);
        auto r = load(label);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == Code::PrecisionUnresolved);
    }
}
TEST_CASE("A stale SI request and stopped attempts cannot replace the parent", "[CS-03]") {
    auto parent = scan(file("zero.json"));
    auto request = read(file("zero.si"), Envelope::SiRequirements);
    auto stale = read(file("plus.si"), Envelope::SiRequirements);
    DocumentBudget budget{500000000};
    std::optional<StaticPlateIssue> issue;
    REQUIRE_FALSE(read_static_plate(parent, stale, cap, budget, {}, issue));
    REQUIRE(issue->requirements);
    std::stop_source stop;
    stop.request_stop();
    auto cancel = read_static_plate(parent, request, cap, budget, stop.get_token(), issue);
    REQUIRE_FALSE(cancel);
    REQUIRE(cancel.error().code == Code::Cancelled);
    auto tiny = cap;
    tiny.actions = 2;
    auto shortfall = read_static_plate(parent, request, tiny, budget, {}, issue);
    REQUIRE_FALSE(shortfall);
    REQUIRE(shortfall.error().code == Code::ResourceExceeded);
    REQUIRE(read_static_plate(parent, request, cap, budget, {}, issue));
    REQUIRE_FALSE(issue);
}
namespace pg = uvlas::structure;
namespace j1 = uvlas::coupled::j1;
constexpr pg::PgTraceLimits trace{10000, 1000000, 10'000'000'000, 2'000'000'000, 32768};
constexpr pg::PgTransformLimits gram{1'000'000'000, 200'000'000'000};
constexpr PlatePreparationLimits prep{{21, 933, 10000000, 1000000, 2000000000},
                                      {4, 4, 1000000000, 128, 4},
                                      {100, 1000, 1000, 10000, 1000000, 4096, 128},
                                      gram,
                                      gram,
                                      224,
                                      256,
                                      192,
                                      trace,
                                      {trace, 1, 1, 1024, 1024, 1000000},
                                      1000000,
                                      100000};
PreparedStaticPlate prepare(std::string name) {
    auto input = load(name);
    REQUIRE(input);
    auto result = prepare_static_plate(std::move(*input), prep);
    if (!result)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    return std::move(*result);
}
j1::Limits wing_settings() {
    const Rational width = Rational(1) / (boost::multiprecision::cpp_int(1) << 80);
    const j1::Limits wing_limits{{trace, trace},
                                 {500000000, 8192},
                                 200000000,
                                 10000000,
                                 {width, width, width, width},
                                 {1000000, 1000000},
                                 {{128ULL << 20, 16ULL << 20, 2000, 10000000, 2000000, 40000000},
                                  uvlas::aero::detail::Admission::Estimate,
                                  1e-9,
                                  20.,
                                  1e-6}};
    return wing_limits;
}
auto evaluate(const PreparedStaticPlate& plate) {
    const auto wing_limits = wing_settings();
    auto conditions =
        plate.input().conditions({3, 4, plate.input().data().shell, 5, 6}, Rational(1, 2));
    REQUIRE(conditions);
    auto result = j1::evaluate(plate.trial(), plate.seed(), *conditions, wing_limits);
    if (!result)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    return std::move(*result);
}
constexpr ObservationLimits obs_limits{trace, {500000000, 8192}, {32768, 100000},
                                       32,    200000000,         10000000};
StaticSolutionView view(const PreparedStaticPlate& plate, const j1::Candidate& state) {
    return {state.key,      plate.seed(),        state.structure_action.position,
            state.residual, state.applied_width, state.wing};
}
TEST_CASE("Static Case observation order, moments, and constrained work are physical",
          "[CS-02][J1-D04]") {
    auto catalog = scan(file("observe.json"));
    auto plate = prepare("observe");
    auto state = evaluate(plate);
    auto flow = plate.input().conditions(state.key, Rational(1, 2)).value();
    auto sample = observe_static_plate(catalog, plate, flow, view(plate, state), obs_limits);
    if (!sample)
        FAIL(sample.error().operation.data() << " code " << static_cast<int>(sample.error().code));
    auto& rows = sample->rows;
    REQUIRE(rows.size() == 7);
    REQUIRE(rows[0].id == 6);
    REQUIRE(rows[0].quantity == StaticQuantity::Reaction);
    REQUIRE(rows[4].id == 1);
    REQUIRE(rows[4].components[0].center == 1);
    REQUIRE(rows[4].components[1].center == 0);
    REQUIRE(rows[4].components[2].center == 0);
    REQUIRE(rows[6].depth_side == DepthSide::Upper);
    REQUIRE(rows[6].components[2].center == Rational(1, 16));
    REQUIRE(rows[3].components[2].center > 0);
    const auto& equations = plate.trial().chart.equations();
    auto support = equations.transpose({equations.data().id, state.dual.lambda}, trace);
    REQUIRE(support);
    auto center = [](const auto& x) { return std::ldexp(x.center.hi + x.center.lo, x.exponent); };
    pg::PgTriple origin{1, 2, 3};
    for (unsigned k = 0; k < 3; ++k) {
        REQUIRE(rows[2].components[k].center == 0);
        auto a = (k + 1) % 3, b = (k + 2) % 3;
        auto& force = rows[3].components[k];
        REQUIRE(force.center == 40 * rows[1].components[k].center);
        REQUIRE(force.radius == 40 * rows[1].components[k].radius);
        REQUIRE(std::abs(force.center.convert_to<double>() - center(state.wing.force[k])) < 1e-12);
        auto shift = center(state.wing.moment[k]) - (a + 1) * center(state.wing.force[b]) +
                     (b + 1) * center(state.wing.force[a]);
        REQUIRE(std::abs(rows[5].components[k].center.convert_to<double>() - shift) < 1e-12);
        Rational reaction{}, moment{};
        for (std::size_t i = 0; i < support->size(); ++i) {
            const auto& t = plate.translation()[i];
            const auto& x = state.structure_action.position[i];
            const auto& f = (*support)[i];
            reaction += t * f[k];
            moment += (x[a] - t * origin[a]) * f[b] - (x[b] - t * origin[b]) * f[a];
        }
        REQUIRE(rows[0].components[k].center == reaction);
        REQUIRE(rows[0].components[3 + k].center == moment);
    }
    REQUIRE(rows[0].components[2].radius > 0);
    auto failed = [&](auto& parent, const auto& expected, StaticSolutionView input,
                      ObservationLimits budget, Code error, std::stop_token stop = {}) {
        auto result = observe_static_plate(parent, plate, expected, input, budget, stop);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == error);
    };
    auto other = scan(file("zero.json"));
    failed(other, flow, view(plate, state), obs_limits, Code::StaleGeneration);
    auto stale = flow;
    stale.step *= 2;
    failed(catalog, stale, view(plate, state), obs_limits, Code::StaleGeneration);
    stale = flow;
    ++stale.key.trial;
    failed(catalog, stale, view(plate, state), obs_limits, Code::StaleGeneration);
    auto bad = state.structure_action.position;
    bad.back()[2] += 1;
    auto mixed = view(plate, state);
    mixed.position = bad;
    failed(catalog, flow, mixed, obs_limits, Code::StaleGeneration);
    auto small = obs_limits;
    small.rows = 6;
    failed(catalog, flow, view(plate, state), small, Code::ResourceExceeded);
    std::stop_source stopped;
    stopped.request_stop();
    failed(catalog, flow, view(plate, state), obs_limits, Code::Cancelled, stopped.get_token());
    REQUIRE(observe_static_plate(catalog, plate, flow, view(plate, state), obs_limits));
}
TEST_CASE("Static packets leave zero pressure unavailable and reject unsupported requests",
          "[CS-02]") {
    for (auto label : {"observe-still", "observe-duplicate", "observe-window", "observe-side",
                       "observe-basis"}) {
        CAPTURE(label);
        auto plate = prepare(label);
        auto solution = evaluate(plate);
        auto flow = plate.input().conditions(solution.key, Rational(1, 2)).value();
        auto packet = observe_static_plate(scan(file(std::string(label) + ".json")), plate, flow,
                                           view(plate, solution), obs_limits);
        if (Text(label) == "observe-still") {
            REQUIRE(packet);
            REQUIRE(packet->rows[1].status == ValueStatus::ZeroDynamicPressure);
            REQUIRE(packet->rows[1].components.empty());
            REQUIRE(packet->rows[3].components[2].center > 0);
        } else {
            REQUIRE_FALSE(packet);
            REQUIRE(packet.error().code ==
                    (Text(label) == "observe-basis" ? Code::Unsupported : Code::InvalidInput));
        }
    }
}
TEST_CASE("Physical Case IDs and a reversed root survive chart preparation and owner movement",
          "[J1-D02][SH-D06]") {
    auto owner = prepare("shifted");
    auto plate = std::move(owner);
    auto trial = plate.trial();
    REQUIRE(trial.patch.physical == 81);
    REQUIRE(trial.material.young == 12000000);
    REQUIRE(trial.material.poisson == 0);
    const auto& original = trial.chart.equations().data();
    REQUIRE_FALSE(original.original.empty());
    bool first = false, last = false;
    for (const auto& eq : original.original) {
        REQUIRE(eq.physical == 92);
        REQUIRE(eq.left == 81);
        REQUIRE_FALSE(eq.right);
        auto& piece = eq.piece;
        first |= piece.material.begin == 0;
        last |= piece.material.end == 1;
        REQUIRE(piece.left.lower[0] == Rational(-1, 16));
        REQUIRE(piece.left.upper[1] == Rational(1, 16));
    }
    REQUIRE(first);
    REQUIRE(last);
    // Unit-density volume and first moments of the physical box.
    Rational volume{};
    pg::PgTriple moments{};
    REQUIRE(plate.translation().size() == plate.reference().size());
    for (std::size_t i = 0; i < plate.reference().size(); ++i) {
        const auto& w = plate.translation()[i];
        volume += w * w;
        for (unsigned k = 0; k < 3; ++k)
            moments[k] += w * plate.reference()[i][k];
    }
    // The geometric Gram uses J/L_ref^3. Restore physical units for
    // this 2 m reference length before comparing with the box.
    volume *= 8;
    for (auto& component : moments)
        component *= 8;
    const Rational exact(3, 8), tolerance(1, boost::multiprecision::cpp_int(1) << 67);
    REQUIRE(abs(volume - exact) < tolerance);
    REQUIRE(abs(moments[0] - exact * Rational(15, 4)) < tolerance);
    REQUIRE(abs(moments[1] + 2 * exact) < tolerance);
    REQUIRE(abs(moments[2] - 2 * exact) < tolerance);
    auto result = evaluate(plate);
    REQUIRE(result.structure_action.position == plate.reference());
    REQUIRE(result.structure_action.energy == 0);
    for (auto& row : result.dual.free_force)
        REQUIRE(row == pg::PgTriple{});
    // At zero incidence the leading quarter, TE and wake vertices are
    // exact dyadics. Compare world positions without using a PG evaluator.
    auto points = result.wing.mapping->topology().input().points;
    REQUIRE(points.size() == 9);
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            auto& xyz = points[3 * i + j].current;
            REQUIRE(xyz[0].hi == 3. + 0.75 * j);
            REQUIRE(xyz[1].hi == (i == 0 ? -1.5 : i == 1 ? -3. : -7.));
            REQUIRE(xyz[2].hi == 2.);
            for (auto axis : xyz)
                REQUIRE(axis.lo == 0.);
        }
}
TEST_CASE("Case incidence changes the reference trial force without changing its structural chart",
          "[J1-D02][J1-D04]") {
    auto plus = prepare("plus"), minus = prepare("minus");
    REQUIRE(plus.seed().id == minus.seed().id);
    REQUIRE(plus.input().data().source.digest != minus.input().data().source.digest);
    auto a = evaluate(plus), b = evaluate(minus);
    REQUIRE(a.structure_action.energy == 0);
    auto lift = [](const auto& wing) {
        const auto& f = wing.force[2];
        return std::ldexp(f.center.hi + f.center.lo, f.exponent);
    };
    REQUIRE(lift(a.wing) > 0);
    REQUIRE(std::abs(lift(a.wing) + lift(b.wing)) < 1e-10);
}
TEST_CASE("Stopped or exhausted PG preparation leaves the same authenticated Case reusable",
          "[N4-08]") {
    auto source = load("zero");
    REQUIRE(source);
    auto hash = source->data().source.digest;
    std::stop_source stop;
    stop.request_stop();
    auto stopped = prepare_static_plate(std::move(*source), prep, stop.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    for (unsigned stage = 0; stage < 9; ++stage) {
        CAPTURE(stage);
        auto small = prep;
        switch (stage) {
        case 0:
            small.dictionary.payload_bytes = 1;
            break;
        case 1:
            small.partition.records = 1;
            break;
        case 2:
            small.integration.actions = 1;
            break;
        case 3:
            small.conditioning.actions = 1;
            break;
        case 4:
            small.adapter_actions = 1;
            break;
        case 5:
            small.trace.bytes = 1;
            break;
        case 6:
            small.chart.sources = 0;
            break;
        case 7:
            small.adapter_bytes = 2 * sizeof(pg::PgTraceSegment);
            break;
        case 8:
            small.rank.actions = 1;
            break;
        }
        auto denied = prepare_static_plate(std::move(*source), small);
        REQUIRE_FALSE(denied);
        REQUIRE(denied.error().code == Code::ResourceExceeded);
        REQUIRE(source->data().source.digest == hash);
        REQUIRE(source->data().quantities.size() == 290);
    }
    auto retry = prepare_static_plate(std::move(*source), prep);
    REQUIRE(retry);
    REQUIRE(retry->input().data().source.digest == hash);
}

StaticInput prepared_case(const std::string& label) {
    const auto source = file(label + ".json"), side = file(label + ".si");
    constexpr InputLimits docs{
        1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000};
    auto result =
        prepare_static_input(std::as_bytes(std::span{source}), std::as_bytes(std::span{side}),
                             {{13}, {14}, docs, docs, limits, cap, prep, 500000000});
    if (!result)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    return std::move(*result);
}
StaticRunLimits run_limits() {
    namespace ad = uvlas::aero::detail;
    auto settings = wing_settings();
    settings.plate.determinant_splits = 20;
    return {{{settings,
              {{ad::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
              20,
              1e-12},
             {64ULL << 20},
             trace,
             {},
             {},
             trace,
             1,
             1,
             1e-12,
             1e-12,
             1e-12},
            obs_limits,
            {}};
}
TEST_CASE(
    "Static execution discards failed observations and checks the clock before any solver work",
    "[IO4-05][IO4-06][J1-D04]") {
    const auto input = prepared_case("solve-zero");
    const uvlas::coupled::transfer::Key key{3, 4, input.plate().input().data().shell, 5, 6};
    const auto cfg = run_limits();
    const auto run = [&](const StaticRunLimits& opts) {
        return run_static_plate(input, key, Rational(1, 2), opts);
    };
    auto stale = key;
    ++stale.patch;
    const auto foreign = run_static_plate(input, stale, Rational(1, 2), cfg);
    REQUIRE_FALSE(foreign);
    REQUIRE(foreign.error().code == Code::StaleGeneration);
    REQUIRE_FALSE(run_static_plate(input, key, 0, cfg));
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = run_static_plate(input, key, 1, cfg, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    auto timed = cfg;
    timed.host_nanoseconds = 1;
    const auto late = run(timed);
    REQUIRE_FALSE(late);
    REQUIRE(late.error().code == Code::ResourceExceeded);
    REQUIRE(late.error().resource->kind == uvlas::numeric::ResourceKind::Nanoseconds);
    auto small = cfg;
    small.observations.rows = 6;
    const auto failed = run(small);
    REQUIRE_FALSE(failed);
    REQUIRE(failed.error().code == Code::ResourceExceeded);
    const auto retried = run(cfg);
    REQUIRE(retried);
    REQUIRE(retried->observations.rows.size() == 7);
    REQUIRE(retried->execution.spent.iterations == 0);
    REQUIRE(retried->observations.source.digest == input.numerics().source.digest);
    REQUIRE(retried->observations.requirements.digest == input.numerics().requirements.digest);
}
TEST_CASE("Static Case and SI fields drive the full constrained equilibrium", "[CS-02][J1-D04]") {
    namespace ad = uvlas::aero::detail;
    double up = 0, dz = 0;
    const auto cfg = run_limits();
    const auto& options = cfg.solver;
    const auto& settings = options.tangent.value;
    for (int sign : {0, 1, -1}) {
        CAPTURE(sign);
        const std::string label = sign == 0  ? "solve-zero"
                                  : sign > 0 ? "solve-plus"
                                             : "solve-minus";
        auto result = [&] {
            auto input = prepared_case(label);
            return run_static_plate(input, {3, 4, input.plate().input().data().shell, 5, 6},
                                    Rational(1, 2), cfg);
        }();
        if (!result)
            FAIL(result.error().operation.data()
                 << " code " << static_cast<int>(result.error().code));
        REQUIRE(result->age_step == Rational(1, 2));
        REQUIRE(result->execution.spent.iterations + 1 == result->equilibrium.history.size());
        REQUIRE(result->execution.spent.nanoseconds > 0);
        REQUIRE(result->execution.limit.nanoseconds == 3600000000000ULL);
        const auto& state = result->equilibrium.solution;
        const auto& wing = state.wing;
        // Compare the enclosed P1 load with the independent contour
        // integration on the converged geometry, before support reduction.
        std::vector<ad::Station> stations;
        for (const auto& row : wing.rows)
            stations.push_back(row.station);
        auto contour = ad::solve_wing({wing.geometry,
                                       wing.mapping,
                                       stations,
                                       {},
                                       wing.wind,
                                       wing.origin,
                                       wing.radius,
                                       wing.density},
                                      settings.wing);
        REQUIRE(contour);
        const auto overlaps = [](const auto& left, const auto& right) {
            const auto factor = [](int e) {
                const auto power = boost::multiprecision::cpp_int(1)
                                   << static_cast<unsigned>(std::abs(e));
                return e < 0 ? Rational(1, power) : Rational(power);
            };
            const auto a = factor(left.exponent), b = factor(right.exponent);
            const Rational difference = a * (Rational(left.center.hi) + left.center.lo) -
                                        b * (Rational(right.center.hi) + right.center.lo);
            return abs(difference) <= a * left.radius + b * right.radius;
        };
        for (unsigned k = 0; k < 3; ++k) {
            REQUIRE(overlaps(wing.force[k], contour->force[k]));
            REQUIRE(overlaps(wing.moment[k], contour->moment[k]));
        }
        REQUIRE(wing.generalized.size() == contour->generalized.size());
        for (std::size_t i = 0; i < wing.generalized.size(); ++i)
            REQUIRE(overlaps(wing.generalized[i].force, contour->generalized[i].force));
        const auto& rows = result->observations.rows;
        REQUIRE(rows.size() == 7);
        for (unsigned k = 0; k < 3; ++k) {
            const Rational total = rows[0].components[k].center + rows[3].components[k].center;
            const Rational moment = rows[0].components[k + 3].center + rows[5].components[k].center;
            CAPTURE(k, total, moment);
            REQUIRE(abs(total) < Rational(1, 100000000));
            REQUIRE(abs(moment) < Rational(1, 100000000));
            REQUIRE(rows[3].components[k].center == 40 * rows[1].components[k].center);
        }
        const auto& f = wing.force[2];
        const auto lift = std::ldexp(f.center.hi + f.center.lo, f.exponent);
        const auto tip = wing.mapping->topology().input().points[5].current[2].hi;
        REQUIRE(std::abs(rows[2].components[2].center.convert_to<double>() - tip) < 1e-11);
        const auto& last = result->equilibrium.history.back();
        CAPTURE(lift, tip, last.force, last.change, last.observation);
        REQUIRE(last.force <= options.force_relative * options.force_scale);
        REQUIRE(last.change <= options.correction_relative);
        REQUIRE(last.observation <= options.observation_relative);
        if (!sign) {
            REQUIRE(std::abs(lift) < 1e-10);
            REQUIRE(std::abs(tip) < 1e-11);
        } else {
            REQUIRE(lift * sign > 0);
            REQUIRE(tip * sign > 0);
            if (sign == 1) {
                up = lift;
                dz = tip;
            } else {
                REQUIRE(std::abs(up + lift) < 1e-9);
                REQUIRE(std::abs(dz + tip) < 1e-11);
            }
        }
    }
}
#endif
} // namespace
