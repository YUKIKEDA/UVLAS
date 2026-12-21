#include "io/gmsh.hpp"

#include <catch2/catch_test_macros.hpp>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
namespace fs = std::filesystem;
TEST_CASE("MSH bytes and lexemes have one owner", "[IO4-01]") {
    STATIC_REQUIRE(!std::is_copy_constructible_v<GmshMesh>);
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<GmshMesh>);
}
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
constexpr FileLimits per{1048576, 1048577, 32, 1048576};
constexpr AcquisitionLimits acquisition{
    {1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000},
    {{4096, 4096, 16, 1000000}, 128, 1000000, 10000, 10000, 10000, 2048, 1000000},
    per};
constexpr ExternalLimits limits{
    acquisition.input, acquisition.catalog.token, {16384, 100000}, 10000000};
struct Inputs {
    DocumentBudget budget{500000000};
    std::optional<ReferenceIssue> issue;
    ReferenceInput input;
    RootSnapshots snapshots;
    std::optional<ExternalIssue> failure;
    explicit Inputs(const fs::path& path)
        : input(ReferenceInput::file(path, {7}, acquisition, budget, {}, issue).value()),
          snapshots(
              acquire_root_references(input, {20, 20, 2048, 8, 100000, per, per}, budget, {}, issue)
                  .value()) {}
    auto read(std::uint64_t source) {
        return check_external_json(input.catalog(), snapshots, {source}, limits, budget, {},
                                   failure);
    }
    std::optional<MeshIssue> error;
    auto parse(MeshLimits cap = {1048576, 2, 4, 6, 4, 4, 100000}) {
        return read_gmsh(input.catalog(), snapshots, {1}, cap, budget, {}, error);
    }
    auto select(const GmshMesh& mesh, const CheckedJson& sidecar) {
        return match_gmsh(input.catalog(), mesh, sidecar, 100000, budget, {}, error);
    }
};
fs::path sample(const std::string& label) {
    return fs::path(UVLAS_GMSH_INPUTS) / label / "case.json";
}
TEST_CASE("MSH 4.1 keeps exact coordinate spellings and sparse unsigned IDs", "[IO4-04]") {
    auto mesh = Inputs(sample("split")).parse();
    REQUIRE(mesh);
    REQUIRE(mesh->producer_size() == 4);
    REQUIRE(mesh->names().size() == 2);
    REQUIRE(mesh->names()[0].key == EntityTag{1, 7});
    REQUIRE(mesh->names()[1].name == "not the lookup key");
    REQUIRE(mesh->entities().size() == 4);
    REQUIRE(mesh->entities()[0].key == EntityTag{0, 1});
    REQUIRE(mesh->entities()[2].boundary.size() == 2);
    REQUIRE(mesh->entities()[2].boundary[0] == -1);
    REQUIRE(mesh->entities()[3].boundary[0] == -8);
    REQUIRE(mesh->entities()[3].physical[0] == 7);
    REQUIRE(mesh->nodes().size() == 4);
    REQUIRE(mesh->nodes()[1].tag == 40);
    REQUIRE(mesh->nodes()[1].position[2] == "1e-500");
    REQUIRE(mesh->nodes()[1].parameters[0] == "+.250");
    REQUIRE(mesh->nodes()[3].tag == UINT64_MAX);
    REQUIRE(mesh->elements().size() == 4);
    REQUIRE(mesh->elements()[0].type == 15);
    REQUIRE(mesh->elements()[1].type == 1);
    REQUIRE(mesh->elements()[2].tag == 701);
    REQUIRE(mesh->elements()[2].type == 2);
    REQUIRE(mesh->elements()[2].nodes == std::array<std::uint64_t, 4>{10, UINT64_MAX, 40, 0});
    REQUIRE(mesh->origin().source.value == 1);
    REQUIRE(!mesh->bytes().empty());
    auto plain = Inputs(sample("bare")).parse();
    REQUIRE(plain);
    REQUIRE(plain->names().empty());
    REQUIRE_FALSE(plain->has_entities());
    REQUIRE(plain->elements()[0].owner == EntityTag{2, 17});
}
TEST_CASE("MSH limits cover counts, work and all planned storage", "[IO4-04]") {
    Inputs data(sample("split"));
    auto before = data.budget.charged;
    auto mesh = data.parse();
    REQUIRE(mesh);
    auto bytes = data.budget.charged - before;
    DocumentBudget enough{bytes}, shortage{bytes - 1};
    MeshLimits cap{mesh->bytes().size(), 2, 4, 6, 4, 4, 100000};
    REQUIRE(read_gmsh(data.input.catalog(), data.snapshots, {1}, cap, enough, {}, data.error));
    REQUIRE(read_gmsh(data.input.catalog(), data.snapshots, {1}, cap, shortage, {}, data.error)
                .error()
                .code == Code::ResourceExceeded);
    for (auto member :
         {&MeshLimits::bytes, &MeshLimits::names, &MeshLimits::entities, &MeshLimits::memberships,
          &MeshLimits::nodes, &MeshLimits::elements, &MeshLimits::work}) {
        auto small = cap;
        if (member == &MeshLimits::work)
            small.work = 0;
        else
            --(small.*member);
        auto result = data.parse(small);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::ResourceExceeded);
    }
    std::stop_source stop;
    stop.request_stop();
    REQUIRE(read_gmsh(data.input.catalog(), data.snapshots, {1}, cap, data.budget, stop.get_token(),
                      data.error)
                .error()
                .code == Code::Cancelled);
    REQUIRE(read_gmsh(data.input.catalog(), data.snapshots, {2}, cap, data.budget, {}, data.error)
                .error()
                .code == Code::InvalidInput);
    REQUIRE(data.parse());
    REQUIRE_FALSE(data.error);
}
TEST_CASE("Malformed MSH and unsupported sections have distinct failures", "[IO4-04]") {
    auto reject = [](const std::string& label, Code reason) {
        CAPTURE(label);
        Inputs data(sample(label));
        auto result = data.parse();
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == reason);
        REQUIRE(data.error);
        REQUIRE(data.error->byte);
        if (label == "empty-node" || label == "empty-element") {
            auto original =
                data.snapshots.lookup(data.input.catalog(), {1}, "gmsh-msh4.1-ascii").value();
            auto raw =
                std::string_view{reinterpret_cast<const char*>(original.data()), original.size()};
            REQUIRE(*data.error->byte == raw.find("2 99 ") + 2);
        }
    };
    for (auto label : {"binary", "version", "width", "ghost", "high-order", "volume"})
        reject(label, Code::Unsupported);
    for (auto label :
         {"lexeme",         "nan",          "min",           "max",         "count",
          "node",           "zero",         "duplicate",     "repeated",    "element-duplicate",
          "dimension",      "empty-node",   "empty-element", "orientation", "boundary-range",
          "physical-range", "entity-range", "membership",    "block-tag",   "max-tag"})
        reject(label, Code::InvalidInput);
}
TEST_CASE("MSH group selection uses the entity, unions split rows and proves edge contact",
          "[IO4-04][FD-03]") {
    Inputs real(fs::path(UVLAS_REFERENCE_INPUTS) / "gmsh" / "case.json");
    auto mesh = real.parse();
    auto table = real.read(2);
    REQUIRE(mesh);
    REQUIRE(table);
    REQUIRE(mesh->producer_size() == 8);
    auto selected = real.select(*mesh, *table);
    REQUIRE(selected);
    REQUIRE(selected->faces().size() == 1);
    auto face = selected->faces()[0];
    REQUIRE(face.element.type == 3);
    REQUIRE(face.element.nodes == std::array<std::uint64_t, 4>{10, 20, 40, 99});
    REQUIRE(face.shell == 1);
    REQUIRE(face.pg == 1);
    REQUIRE(face.group == EntityTag{2, 7});
    REQUIRE_FALSE(face.reversed);
    Inputs split(sample("split"));
    auto triangles = split.parse();
    auto side = split.read(2);
    REQUIRE(triangles);
    REQUIRE(side);
    auto mapped = split.select(*triangles, *side);
    REQUIRE(mapped);
    REQUIRE(mapped->faces().size() == 2);
    REQUIRE(mapped->faces()[0].element.tag == 701);
    REQUIRE(mapped->faces()[1].element.tag == 702);
    REQUIRE(mapped->members().size() == 1);
    REQUIRE(mapped->members()[0].target == 1);
    REQUIRE(mapped->members()[0].element == 2);
    REQUIRE(mapped->members()[0].group == EntityTag{1, 7});
    REQUIRE(split.select(*triangles, *table).error().code == Code::StaleGeneration);
    REQUIRE(split.select(*mesh, *side).error().code == Code::StaleGeneration);
    for (auto label : {"bare", "empty", "wrong-group", "missing-support", "unattached", "omission",
                       "undeclared", "arity"}) {
        CAPTURE(label);
        Inputs input(sample(label));
        auto m = input.parse();
        auto s = input.read(2);
        REQUIRE(m);
        REQUIRE(s);
        auto rejected = input.select(*m, *s);
        REQUIRE_FALSE(rejected);
        REQUIRE(rejected.error().code == Code::InvalidInput);
    }
}
TEST_CASE("Supplied geometry takes an explicit conversion budget only once", "[IO4-04][FD-03]") {
    Inputs deck(sample("nastran"));
    REQUIRE(deck.read(2));
    Inputs data(sample("budget"));
    auto mesh = data.parse();
    auto side = data.read(2);
    REQUIRE(mesh);
    REQUIRE(side);
    REQUIRE(data.select(*mesh, *side));
    REQUIRE(data.read(90).error().code == Code::Unsupported);
    for (auto label :
         {"double-budget", "zero-distance", "missing-observation", "nested-reference"}) {
        CAPTURE(label);
        Inputs wrong(sample(label));
        auto rejected = wrong.read(2);
        REQUIRE_FALSE(rejected);
        REQUIRE(rejected.error().code == Code::InvalidInput);
    }
}
#endif
} // namespace
