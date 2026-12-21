#include "io/reference_native.hpp"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <chrono>
#include <fstream>

namespace {
namespace fs = std::filesystem;
using namespace uvlas::io;
using uvlas::numeric::Code;
using Text = std::string_view;

void put(const fs::path& path, Text bytes) {
    std::ofstream out(path, std::ios::binary);
    out << bytes;
    out.close();
    REQUIRE(out.good());
}
struct Tree {
    fs::path root = fs::temp_directory_path() /
                    ("uvlas-ref-" +
                     std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::path sub = root / u8"資料";
    Tree() {
        REQUIRE(fs::create_directory(root));
        REQUIRE(fs::create_directory(sub));
        put(root / "1.ref", "abd");
        for (int i = 1; i <= 8; ++i)
            put(sub / (std::to_string(i) + ".ref"), "abc");
    }
    Tree(const Tree&) = delete;
    Tree& operator=(const Tree&) = delete;
    ~Tree() {
        std::error_code ec;
        fs::remove_all(root, ec);
    }
};
TEST_CASE("The OS adapter distinguishes links from equal bytes in a different file",
          "[IO4-01][CS-04]") {
    Tree tree;
    fs::create_hard_link(tree.sub / "1.ref", tree.sub / "alias");
    auto root = reference_detail::open_root(tree.sub);
    DocumentBudget budget{512};
    auto id = [&](const std::string& name) {
        auto file = reference_detail::open_descendant(root, name, budget, {});
        auto info = reference_detail::describe(file);
        REQUIRE(info.length == 3);
        return info.identity;
    };
    REQUIRE(id("alias") == id("1.ref"));
    REQUIRE(id("alias") != id("2.ref"));
    REQUIRE(fs::create_directory(tree.sub / "inner"));
    fs::create_hard_link(tree.sub / "1.ref", tree.sub / "inner" / "nested");
    REQUIRE(id("inner/nested") == id("alias"));
#ifdef __linux__
    fs::create_directory_symlink("inner", tree.sub / "linked");
    REQUIRE_THROWS_AS(id("linked/nested"), reference_detail::Stop);
#else
    std::error_code ec;
    fs::rename(tree.sub, tree.root / "other", ec);
    REQUIRE(ec);
#endif
}
TEST_CASE("Short reads, extra bytes and changes during acquisition are distinguished",
          "[IO4-01][CS-04]") {
    using namespace uvlas::io::reference_detail;
    auto collect = [](Text bytes_in, Info before, Info after) {
        std::array<std::byte, 3> data{};
        FileLimits one{3, 7, 4, 3}, pool = one;
        Size cursor = 0;
        try {
            verify_reads(
                data, before, one, pool, {},
                [&](std::span<std::byte> out) -> Size {
                    if (cursor == bytes_in.size())
                        return 0;
                    out.front() = static_cast<std::byte>(bytes_in[cursor++]);
                    return 1;
                },
                [&] { return after; });
        } catch (Stop failure) {
            return std::optional{failure.why};
        }
        REQUIRE(cursor == 3);
        REQUIRE(data[0] == std::byte{'a'});
        REQUIRE(data[2] == std::byte{'c'});
        REQUIRE(one.reads == 0);
        REQUIRE(pool.requested == 0);
        return std::optional<ReferenceReason>{};
    };
    Info before{{1, {2, 3}}, 3, {}};
    REQUIRE_FALSE(collect("abc", before, before));
    REQUIRE(collect("ab", before, before) == ReferenceReason::Modified);
    REQUIRE(collect("abcd", before, before) == ReferenceReason::Modified);
    auto modified = before;
    ++modified.changes[0];
    REQUIRE(collect("abc", before, modified) == ReferenceReason::Modified);
    modified = before;
    ++modified.identity.id[0];
    REQUIRE(collect("abc", before, modified) == ReferenceReason::Modified);
    modified = before;
    ++modified.length;
    REQUIRE(collect("abc", before, modified) == ReferenceReason::Modified);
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
constexpr SnapshotLimits limits{9, 8, 40, 1, 10000, {3, 4, 2, 3}, {24, 32, 16, 24}};
std::string fixture(const std::string& name = "sources") {
    std::ifstream in(fs::path(UVLAS_SCHEMA_INPUTS) / (name + ".json"), std::ios::binary);
    REQUIRE(in.good());
    return {std::istreambuf_iterator<char>{in}, {}};
}
TEST_CASE("A separate SI file binds to one checked original and owns its rows",
          "[IO4-01][IO4-06][CS-04]") {
    Tree tree;
    const auto path = tree.sub / "case.json";
    const auto request = tree.root / "conditions.json";
    put(path, fixture("parametric"));
    std::ifstream input(fs::path(UVLAS_SCHEMA_INPUTS) / "parametric.request", std::ios::binary);
    REQUIRE(input.good());
    std::string raw{std::istreambuf_iterator<char>{input}, {}};
    put(request, raw);
    DocumentBudget memory{500000000};
    std::optional<ReferenceIssue> why;
    auto source = ReferenceInput::file(path, {1}, acquisition, memory, {}, why);
    REQUIRE(source);
    std::optional<SiMapIssue> issue;
    const SiFileLimits policy{
        acquisition.input,
        per,
        {acquisition.catalog.token, 10000, 4096, 1000000, 100000000, 10000000, 10000000, 512},
        request.native().size() * sizeof(fs::path::value_type)};
    auto match = [&](const fs::path& file, SiFileLimits caps, std::stop_token stop = {}) {
        return source->match_requirements(file, {2}, caps, memory, issue, stop);
    };
    auto value = match(request, policy);
    REQUIRE(value);
    REQUIRE(value->rows.rows().size() == 273);
    auto small = policy;
    --small.path_bytes;
    auto rejected = match(request, small);
    REQUIRE_FALSE(rejected);
    REQUIRE(rejected.error().code == Code::ResourceExceeded);
    small = policy;
    small.file.requested = raw.size();
    REQUIRE_FALSE(match(request, small));
    auto alias = tree.root / "alias";
    fs::create_hard_link(path, alias);
    REQUIRE_FALSE(match(alias, policy));
    REQUIRE_FALSE(source->match_requirements(request, {1}, policy, memory, issue));
    std::stop_source cancel;
    cancel.request_stop();
    auto stopped = match(request, policy, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    put(request, "{}");
    REQUIRE_FALSE(match(request, policy));
    REQUIRE(value->document.snapshot().size() == raw.size());
    REQUIRE(value->rows.rows().front().pointer == "/model/geometry/0/frame/origin/0");
}
auto bytes(Text input) {
    return std::as_bytes(std::span{input});
}
std::string replace(Text original, Text next) {
    auto s = fixture();
    auto at = s.find(original);
    REQUIRE(at != std::string::npos);
    s.replace(at, original.size(), next);
    return s;
}
TEST_CASE("Direct references use FD order, keep duplicates and own the original payload",
          "[IO4-01][CS-04]") {
    DocumentBudget budget{500000000};
    std::optional<ReferenceIssue> issue;
    auto snapshots = [&] {
        Tree tree;
        auto path = tree.sub / "case.json";
        put(path, fixture());
        auto input = ReferenceInput::file(path, {57}, acquisition, budget, {}, issue);
        REQUIRE(input);
        REQUIRE(input->check_origin(CaseUse::Resume));
        REQUIRE(input->check_origin(CaseUse::Run));
        auto result = acquire_root_references(*input, limits, budget, {}, issue);
        REQUIRE(result);
        auto data = result->lookup(input->catalog(), {1}, "nastran-deck");
        REQUIRE(data);
        REQUIRE(std::ranges::equal(*data, bytes("abc")));
        REQUIRE_FALSE(result->lookup(input->catalog(), {1}, "initial-history"));
        auto another = ReferenceInput::memory(bytes(fixture()), {58}, tree.sub, acquisition, budget,
                                              {}, issue);
        REQUIRE(another);
        REQUIRE(result->lookup(another->catalog(), {1}, "nastran-deck").error().code ==
                Code::StaleGeneration);
        return std::move(*result);
    }();
    constexpr Text roles[] = {"nastran-deck",          "nastran-sidecar",    "gmsh-msh4.1-ascii",
                              "gmsh-sidecar",          "reference-geometry", "preparation-history",
                              "observation-reference", "initial-history"};
    REQUIRE(snapshots.sources().size() == 8);
    REQUIRE(snapshots.declarations().size() == 9);
    for (std::size_t i = 0; i < 8; ++i) {
        auto& src = snapshots.sources()[i];
        REQUIRE(src.role == roles[i]);
        REQUIRE(src.id.value == i + 1);
        REQUIRE(src.path == std::to_string(i + 1) + ".ref");
        REQUIRE(std::ranges::equal(src.bytes, bytes("abc")));
    }
    constexpr std::size_t edges[] = {0, 1, 2, 3, 4, 5, 6, 6, 7};
    for (std::size_t i = 0; i < 9; ++i)
        REQUIRE(snapshots.declarations()[i].source == edges[i]);
    REQUIRE(snapshots.declarations()[6].node != snapshots.declarations()[7].node);
}
TEST_CASE("Memory uses only the explicit root, standalone resume requires a file",
          "[IO4-01][CS-04]") {
    DocumentBudget budget{500000000};
    std::optional<ReferenceIssue> issue;
    auto plain = ReferenceInput::memory(bytes(fixture("structural_static")), {7}, {}, acquisition,
                                        budget, {}, issue);
    REQUIRE(plain);
    REQUIRE(plain->check_origin(CaseUse::Prepare));
    REQUIRE_FALSE(plain->check_origin(CaseUse::Run));
    REQUIRE_FALSE(plain->check_origin(CaseUse::Resume));
    auto empty = acquire_root_references(*plain, {}, budget, {}, issue);
    REQUIRE(empty);
    REQUIRE(empty->sources().empty());
    REQUIRE_FALSE(
        ReferenceInput::memory(bytes(fixture()), {7}, {}, acquisition, budget, {}, issue));
    Tree tree;
    auto source = replace("1.ref", "unopened\\\\..//./1.ref");
    auto input =
        ReferenceInput::memory(bytes(source), {7}, tree.sub, acquisition, budget, {}, issue);
    REQUIRE(input);
    REQUIRE(input->check_origin(CaseUse::Run));
    REQUIRE_FALSE(input->check_origin(CaseUse::Resume));
    source.clear();
#ifdef __linux__
    auto moved = tree.root / "moved";
    fs::rename(tree.sub, moved);
    REQUIRE(fs::create_directory(tree.sub));
    put(tree.sub / "1.ref", "bad");
#else
    std::error_code ec;
    fs::rename(tree.sub, tree.root / "moved", ec);
    REQUIRE(ec);
#endif
    auto found = acquire_root_references(*input, limits, budget, {}, issue);
    REQUIRE(found);
    REQUIRE(found->sources()[0].declared == "unopened\\..//./1.ref");
    REQUIRE(found->sources()[0].path == "1.ref");
}
TEST_CASE("A failed lookup does not replace a verified snapshot or change its parent",
          "[IO4-01][CS-04]") {
    Tree tree;
    auto path = tree.sub / "case.json";
    put(path, fixture());
    DocumentBudget budget{500000000};
    std::optional<ReferenceIssue> issue;
    auto parent = ReferenceInput::file(path, {15}, acquisition, budget, {}, issue);
    REQUIRE(parent);
    auto first = acquire_root_references(*parent, limits, budget, {}, issue);
    REQUIRE(first);
    auto fail = [&](ReferenceReason reason) {
        auto rejected = acquire_root_references(*parent, limits, budget, {}, issue);
        REQUIRE_FALSE(rejected);
        REQUIRE(rejected.error().code == Code::InvalidInput);
        REQUIRE(issue);
        REQUIRE(issue->reason == reason);
        REQUIRE(issue->node);
        REQUIRE(std::ranges::equal(first->sources()[0].bytes, bytes("abc")));
    };
    auto target = tree.sub / "1.ref";
    put(target, "abd");
    fail(ReferenceReason::Digest);
    REQUIRE(fs::remove(target));
    fail(ReferenceReason::Open);
    fs::create_hard_link(tree.sub / "2.ref", target);
    fail(ReferenceReason::Duplicate);
    REQUIRE(fs::remove(target));
#ifdef __linux__
    fs::create_symlink("2.ref", target);
    fail(ReferenceReason::Link);
    REQUIRE(fs::remove(target));
#endif
    put(target, "abc");
    REQUIRE(acquire_root_references(*parent, limits, budget, {}, issue));
    REQUIRE_FALSE(issue);
}
TEST_CASE("A manifest hard link is rejected before reading bytes only for file origin",
          "[IO4-01][CS-04]") {
    Tree tree;
    const auto path = tree.sub / "case.json";
    put(path, replace("1.ref", "alias"));
    fs::create_hard_link(path, tree.sub / "alias");
    DocumentBudget budget{500000000};
    std::optional<ReferenceIssue> issue;
    auto parent = ReferenceInput::file(path, {7}, acquisition, budget, {}, issue);
    REQUIRE(parent);
    REQUIRE_FALSE(acquire_root_references(*parent, limits, budget, {}, issue));
    REQUIRE(issue->reason == ReferenceReason::Cycle);
    auto memory = ReferenceInput::memory(bytes(replace("1.ref", "alias")), {7}, tree.sub,
                                         acquisition, budget, {}, issue);
    REQUIRE(memory);
    REQUIRE_FALSE(acquire_root_references(*memory, limits, budget, {}, issue));
    REQUIRE(issue->reason == ReferenceReason::Limit);
}
TEST_CASE("Paths are checked before file acquisition", "[IO4-01][CS-04]") {
    Tree tree;
    REQUIRE(fs::remove(tree.sub / "1.ref"));
    DocumentBudget budget{500000000};
    std::optional<ReferenceIssue> issue;
    for (auto name :
         {"../1.ref", "/1.ref", "C:1.ref", "\\\\\\\\host\\\\share", "file:stream", "t/", "."}) {
        CAPTURE(name);
        auto parent = ReferenceInput::memory(bytes(replace("8.ref", name)), {7}, tree.sub,
                                             acquisition, budget, {}, issue);
        REQUIRE(parent);
        auto rejected = acquire_root_references(*parent, limits, budget, {}, issue);
        REQUIRE_FALSE(rejected);
        REQUIRE((issue->reason == ReferenceReason::Path ||
                 issue->reason == ReferenceReason::RootEscape));
    }
}
TEST_CASE("Snapshot admission includes the final one-byte EOF probe and aggregate budgets",
          "[IO4-01][CS-04]") {
    Tree tree;
    DocumentBudget budget{500000000};
    std::optional<ReferenceIssue> issue;
    auto parent =
        ReferenceInput::memory(bytes(fixture()), {7}, tree.sub, acquisition, budget, {}, issue);
    REQUIRE(parent);
    auto deny = [&](SnapshotLimits quota) {
        auto failed = acquire_root_references(*parent, quota, budget, {}, issue);
        REQUIRE_FALSE(failed);
        REQUIRE(failed.error().code == Code::ResourceExceeded);
    };
    for (auto member :
         {&SnapshotLimits::declarations, &SnapshotLimits::sources, &SnapshotLimits::depth,
          &SnapshotLimits::path_bytes, &SnapshotLimits::work}) {
        auto quota = limits;
        if (member == &SnapshotLimits::work)
            quota.work = 0;
        else
            --(quota.*member);
        deny(quota);
    }
    for (auto member :
         {&FileLimits::bytes, &FileLimits::requested, &FileLimits::reads, &FileLimits::hashed}) {
        auto one = limits, total = limits;
        --(one.file.*member);
        --(total.total.*member);
        deny(one);
        deny(total);
    }
    std::stop_source cancel;
    cancel.request_stop();
    auto stopped = acquire_root_references(*parent, limits, budget, cancel.get_token(), issue);
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    REQUIRE(acquire_root_references(*parent, limits, budget, {}, issue));
}
TEST_CASE("The real R-05 manifest files and observation tables match all declared digests",
          "[IO4-01][CS-04]") {
    DocumentBudget budget{500000000};
    std::optional<ReferenceIssue> issue;
    for (auto route : {"parametric", "gmsh", "nastran"}) {
        CAPTURE(route);
        auto parent = ReferenceInput::file(fs::path(UVLAS_REFERENCE_INPUTS) / route / "case.json",
                                           {7}, acquisition, budget, {}, issue);
        REQUIRE(parent);
        auto result = LoadedCase::capture(std::move(*parent), {20, 20, 2048, 8, 100000, per, per},
                                          budget, {}, issue);
        REQUIRE(result);
        REQUIRE(result->references());
        REQUIRE(result->references()->sources().size() == (Text{route} == "parametric" ? 1 : 3));
    }
}
TEST_CASE("A loaded Case retains all direct sources after the files are replaced",
          "[IO4-01][IO4-02][CS-04]") {
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<LoadedCase>);
    STATIC_REQUIRE_FALSE(std::is_copy_constructible_v<LoadedCase>);
    for (bool from_file : {true, false}) {
        CAPTURE(from_file);
        Tree tree;
        auto path = tree.sub / "case.json";
        auto model = fixture();
        put(path, model);
        DocumentBudget budget{500000000};
        std::optional<ReferenceIssue> issue;
        auto input = from_file ? ReferenceInput::file(path, {71}, acquisition, budget, {}, issue)
                               : ReferenceInput::memory(bytes(model), {71}, tree.sub, acquisition,
                                                        budget, {}, issue);
        REQUIRE(input);
        const auto id = input->catalog().identity();
        REQUIRE(id);
        auto result = LoadedCase::capture(std::move(*input), limits, budget, {}, issue);
        REQUIRE(result);
        REQUIRE_FALSE(issue);
        model.assign(model.size(), '!');
        for (int i = 1; i <= 8; ++i) {
            const auto target = tree.sub / (std::to_string(i) + ".ref");
            fs::rename(target, tree.sub / (std::to_string(i) + ".old"));
            put(target, "abd");
        }
        const auto loaded = std::move(*result);
        REQUIRE(loaded.input().check_origin(CaseUse::Run));
        REQUIRE(loaded.input().check_origin(CaseUse::Resume).has_value() == from_file);
        const auto& catalog = loaded.input().catalog();
        REQUIRE(catalog.identity());
        REQUIRE(catalog.identity()->digest == id->digest);
        const auto* files = loaded.references();
        REQUIRE(files);
        REQUIRE(files->sources().size() == 8);
        REQUIRE(files->declarations().size() == 9);
        for (const auto& ref : catalog.files()) {
            const auto data = files->lookup(catalog, ref.id, ref.role);
            REQUIRE(data);
            REQUIRE(std::ranges::equal(*data, bytes("abc")));
        }
        const auto changed = replace("1.ref", "x.ref");
        auto other =
            ReferenceInput::memory(bytes(changed), {71}, tree.sub, acquisition, budget, {}, issue);
        REQUIRE(other);
        const auto stale = files->lookup(other->catalog(), {1}, "nastran-deck");
        REQUIRE_FALSE(stale);
        REQUIRE(stale.error().code == Code::StaleGeneration);
    }
}
TEST_CASE("Capture never publishes a partial Case or consumes a failed parent", "[IO4-02][CS-04]") {
    Tree tree;
    DocumentBudget budget{500000000};
    std::optional<ReferenceIssue> issue;
    auto input =
        ReferenceInput::memory(bytes(fixture()), {21}, tree.sub, acquisition, budget, {}, issue);
    REQUIRE(input);
    const auto identity = input->catalog().identity();
    REQUIRE(identity);
    const auto attempt = [&](SnapshotLimits plan) {
        return LoadedCase::capture(std::move(*input), plan, budget, {}, issue);
    };
    auto small = limits;
    --small.total.hashed;
    const auto refused = attempt(small);
    REQUIRE_FALSE(refused);
    REQUIRE(refused.error().code == Code::ResourceExceeded);
    REQUIRE(issue);
    REQUIRE(issue->reason == ReferenceReason::Limit);
    put(tree.sub / "8.ref", "bad");
    const auto stale = attempt(limits);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::InvalidInput);
    REQUIRE(issue);
    REQUIRE(issue->reason == ReferenceReason::Digest);
    REQUIRE(issue->node == input->catalog().files().back().node);
    REQUIRE(input->catalog().identity());
    REQUIRE(input->catalog().identity()->digest == identity->digest);
    put(tree.sub / "8.ref", "abc");
    auto accepted = attempt(limits);
    REQUIRE(accepted);
    REQUIRE_FALSE(issue);
    REQUIRE(accepted->references());
    REQUIRE(accepted->references()->sources().size() == 8);
    auto invalid = attempt(limits);
    REQUIRE_FALSE(invalid);
    REQUIRE(issue);
    REQUIRE(issue->reason == ReferenceReason::Origin);
}
TEST_CASE("An unreferenced memory Case needs no capture resources or root", "[IO4-02][CS-04]") {
    DocumentBudget budget{500000000};
    std::optional<ReferenceIssue> issue;
    auto input = ReferenceInput::memory(bytes(fixture("structural_static")), {2}, {}, acquisition,
                                        budget, {}, issue);
    REQUIRE(input);
    DocumentBudget empty{};
    std::stop_source cancel;
    cancel.request_stop();
    auto stopped = LoadedCase::capture(std::move(*input), {}, empty, cancel.get_token(), issue);
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    REQUIRE(issue);
    REQUIRE(issue->reason == ReferenceReason::Stop);
    auto loaded = LoadedCase::capture(std::move(*input), {}, empty, {}, issue);
    REQUIRE(loaded);
    REQUIRE_FALSE(issue);
    REQUIRE(empty.charged == 0);
    REQUIRE_FALSE(loaded->references());
    REQUIRE(loaded->input().check_origin(CaseUse::Prepare));
    REQUIRE_FALSE(loaded->input().check_origin(CaseUse::Run));
}
#endif
} // namespace
