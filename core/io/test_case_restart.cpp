#include "app/catalog.hpp"
#include "io/checkpoint_directory.hpp"
#include "io/reference_native.hpp"

#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>

#include <chrono>
#include <fstream>

namespace {
namespace fs = std::filesystem;
namespace disk = uvlas::io::checkpoint_detail;
namespace app = uvlas::app;
using namespace uvlas::io;
using uvlas::numeric::Code;
using Json = nlohmann::json;
constexpr disk::RestartLimits plan{
    512,
    512,
    8,
    {{app::acquisition.input, 1ULL << 27, 16, 4, 1024, 4096}, 32, 10, 1000000, 1000000}};
constexpr SourceDigest hash{138, 133, 31,  248, 46, 231, 4,   138, 208, 158, 195,
                            132, 127, 29,  223, 68, 148, 65,  4,   210, 203, 209,
                            126, 244, 227, 219, 34, 198, 120, 90,  13,  69};
std::string hex(SourceDigest digest) {
    constexpr std::string_view digits = "0123456789abcdef";
    std::string result;
    for (auto b : digest) {
        result += digits[b >> 4];
        result += digits[b & 15U];
    }
    return result;
}
struct Folder {
    fs::path before = fs::current_path();
    fs::path path = fs::temp_directory_path() /
                    ("uvlas-case-restart-" +
                     std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Folder() {
        REQUIRE(fs::create_directory(path));
    }
    ~Folder() {
        std::error_code ec;
        fs::current_path(before, ec);
        fs::remove_all(path, ec);
    }
};
struct Example {
    Folder folder;
    fs::path base = folder.path / "source", cwd = folder.path / "cwd", inside = base / u8"解析";
    Fingerprints ids{};
    std::vector<CheckpointChunk> chunks{
        {"history", ChunkType::U64, {1}, {0, 1, 2, 3, 4, 5, 6, 7}, hash}};
    Json document;
    std::optional<disk::RestartIssue> issue;
    Example() {
        std::ifstream in(fs::path(UVLAS_SCHEMA_INPUTS) / "structural_static.json");
        REQUIRE(in.good());
        in >> document;
        REQUIRE(fs::create_directories(inside));
        REQUIRE(fs::create_directories(cwd / u8"解析"));
        ids[0].fill(17);
        const auto real = disk::commit(inside, 7, ids, chunks, plan.directory);
        REQUIRE(real);
        auto other = ids;
        other[1].fill(51);
        REQUIRE(disk::commit(cwd / u8"解析", 7, other, chunks, plan.directory));
        REQUIRE(disk::commit(inside, 8, other, chunks, plan.directory));
        document["restart"] = {{"directory", "not-opened\\..//./解析/checkpoint-7"},
                               {"manifest_sha256", hex(real->manifest)},
                               {"compatibility", "same_environment_bitwise"},
                               {"budget", Json::array()}};
    }
    CheckedCase memory(bool rooted = true) {
        const auto data = document.dump();
        DocumentBudget budget{app::memory_bytes};
        std::optional<ReferenceIssue> why;
        auto root = rooted ? std::optional{base} : std::nullopt;
        auto value = app::capture(ReferenceInput::memory(std::as_bytes(std::span(data)), {1}, root,
                                                         app::acquisition, budget, {}, why),
                                  budget, {}, why);
        REQUIRE(value);
        return std::move(*value);
    }
    auto acquire(const CheckedCase& source, disk::RestartLimits limits = plan,
                 std::stop_token stop = {}) {
        return disk::acquire_case(source.input(), ids, limits, issue, stop);
    }
    void reject(const CheckedCase& source, Code code, disk::RestartLimits limits = plan) {
        auto result = acquire(source, limits);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
        REQUIRE(std::string_view(result.error().operation.data()) == "Recover");
        REQUIRE(issue);
        REQUIRE(issue->node);
    }
};
TEST_CASE("Case restart pins the directory for both file and memory snapshots",
          "[FD-08][IO4-06][CS-04]") {
    Example e;
    const auto file = e.base / "case.json";
    std::ofstream(file) << e.document.dump();
    auto input = app::load_case(file);
    REQUIRE(input);
    auto memory = e.memory();
    auto unrooted = e.memory(false);
    fs::current_path(e.cwd);
#ifdef __linux__
    fs::rename(e.base, e.folder.path / "moved");
    fs::create_directory(e.base);
#else
    std::error_code ec;
    fs::rename(e.base, e.folder.path / "moved", ec);
    REQUIRE(ec);
#endif
    e.reject(unrooted, Code::InvalidInput);
    for (const auto* source : {&*input, &memory}) {
        auto loaded = e.acquire(*source);
        REQUIRE(loaded);
        REQUIRE_FALSE(e.issue);
        REQUIRE(loaded->directory.saved.number == 7);
        REQUIRE(loaded->directory.chunks == e.chunks);
        REQUIRE(loaded->compatibility == disk::Compatibility::SameEnvironmentBitwise);
        const auto budget = loaded->budget_for(source->input());
        REQUIRE(budget);
        REQUIRE(budget->size() == 0);
    }
}
TEST_CASE("Case restart distinguishes invalid paths, unavailable data and exhaustion",
          "[FD-08][IO4-06][N4-08]") {
    Example e;
    auto& restart = e.document["restart"];
    for (const auto* path :
         {"/checkpoint-7", "C:checkpoint-7", "C:/checkpoint-7", "\\\\host\\checkpoint-7",
          "../checkpoint-7", "a/../../checkpoint-7", "dir:ads/checkpoint-7", "checkpoint-7/", ".",
          "a/..", "checkpoint-07", "checkpoint-+7", "checkpoint-18446744073709551616",
          ".uvlas-stage-7", "checkpoint-7/another"}) {
        CAPTURE(path);
        restart["directory"] = path;
        e.reject(e.memory(), Code::InvalidInput);
    }
    restart["directory"] = "解析/checkpoint-9";
    e.reject(e.memory(), Code::CheckpointCorrupt);
    restart["directory"] = "解析/checkpoint-8";
    e.reject(e.memory(), Code::CheckpointCorrupt);
#ifdef __linux__
    fs::create_directory_symlink(e.inside, e.base / "alias");
    restart["directory"] = "alias/checkpoint-7";
    e.reject(e.memory(), Code::CheckpointCorrupt);
    fs::create_directory_symlink(e.inside / "checkpoint-7", e.base / "checkpoint-7");
    restart["directory"] = "checkpoint-7";
    e.reject(e.memory(), Code::CheckpointCorrupt);
#endif
    restart["directory"] = "解析//./checkpoint-7";
    const auto src = e.memory();
    auto exact = plan;
    exact.original_bytes = std::string_view("解析//./checkpoint-7").size();
    exact.normalized_bytes = std::string_view("解析/checkpoint-7").size();
    exact.components = 2;
    REQUIRE(e.acquire(src, exact));
    for (auto field : {&disk::RestartLimits::original_bytes, &disk::RestartLimits::normalized_bytes,
                       &disk::RestartLimits::components}) {
        auto low = exact;
        --(low.*field);
        e.reject(src, Code::ResourceExceeded, low);
    }
    auto small = plan;
    small.directory.storage = 1;
    e.reject(src, Code::ResourceExceeded, small);
    std::stop_source stop;
    stop.request_stop();
    const auto cancelled = e.acquire(src, plan, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    e.ids[4][0] ^= 1;
    e.reject(src, Code::CheckpointIncompatible);
    e.ids[4][0] ^= 1;
    REQUIRE(e.acquire(src));
}
TEST_CASE("Cross-environment selection preserves its mode and observation budgets",
          "[FD-08][IO4-06]") {
    Example e;
    auto& restart = e.document["restart"];
    restart["compatibility"] = "qualified_cross_environment";
    for (const auto& observation : e.document["observations"])
        restart["budget"].push_back(observation.at("budget"));
    const auto src = e.memory();
    const auto loaded = e.acquire(src);
    REQUIRE(loaded);
    REQUIRE(loaded->compatibility == disk::Compatibility::QualifiedCrossEnvironment);
    const auto budget = loaded->budget_for(src.input());
    REQUIRE(budget);
    REQUIRE(budget->size() == e.document["observations"].size());
    restart["manifest_sha256"] = std::string(64, '0');
    auto revised = e.memory();
    const auto stale = loaded->budget_for(revised.input());
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    e.reject(revised, Code::CheckpointCorrupt);
}
#ifdef __linux__
TEST_CASE("Directory acquisition never downgrades openat2 constraints", "[IO4-06][FD-08]") {
    Folder tree;
    namespace ref = uvlas::io::reference_detail;
    const auto root = ref::open_root(tree.path);
    for (auto error : {ENOSYS, EINVAL, EOPNOTSUPP, ENOMEM, EMFILE, ENFILE}) {
        unsigned attempts = 0;
        std::optional<Code> failure;
        try {
            (void)ref::open_beneath(root, "nested/checkpoint-3", true,
                                    [&](int fd, const char* path, const open_how& policy) {
                                        ++attempts;
                                        REQUIRE(fd == root.get());
                                        REQUIRE(std::string_view(path) == "nested/checkpoint-3");
                                        REQUIRE((policy.flags & O_DIRECTORY) != 0);
                                        REQUIRE(policy.resolve ==
                                                (RESOLVE_BENEATH | RESOLVE_NO_SYMLINKS));
                                        errno = error;
                                        return -1L;
                                    });
        } catch (const ref::Stop& e) {
            failure = e.code;
        }
        REQUIRE(attempts == 1);
        const bool capability = error == ENOSYS || error == EINVAL || error == EOPNOTSUPP;
        REQUIRE(failure == (capability ? Code::Unsupported : Code::ResourceExceeded));
    }
}
#endif
} // namespace
