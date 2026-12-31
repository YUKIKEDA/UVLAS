#include "io/checkpoint_directory.hpp"
#include "io/checkpoint_manifest.hpp"
#include "io/checkpoint_native.hpp"
#include "io/environment_chunk.hpp"
#include "io/execution_chunk.hpp"
#include "io/flutter_directory.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <chrono>
#include <fstream>
#include <future>
#include <limits>
namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
using Text = std::string_view;
constexpr ManifestLimits caps{
    {100000, 64, 10000, 10000, 4096, 128, 100000, Admission::EstimateAdmission, 1ULL << 30},
    1ULL << 25,
    10,
    3,
    1024,
    1024};
constexpr SourceDigest empty_hash{227, 176, 196, 66,  152, 252, 28,  20, 154, 251, 244,
                                  200, 153, 111, 185, 36,  39,  174, 65, 228, 100, 155,
                                  147, 76,  164, 149, 153, 27,  120, 82, 184, 85};
constexpr SourceDigest counter_hash{138, 133, 31,  248, 46, 231, 4,   138, 208, 158, 195,
                                    132, 127, 29,  223, 68, 148, 65,  4,   210, 203, 209,
                                    126, 244, 227, 219, 34, 198, 120, 90,  13,  69};
auto bytes(Text s) {
    return std::as_bytes(std::span(s));
}
Fingerprints fingerprints() {
    Fingerprints ids{};
    for (std::size_t i = 0; i < ids.size(); ++i)
        ids[i].fill(static_cast<unsigned char>(i + 1));
    return ids;
}
std::vector<CheckpointChunk> chunks() {
    return {{"z-scalar", ChunkType::U64, {}, {0, 1, 2, 3, 4, 5, 6, 7}, counter_hash},
            {"x_empty", ChunkType::F64, {INT64_MAX, INT64_MAX, 0}, {}, empty_hash},
            {"y1", ChunkType::I64, {1, 1}, {0, 1, 2, 3, 4, 5, 6, 7}, counter_hash}};
}
template <class T>
void fails(const uvlas::numeric::Result<T>& result, Code code = Code::CheckpointCorrupt) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == code);
}
// Independent Python json.dumps and hashlib oracle, deliberately unsorted.
constexpr Text unsorted =
    R"({"schema":"uvlas.checkpoint/1","byte_order":"little","fingerprints":{"model":"0101010101010101010101010101010101010101010101010101010101010101","basis":"0202020202020202020202020202020202020202020202020202020202020202","material":"0303030303030303030303030303030303030303030303030303030303030303","constraint":"0404040404040404040404040404040404040404040404040404040404040404","algorithm":"0505050505050505050505050505050505050505050505050505050505050505","precision":"0606060606060606060606060606060606060606060606060606060606060606","version":"0707070707070707070707070707070707070707070707070707070707070707"},"chunks":[{"name":"z-scalar","dtype":"u64","shape":[],"bytes":8,"sha256":"8a851ff82ee7048ad09ec3847f1ddf44944104d2cbd17ef4e3db22c6785a0d45"},{"name":"x_empty","dtype":"f64","shape":[9223372036854775807,9223372036854775807,0],"bytes":0,"sha256":"e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"},{"name":"y1","dtype":"i64","shape":[1,1],"bytes":8,"sha256":"8a851ff82ee7048ad09ec3847f1ddf44944104d2cbd17ef4e3db22c6785a0d45"}]})";
TEST_CASE("The manifest owns sorted declarations and verifies all three payload types",
          "[IO4-06][J1-D08]") {
    const auto ids = fingerprints();
    auto data = chunks();
    auto specs = decode_manifest(ids, bytes(unsorted), caps);
    REQUIRE(specs);
    REQUIRE(specs->size() == 3);
    REQUIRE((*specs)[0].name == "x_empty");
    REQUIRE((*specs)[1].name == "y1");
    REQUIRE((*specs)[2].name == "z-scalar");
    REQUIRE((*specs)[0].bytes == 0);
    REQUIRE((*specs)[2].shape.empty());
    REQUIRE(verify_chunks(*specs, data, caps));
    auto encoded = encode_manifest(ids, data, caps);
    REQUIRE(encoded);
    REQUIRE(encoded->find("x_empty") < encoded->find("y1"));
    REQUIRE(encoded->find("y1") < encoded->find("z-scalar"));
    std::ranges::reverse(data);
    auto other = encode_manifest(ids, data, caps);
    REQUIRE(other);
    REQUIRE(*other == *encoded);
    auto read = decode_manifest(ids, bytes(*encoded), caps);
    REQUIRE(read);
    encoded->clear();
    REQUIRE(*read == *specs);
    REQUIRE(verify_chunks(*read, data, caps));
    data.front().bytes[0] ^= 1;
    fails(verify_chunks(*read, data, caps));
    fails(encode_manifest(ids, data, caps));
    data = chunks();
    data.front().name = "x_empty";
    fails(encode_manifest(ids, data, caps));
    data = chunks();
    data.pop_back();
    fails(verify_chunks(*read, data, caps));
    data = chunks();
    data[2].dtype = ChunkType::F64;
    fails(verify_chunks(*read, data, caps));
    data = chunks();
    data[2].shape = {1};
    fails(verify_chunks(*read, data, caps));
}
TEST_CASE("Manifest schema, seven groups and payload constraints are checked independently",
          "[IO4-06]") {
    auto ids = fingerprints();
    for (auto& id : ids) {
        id.back() ^= 1;
        fails(decode_manifest(ids, bytes(unsorted), caps), Code::CheckpointIncompatible);
        id.back() ^= 1;
    }
    auto bad = [&](Text from, Text to, Code c = Code::CheckpointCorrupt) {
        std::string s(unsorted);
        const auto pos = s.find(from);
        REQUIRE(pos != std::string::npos);
        s.replace(pos, from.size(), to);
        fails(decode_manifest(ids, bytes(s), caps), c);
    };
    bad("checkpoint/1", "checkpoint/2", Code::CheckpointIncompatible);
    bad("little", "big", Code::CheckpointIncompatible);
    bad("u64", "f32", Code::CheckpointIncompatible);
    bad("z-scalar", "a/b");
    bad("z-scalar", "a.b");
    bad("z-scalar", "A");
    bad("z-scalar", "y1");
    bad("z-scalar", std::string(65, 'a'));
    bad("z-scalar", "a\\u0000b");
    bad("010101", "0101AF");
    bad("bytes", "extra");
    bad("\"bytes\":8", "\"bytes\":8,\"bytes\":8");
    bad("\"bytes\":8", "\"bytes\":8,\"extra\":0");
    bad("\"bytes\":8", "\"bytes\":8.0");
    bad("\"bytes\":8", "\"bytes\":7");
    bad("[]", "[9223372036854775808]");
    bad("[]", "[-1]");
    bad("[]", "[1.0]");
    bad("[]", "[9223372036854775807,2]");
    bad("\"schema\":", "\"schema\":\"uvlas.checkpoint/1\",\"schema\":");
    fails(decode_manifest(ids, bytes(std::string(unsorted) + "{}"), caps));
    fails(decode_manifest(ids, bytes(std::string("\xef\xbb\xbf") + std::string(unsorted)), caps));
}
TEST_CASE("Limits and cancellation prevent partial manifest publication", "[IO4-06][N4-08]") {
    auto ids = fingerprints();
    auto data = chunks();
    auto read = decode_manifest(ids, bytes(unsorted), caps);
    REQUIRE(read);
    for (unsigned i = 0; i < 6; ++i) {
        auto c = caps;
        if (i == 0)
            c.chunks = 2;
        if (i == 1)
            c.axes = 2;
        if (i == 2)
            c.chunk_bytes = 7;
        if (i == 3)
            c.total_bytes = 15;
        if (i == 4)
            c.storage = 1;
        if (i == 5)
            c.json.source = 1;
        fails(decode_manifest(ids, bytes(unsorted), c), Code::ResourceExceeded);
        fails(encode_manifest(ids, data, c), Code::ResourceExceeded);
        if (i != 5)
            fails(verify_chunks(*read, data, c), Code::ResourceExceeded);
    }
    std::stop_source stop;
    stop.request_stop();
    fails(decode_manifest(ids, bytes(unsorted), caps, stop.get_token()), Code::Cancelled);
    fails(encode_manifest(ids, data, caps, stop.get_token()), Code::Cancelled);
    fails(verify_chunks(*read, data, caps, stop.get_token()), Code::Cancelled);
}

namespace fs = std::filesystem;
namespace disk = checkpoint_detail;
struct Temp {
    fs::path root = fs::temp_directory_path() /
                    ("uvlas-directory-" +
                     std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Temp() {
        REQUIRE(fs::create_directory(root));
    }
    ~Temp() {
        std::error_code ec;
        fs::remove_all(root, ec);
    }
};
constexpr disk::DirectoryLimits plan{caps, 32, 10, 1000000, 1000000};
TEST_CASE("Staged status streams retain boundary bytes and propagate cancellation",
          "[IO4-06][N4-08]") {
    namespace native = checkpoint_native;
    Temp tmp;
    const auto dir = reference_detail::open_root(tmp.root);
    const std::string name = "status.json";
    const std::string prefix(4095, 'x'), suffix(8193, 'y');
    native::write_text(dir, name, {},
                       [&](std::ostream& out) { out << prefix << 'a' << 'b' << suffix << 'c'; });
    std::ifstream input(tmp.root / name, std::ios::binary);
    REQUIRE(input);
    const std::string content{std::istreambuf_iterator<char>(input),
                              std::istreambuf_iterator<char>()};
    REQUIRE(content == prefix + "ab" + suffix + "c");
    const std::string stage_name = ".uvlas-stage-cancelled";
    const auto stage = native::directory(dir, stage_name, true);
    std::stop_source stop;
    try {
        native::write_text(stage, name, stop.get_token(), [&](std::ostream& out) {
            out << suffix << std::flush;
            stop.request_stop();
            out << prefix;
        });
        FAIL("cancelled final flush succeeded");
    } catch (const reference_detail::Stop& failure) {
        REQUIRE(failure.code == Code::Cancelled);
    }
    native::discard(dir, stage, stage_name, {&name, 1});
}
TEST_CASE("Concurrent publication never replaces another checkpoint", "[IO4-06][N4-08]") {
    Temp tmp;
    const auto ids = fingerprints();
    const auto data = chunks();
    const auto save = [&] { return disk::commit(tmp.root, 0, ids, data, plan); };
    auto other = std::async(std::launch::async, save);
    auto one = save();
    auto two = other.get();
    REQUIRE(one.has_value() != two.has_value());
    const auto saved = one ? *one : *two;
    const auto loaded = disk::acquire(tmp.root, saved, ids, plan);
    REQUIRE(loaded);
    REQUIRE(loaded->chunks.size() == 3);
    REQUIRE(loaded->chunks.back() == data.front());
    REQUIRE(loaded->chunks.front() == data[1]);
    REQUIRE(std::distance(fs::directory_iterator(tmp.root), fs::directory_iterator{}) == 1);
    REQUIRE(fs::create_directory(tmp.root / "checkpoint-1"));
    REQUIRE_FALSE(disk::commit(tmp.root, 1, ids, data, plan));
    REQUIRE(fs::is_empty(tmp.root / "checkpoint-1"));
    const auto largest = disk::commit(tmp.root, UINT64_MAX, ids, data, plan);
    REQUIRE(largest);
    const auto selected = disk::latest(tmp.root, ids, plan);
    REQUIRE(selected);
    REQUIRE(selected->saved.number == UINT64_MAX);
    auto wrong = saved;
    wrong.manifest[0] ^= 1;
    fails(disk::acquire(tmp.root, wrong, ids, plan));
    auto small = plan;
    small.entries = 3;
    fails(disk::acquire(tmp.root, saved, ids, small), Code::ResourceExceeded);
    auto changed = ids;
    changed[2][0] ^= 1;
    fails(disk::acquire(tmp.root, saved, changed, plan), Code::CheckpointIncompatible);
}
TEST_CASE("A host selection reads only the exact committed directory", "[IO4-06][FD-08]") {
    Temp tmp;
    const auto ids = fingerprints();
    const auto data = chunks();
    const auto first = disk::commit(tmp.root, 7, ids, data, plan);
    REQUIRE(first);
    REQUIRE(disk::commit(tmp.root, 8, ids, data, plan));
    auto exact = plan;
    exact.candidates = 0;
    const auto path = tmp.root / "checkpoint-7";
    auto result = disk::acquire_selected(path / "", ids, exact);
    REQUIRE(result);
    REQUIRE(result->saved.number == 7);
    REQUIRE(result->saved.manifest == first->manifest);
    for (auto name : {"checkpoint-07", "checkpoint-18446744073709551616", "checkpoint-+7",
                      ".uvlas-stage-7", "manifest.json", "."})
        fails(disk::acquire_selected(tmp.root / name, ids, plan), Code::InvalidInput);
    auto embedded = path.native();
    embedded.push_back(fs::path::value_type{});
    embedded += path.native();
    fails(disk::acquire_selected(fs::path(embedded), ids, plan), Code::InvalidInput);
    std::stop_source stop;
    stop.request_stop();
    fails(disk::acquire_selected(path, ids, plan, stop.get_token()), Code::Cancelled);
    auto wrong = ids;
    wrong[0][1] ^= 1;
    fails(disk::acquire_selected(path, wrong, plan), Code::CheckpointIncompatible);
    fs::remove(path / "manifest.json");
    fails(disk::acquire_selected(path, ids, plan));
    REQUIRE(disk::acquire_selected(tmp.root / "checkpoint-8", ids, plan));
}
TEST_CASE("Interrupted writes and cancelled reads publish no partial state", "[IO4-06][N4-08]") {
    Temp tmp;
    auto ids = fingerprints();
    auto data = chunks();
    for (auto count : {0U, 8U, 16U, 32U, 1000U}) {
        auto low = plan;
        low.transferred = count;
        fails(disk::commit(tmp.root, 3, ids, data, low), Code::ResourceExceeded);
        REQUIRE(fs::is_empty(tmp.root));
    }
    std::stop_source stop;
    stop.request_stop();
    fails(disk::commit(tmp.root, 7, ids, data, plan, stop.get_token()), Code::Cancelled);
    fails(disk::latest(tmp.root, ids, plan, stop.get_token()), Code::Cancelled);
    REQUIRE(fs::is_empty(tmp.root));
}
TEST_CASE("Latest excludes incomplete, incompatible, linked and mixed directories",
          "[IO4-06][J1-D08]") {
    Temp tmp;
    auto ids = fingerprints();
    auto data = chunks();
    REQUIRE(disk::commit(tmp.root, 2, ids, data, plan));
    REQUIRE(disk::commit(tmp.root, 10, ids, data, plan));
    const auto damaged = disk::commit(tmp.root, 11, ids, data, plan);
    REQUIRE(damaged);
    auto wrong = ids;
    wrong[0][0] ^= 1;
    REQUIRE(disk::commit(tmp.root, 12, wrong, data, plan));
    auto path = tmp.root / "checkpoint-11";
    const auto extra = path / "chunk-X.bin";
    std::ofstream(extra).put('x');
    fails(disk::acquire(tmp.root, *damaged, ids, plan));
    REQUIRE(fs::remove(extra));
    auto file = path / "chunk-y1.bin";
    std::ofstream(file, std::ios::binary | std::ios::trunc) << "12345678";
    fails(disk::acquire(tmp.root, *damaged, ids, plan));
    REQUIRE(fs::remove(file));
    fails(disk::acquire(tmp.root, *damaged, ids, plan));
#ifndef _WIN32
    fs::create_symlink(tmp.root / "checkpoint-10" / "chunk-y1.bin", file);
    fails(disk::acquire(tmp.root, *damaged, ids, plan));
    fs::create_directory_symlink(tmp.root / "checkpoint-10", tmp.root / "checkpoint-14");
#endif
    for (auto name : {"checkpoint-13", "checkpoint-099", "checkpoint-18446744073709551616",
                      ".uvlas-stage-15"}) {
        REQUIRE(fs::create_directory(tmp.root / name));
    }
    const auto latest = disk::latest(tmp.root, ids, plan);
    REQUIRE(latest);
    REQUIRE(latest->saved.number == 10);
    auto low = plan;
    low.candidates = 1;
    fails(disk::latest(tmp.root, ids, low), Code::ResourceExceeded);
    low = plan;
    low.transferred = 1;
    fails(disk::latest(tmp.root, ids, low), Code::ResourceExceeded);
}
TEST_CASE("Flutter directories bind the complete typed inventory before physical replay",
          "[IO4-06][J1-D08][QA-06]") {
    namespace num = uvlas::numeric;
    using Clock = num::ExecutionBudget::Clock;
    const auto ids = fingerprints();
    Temp tmp;
    auto limits = plan;
    limits.manifest.chunk_bytes = 65536;
    limits.manifest.total_bytes = 131072;
    const auto& m = limits.manifest;
    const num::ExecutionLimit current{60000000000ULL, 18};
    const auto clock =
        num::ExecutionBudget::start(Clock::now(), current, num::ExecutionRecord{current, {50, 7}});
    REQUIRE(clock);
    const auto env = environment_chunk(m.chunk_bytes);
    REQUIRE(env);
    // Synthetic payloads isolate inventory and budget checks. Semantic
    // replay with a real regular spectrum belongs to the Case test.
    auto block = [](std::string name) {
        return CheckpointChunk{
            std::move(name), ChunkType::U64, {1}, {0, 1, 2, 3, 4, 5, 6, 7}, counter_hash};
    };
    auto bind = [&](std::vector<CheckpointChunk> data) {
        auto execution = flutter_execution_chunks(ids, data, m, *clock);
        REQUIRE(execution);
        data.push_back(std::move(execution->binding));
        data.push_back(std::move(execution->budget));
        return data;
    };
    std::vector<CheckpointChunk> state{block("flutter_regular_v1_9"), block("flutter_anchor_v1_3"),
                                       block("flutter_queue_v1"),     block("flutter_regular_v1_2"),
                                       block("flutter_anchor_v1_17"), *env};
    const auto saved = bind(state);
    REQUIRE(disk::commit(tmp.root, 9, ids, saved, limits));
    const auto path = tmp.root / "checkpoint-9";
    auto loaded = acquire_flutter(path, ids, limits, Clock::now(), {current.nanoseconds * 2, 99});
    REQUIRE(loaded);
    REQUIRE(loaded->spectra.size() == 2);
    REQUIRE(loaded->parents.size() == 2);
    REQUIRE(loaded->schedule.name == "flutter_queue_v1");
    const auto budget = loaded->budget.window();
    REQUIRE(budget.cumulative.spent.iterations == 7);
    REQUIRE(budget.cumulative.limit.iterations == 18);
    REQUIRE(budget.available_nanoseconds < current.nanoseconds);
    fails(acquire_flutter(path, ids, limits, Clock::now(), {current.nanoseconds, 6}),
          Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    fails(acquire_flutter(path, ids, limits, Clock::now(), current, {}, stop.get_token()),
          Code::Cancelled);
    auto reject = [&](std::vector<CheckpointChunk> data) {
        fails(unpack_flutter({{}, std::move(data)}, ids, m, Clock::now(), current));
    };
    for (auto name : {"unknown", "flutter_modes_v1_3", "flutter_anchor_v1_0",
                      "flutter_anchor_v1_01", "flutter_regular_v1_", "flutter_regular_v1_2x",
                      "flutter_regular_v1_18446744073709551616"}) {
        CAPTURE(name);
        auto extra = state;
        extra.push_back(block(name));
        reject(bind(std::move(extra)));
    }
    auto no_env = state;
    no_env.pop_back();
    reject(bind(std::move(no_env)));
    auto mixed = saved;
    mixed.front().name = "flutter_regular_v1_8";
    // A newly computed outer manifest must not make an old binding valid.
    REQUIRE(disk::commit(tmp.root, 10, ids, mixed, limits));
    fails(acquire_flutter(tmp.root / "checkpoint-10", ids, limits, Clock::now(), current));
    auto invalid = state;
    invalid.back() = block("execution_environment_v1");
    reject(bind(std::move(invalid)));
    auto missing = saved;
    missing.pop_back();
    reject(std::move(missing));
    auto duplicate = saved;
    duplicate.push_back(saved.back());
    reject(std::move(duplicate));

    constexpr auto all = FlutterContents::AllPoints;
    auto two_seeds = state;
    two_seeds[1] = block("flutter_point_v1_2");
    two_seeds[4] = block("flutter_point_v1_9");
    two_seeds.push_back(block("flutter_scan_v1_9"));
    two_seeds.push_back(block("flutter_scan_v1_2"));
    const auto full = bind(two_seeds);
    REQUIRE(disk::commit(tmp.root, 11, ids, full, limits));
    auto complete =
        acquire_flutter(tmp.root / "checkpoint-11", ids, limits, all, Clock::now(), current);
    REQUIRE(complete);
    REQUIRE(complete->parents.empty());
    REQUIRE(complete->critical.size() == 2);
    REQUIRE(complete->spectra.size() == 2);
    REQUIRE(complete->points.size() == 2);
    reject(full);
    auto reject_all = [&](std::vector<CheckpointChunk> data) {
        fails(unpack_flutter({{}, bind(std::move(data))}, ids, m, all, Clock::now(), current));
    };
    auto extra_point = two_seeds;
    extra_point[4] = block("flutter_point_v1_7");
    reject_all(std::move(extra_point));
    auto missing_point = two_seeds;
    missing_point.erase(missing_point.begin() + 1);
    reject_all(std::move(missing_point));
    auto extra_scan = two_seeds;
    extra_scan.back() = block("flutter_scan_v1_5");
    reject_all(std::move(extra_scan));
    two_seeds.resize(6);
    reject_all(std::move(two_seeds));
}
} // namespace
