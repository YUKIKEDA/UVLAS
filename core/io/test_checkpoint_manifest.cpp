#include "io/checkpoint_manifest.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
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
} // namespace
