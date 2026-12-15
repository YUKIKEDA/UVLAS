#include "checkpoint_fingerprints.hpp"
#include "source_digest.hpp"

#include <catch2/catch_test_macros.hpp>

#include <functional>

namespace {
namespace core = uvlas::core;
namespace cp = uvlas::io::detail;

constexpr std::array flow{std::byte{0}, std::byte{128}};
constexpr std::array geometry{std::byte{'A'}, std::byte{'B'}, std::byte{'C'}};
constexpr cp::CheckpointFingerprintRecord record(std::string_view key,
                                                 std::span<const std::byte> bytes) {
    return {key, bytes.size(), bytes.data(),
            [](const auto& input, cp::CheckpointFingerprintSink& sink) noexcept {
                const std::span view{static_cast<const std::byte*>(input.source),
                                     static_cast<std::size_t>(input.encoded_size)};
                const auto split = view.size() / 2;
                if (auto first = sink.write(view.first(split)); !first)
                    return first;
                return sink.write(view.subspan(split));
            }};
}
constexpr std::array records{record("flow", flow), record("geometry", geometry)};
constexpr auto known_fields = [] {
    std::array<cp::CheckpointFingerprintGroup, cp::checkpoint_fingerprint_members.size()> groups{};
    groups.fill({1, records});
    return groups;
}();
constexpr cp::CheckpointFingerprintLimits exact_limit{14, 816};

using Code = core::FailureCode;
constexpr auto recover = core::Operation::Recover;
constexpr auto save = core::Operation::SaveCheckpoint;
} // namespace

TEST_CASE("Checkpoint fingerprints match independently framed SHA-256 known answers",
          "[FD-08][IO4-06][verification][property]") {
    // struct.pack('<Q') and hashlib.sha256, with identical record bodies in all domains.
    constexpr std::array<std::string_view, 7> expected{
        "5669a92d1e620f269743067b62554d040ce4551865dc797b18648c3d277ce2f7",
        "05d1048fd21f91bf8e0f98e51f4c28038f0306444b1e449cfd27552262c98630",
        "9383d30875988c5782bc84fdbd1ffab5fc75be907b37bbd5e139c8c05a544a87",
        "bf822556c4b41daab08a09e8cf5f9c3768ef49a9a1afda40100901f46068e6cc",
        "c9b7b3fdb11120ca37e25a6411e53deaf1d92025055fa05ad5b9d262b6420186",
        "34941d4733c9a35aed22d009a9bbaba5cd7464f83768bac8ba59bea09ec15ebf",
        "8a8908525b8032aa7116622da6a4158d86d967f3cc18ab0c35e374d9901951db"};
    const auto restored = cp::frame_checkpoint_fingerprints(known_fields, exact_limit, recover, {});
    const auto saved = cp::frame_checkpoint_fingerprints(known_fields, exact_limit, save, {});
    REQUIRE(restored);
    REQUIRE(saved);
    CHECK(*saved == *restored);
    for (std::size_t i = 0; i < expected.size(); ++i) {
        const auto member = cp::checkpoint_fingerprint_members[i];
        CAPTURE(member.name);
        const auto independent = cp::decode_source_digest(expected[i]);
        REQUIRE(independent);
        CHECK(*restored.*(member.digest) == independent);
    }
}

TEST_CASE("Checkpoint fingerprint version and retained value bytes affect only their group",
          "[FD-08][IO4-06][verification][property]") {
    const auto before = cp::frame_checkpoint_fingerprints(known_fields, exact_limit, recover, {});
    REQUIRE(before);

    auto changed_records = records;
    constexpr std::array modified{std::byte{0}, std::byte{129}};
    changed_records.front() = record("flow", modified);
    for (std::size_t changed = 0; changed < known_fields.size(); ++changed) {
        for (const bool version : {false, true}) {
            CAPTURE(changed, version);
            auto changed_fields = known_fields;
            if (version)
                changed_fields[changed].encoding_version = 2;
            else
                changed_fields[changed].records = changed_records;
            const auto result =
                cp::frame_checkpoint_fingerprints(changed_fields, exact_limit, recover, {});
            REQUIRE(result);
            for (std::size_t i = 0; i < changed_fields.size(); ++i) {
                CAPTURE(i);
                const auto member = cp::checkpoint_fingerprint_members[i];
                CHECK((*result.*(member.digest) == *before.*(member.digest)) == (i != changed));
            }
        }
    }
}

TEST_CASE("Checkpoint fingerprint framing rejects invalid key order and exhausted budgets",
          "[FD-08][IO4-06][verification][negative]") {
    const auto check_failure = [](const auto& result, Code code) {
        REQUIRE_FALSE(result);
        CHECK(result.error().code == code);
        CHECK(result.error().operation == recover);
    };
    check_failure(cp::frame_checkpoint_fingerprints(known_fields, {13, 816}, recover, {}),
                  Code::ResourceExceeded);
    check_failure(cp::frame_checkpoint_fingerprints(known_fields, {14, 815}, recover, {}),
                  Code::ResourceExceeded);

    auto malformed = known_fields;
    auto reordered = records;
    std::swap(reordered[0], reordered[1]);
    malformed.back().records = reordered;
    check_failure(cp::frame_checkpoint_fingerprints(malformed, exact_limit, recover, {}),
                  Code::InvalidInput);
    reordered[1] = reordered[0];
    check_failure(cp::frame_checkpoint_fingerprints(malformed, exact_limit, recover, {}),
                  Code::InvalidInput);
    reordered[1].key = "\x80";
    check_failure(cp::frame_checkpoint_fingerprints(malformed, exact_limit, recover, {}),
                  Code::InvalidInput);

    reordered = records;
    reordered[1].emit = [](const auto&,
                           cp::CheckpointFingerprintSink&) noexcept -> core::Result<void> {
        return {};
    };
    check_failure(cp::frame_checkpoint_fingerprints(malformed, exact_limit, recover, {}),
                  Code::InvalidInput);
    reordered = records;
    reordered[1].emit = [](const auto&, cp::CheckpointFingerprintSink& sink) noexcept {
        constexpr std::array<std::byte, 4> too_large{};
        [[maybe_unused]] const auto ignored = sink.write(too_large);
        return core::Result<void>{};
    };
    check_failure(cp::frame_checkpoint_fingerprints(malformed, exact_limit, recover, {}),
                  Code::InvalidInput);

    std::stop_source during_value;
    const auto cancellation = std::ref(during_value);
    reordered = records;
    reordered[1].source = &cancellation;
    reordered[1].emit = [](const auto& input, cp::CheckpointFingerprintSink& sink) noexcept {
        const std::span view{geometry};
        if (auto first = sink.write(view.first(1)); !first)
            return first;
        static_cast<const std::reference_wrapper<std::stop_source>*>(input.source)
            ->get()
            .request_stop();
        return sink.write(view.subspan(1));
    };
    check_failure(cp::frame_checkpoint_fingerprints(malformed, exact_limit, recover,
                                                    during_value.get_token()),
                  Code::Cancelled);

    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 requires mutable request_stop().
    std::stop_source stop;
    stop.request_stop();
    check_failure(cp::frame_checkpoint_fingerprints(malformed, {0, 0}, recover, stop.get_token()),
                  Code::Cancelled);
}
