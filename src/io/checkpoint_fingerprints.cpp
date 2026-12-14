#include "checkpoint_fingerprints.hpp"

#include "checkpoint_manifest.hpp"
#include "source_digest.hpp"

#include <algorithm>
#include <uvlas/io/si_case.hpp>

namespace uvlas::io::detail {
namespace {

constexpr std::string_view domain = "uvlas.checkpoint.fingerprint";
constexpr std::size_t hash_block_bytes = std::size_t{64} * 1024;

struct FingerprintFrame {
    boost::hash2::sha2_256 hash;
    std::uint64_t& remaining_bytes;
    core::Operation operation{};
    const std::stop_token& stop;

    core::Result<void> write(std::span<const std::byte> bytes) noexcept {
        if (stop.stop_requested())
            return std::unexpected{core::Failure{core::FailureCode::Cancelled, operation}};
        if (bytes.size() > remaining_bytes)
            return std::unexpected{core::Failure{core::FailureCode::ResourceExceeded, operation}};
        remaining_bytes -= bytes.size();
        while (!bytes.empty()) {
            if (stop.stop_requested())
                return std::unexpected{core::Failure{core::FailureCode::Cancelled, operation}};
            const auto size = std::min(bytes.size(), hash_block_bytes);
            hash.update(bytes.data(), size);
            bytes = bytes.subspan(size);
        }
        return {};
    }

    core::Result<void> word(std::uint64_t value) noexcept {
        std::array<std::byte, 8> bytes{};
        for (auto& byte : bytes) {
            byte = static_cast<std::byte>(value & 0xffU);
            value >>= 8;
        }
        return write(bytes);
    }

    core::Result<void> frame(std::span<const std::byte> bytes) noexcept {
        if (auto size = word(bytes.size()); !size)
            return size;
        return write(bytes);
    }

    core::Result<void> ascii(std::string_view value) noexcept {
        return frame(std::as_bytes(std::span{value.data(), value.size()}));
    }
};

struct RecordBody {
    FingerprintFrame& frame;
    std::uint64_t remaining{};
    std::optional<core::Failure> failure;

    static core::Result<void> write(void* state, std::span<const std::byte> bytes) noexcept {
        auto& body = *static_cast<RecordBody*>(state);
        if (body.failure)
            return std::unexpected(*body.failure);
        if (bytes.size() > body.remaining) {
            body.failure.emplace(core::FailureCode::InvalidInput, body.frame.operation);
            return std::unexpected(*body.failure);
        }
        if (auto written = body.frame.write(bytes); !written) {
            body.failure.emplace(written.error());
            return written;
        }
        body.remaining -= bytes.size();
        return {};
    }
};

struct CaseField {
    std::string_view key;
    std::string_view value;
};

core::Result<void> insert_field(CaseField field, FingerprintFrame& frame) noexcept {
    if (auto result = frame.ascii(field.key); !result)
        return result;
    return frame.ascii(field.value);
}

core::Result<SourceDigest> frame_group(std::string_view name,
                                       const CheckpointFingerprintGroup& group, CaseField field,
                                       FingerprintFrame& frame) noexcept {
    if (auto result = frame.ascii(domain); !result)
        return std::unexpected(result.error());
    if (auto result = frame.ascii(name); !result)
        return std::unexpected(result.error());
    if (auto result = frame.word(group.encoding_version); !result)
        return std::unexpected(result.error());
    if (auto result =
            frame.word(group.records.size() + static_cast<std::uint64_t>(!field.key.empty()));
        !result)
        return std::unexpected(result.error());

    std::string_view previous;
    for (const auto& record : group.records) {
        if (frame.stop.stop_requested())
            return std::unexpected{core::Failure{core::FailureCode::Cancelled, frame.operation}};
        if (record.key.size() > frame.remaining_bytes)
            return std::unexpected{
                core::Failure{core::FailureCode::ResourceExceeded, frame.operation}};
        if (!field.key.empty() && field.key <= record.key) {
            if (auto result = insert_field(field, frame); !result)
                return std::unexpected(result.error());
            previous = field.key;
            field = {};
        }
        if (record.key <= previous || !std::ranges::all_of(record.key, [](char character) {
                return static_cast<unsigned char>(character) <= 0x7fU;
            }))
            return std::unexpected{core::Failure{core::FailureCode::InvalidInput, frame.operation}};
        if (auto result = frame.ascii(record.key); !result)
            return std::unexpected(result.error());
        if (record.emit == nullptr)
            return std::unexpected{core::Failure{core::FailureCode::InvalidInput, frame.operation}};
        if (auto result = frame.word(record.encoded_size); !result)
            return std::unexpected(result.error());
        if (record.encoded_size > frame.remaining_bytes)
            return std::unexpected{
                core::Failure{core::FailureCode::ResourceExceeded, frame.operation}};
        RecordBody body{frame, record.encoded_size, {}};
        CheckpointFingerprintSink sink{&body, RecordBody::write};
        if (auto result = record.emit(record, sink); !result)
            return std::unexpected(result.error());
        if (body.failure)
            return std::unexpected(*body.failure);
        if (body.remaining != 0)
            return std::unexpected{core::Failure{core::FailureCode::InvalidInput, frame.operation}};
        previous = record.key;
    }
    if (!field.key.empty()) {
        if (auto result = insert_field(field, frame); !result)
            return std::unexpected(result.error());
    }
    if (frame.stop.stop_requested())
        return std::unexpected{core::Failure{core::FailureCode::Cancelled, frame.operation}};
    return finish_source_digest(frame.hash);
}

core::Result<CheckpointFingerprints> frame_groups(
    std::string_view kind,
    std::span<const CheckpointFingerprintGroup, checkpoint_fingerprint_members.size()> groups,
    CheckpointFingerprintLimits limits, core::Operation operation,
    const std::stop_token& stop) noexcept {
    CheckpointFingerprints result{};
    for (std::size_t i = 0; i < groups.size(); ++i) {
        if (stop.stop_requested())
            return std::unexpected{core::Failure{core::FailureCode::Cancelled, operation}};
        const auto& group = groups[i];
        if (group.records.size() > limits.maximum_records)
            return std::unexpected{core::Failure{core::FailureCode::ResourceExceeded, operation}};
        limits.maximum_records -= group.records.size();
        const auto member = checkpoint_fingerprint_members[i];
        CaseField field;
        if (!kind.empty()) {
            if (member.name == "model")
                field = {"analysis.kind", kind};
            if (member.name == "version")
                field = {"container.schema", checkpoint_manifest_schema};
        }
        if (!field.key.empty()) {
            if (limits.maximum_records == 0)
                return std::unexpected{
                    core::Failure{core::FailureCode::ResourceExceeded, operation}};
            --limits.maximum_records;
        }
        FingerprintFrame frame{{}, limits.maximum_framed_bytes, operation, stop};
        auto digest = frame_group(member.name, group, field, frame);
        if (!digest)
            return std::unexpected(digest.error());
        result.*(member.digest) = *digest;
    }
    return result;
}

} // namespace

core::Result<CheckpointFingerprints> frame_checkpoint_fingerprints(
    std::span<const CheckpointFingerprintGroup, checkpoint_fingerprint_members.size()> groups,
    CheckpointFingerprintLimits limits, core::Operation operation,
    const std::stop_token& stop) noexcept {
    return frame_groups({}, groups, limits, operation, stop);
}

core::Result<CheckpointFingerprints> frame_case_checkpoint_fingerprints(
    const SiCase& prepared,
    std::span<const CheckpointFingerprintGroup, checkpoint_fingerprint_members.size()> groups,
    CheckpointFingerprintLimits limits, core::Operation operation,
    const std::stop_token& stop) noexcept {
    if (stop.stop_requested())
        return std::unexpected{core::Failure{core::FailureCode::Cancelled, operation}};
    const auto source = prepared.source_case();
    if (!source)
        return std::unexpected{core::Failure{core::FailureCode::StaleGeneration, operation}};
    const auto root = source->get().root();
    if (!root)
        return std::unexpected{core::Failure{core::FailureCode::StaleGeneration, operation}};
    const auto analysis = root->analysis.record();
    std::string_view kind;
    if (const auto* statics = std::get_if<schema::AnalysisStatic>(&analysis))
        kind = statics->kind.text();
    else if (const auto* transient = std::get_if<schema::AnalysisTransient>(&analysis))
        kind = transient->kind.text();
    else if (const auto* flutter = std::get_if<schema::AnalysisFlutter>(&analysis))
        kind = flutter->kind.text();
    if (kind.empty())
        return std::unexpected{core::Failure{core::FailureCode::InvalidInput, operation}};
    return frame_groups(kind, groups, limits, operation, stop);
}

} // namespace uvlas::io::detail
