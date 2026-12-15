#pragma once

#include <array>
#include <span>
#include <stop_token>
#include <string_view>
#include <uvlas/core/failure.hpp>
#include <uvlas/io/input_document.hpp>

namespace uvlas::io {
class SiCase;
}

namespace uvlas::io::detail {

struct CheckpointFingerprints {
    SourceDigest model;
    SourceDigest basis;
    SourceDigest material;
    SourceDigest constraint;
    SourceDigest algorithm;
    SourceDigest precision;
    SourceDigest version;
    bool operator==(const CheckpointFingerprints&) const = default;
};

struct CheckpointFingerprintMember {
    std::string_view name;
    SourceDigest CheckpointFingerprints::* digest;
};
inline constexpr std::array checkpoint_fingerprint_members{
    CheckpointFingerprintMember{"model", &CheckpointFingerprints::model},
    CheckpointFingerprintMember{"basis", &CheckpointFingerprints::basis},
    CheckpointFingerprintMember{"material", &CheckpointFingerprints::material},
    CheckpointFingerprintMember{"constraint", &CheckpointFingerprints::constraint},
    CheckpointFingerprintMember{"algorithm", &CheckpointFingerprints::algorithm},
    CheckpointFingerprintMember{"precision", &CheckpointFingerprints::precision},
    CheckpointFingerprintMember{"version", &CheckpointFingerprints::version},
};

class CheckpointFingerprintSink {
public:
    using Write = core::Result<void> (*)(void*, std::span<const std::byte>) noexcept;

    CheckpointFingerprintSink(void* state, Write writer) noexcept : state_(state), write_(writer) {}
    CheckpointFingerprintSink(const CheckpointFingerprintSink&) = delete;
    CheckpointFingerprintSink& operator=(const CheckpointFingerprintSink&) = delete;

    [[nodiscard]] core::Result<void> write(std::span<const std::byte> bytes) noexcept {
        return write_(state_, bytes);
    }

private:
    void* state_;
    Write write_;
};

struct CheckpointFingerprintRecord {
    using Emit = core::Result<void> (*)(const CheckpointFingerprintRecord&,
                                        CheckpointFingerprintSink&) noexcept;
    std::string_view key;
    std::uint64_t encoded_size{};
    const void* source{};
    Emit emit{};
};

struct CheckpointFingerprintGroup {
    std::uint64_t encoding_version;
    std::span<const CheckpointFingerprintRecord> records;
};

struct CheckpointFingerprintLimits {
    std::uint64_t maximum_records;
    std::uint64_t maximum_framed_bytes;
};

/// Frame the bytes emitted by prepared model codecs in checkpoint_fingerprint_members order.
/// Each codec supplies its fixed ASCII-key order, sized values and a synchronous emitter from the
/// owning prepared data. A value may be emitted in bounded chunks without an encoded copy.
[[nodiscard]] core::Result<CheckpointFingerprints> frame_checkpoint_fingerprints(
    std::span<const CheckpointFingerprintGroup, checkpoint_fingerprint_members.size()>,
    CheckpointFingerprintLimits, core::Operation, const std::stop_token&) noexcept;

/// Incorporate fields owned by the SI Case and container alongside the other prepared codecs.
/// Version 1 fields (ASCII key, ASCII value with no terminator):
///   model    analysis.kind     checked Analysis discriminator: static, transient or flutter
///   version  container.schema  the exact manifest schema consumed by the reader and writer
/// Both are scalar tags without units. Keys are reserved and merged in ASCII order.
[[nodiscard]] core::Result<CheckpointFingerprints> frame_case_checkpoint_fingerprints(
    const SiCase&,
    std::span<const CheckpointFingerprintGroup, checkpoint_fingerprint_members.size()>,
    CheckpointFingerprintLimits, core::Operation, const std::stop_token&) noexcept;

} // namespace uvlas::io::detail
