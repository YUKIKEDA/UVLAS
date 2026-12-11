#pragma once

#include <cstdint>
#include <span>
#include <stop_token>
#include <uvlas/core/failure.hpp>
#include <uvlas/io/input_document.hpp>

namespace uvlas::io::detail {

/// Read initialized bytes from one held mapped image at an RVA.
struct CheckpointPeImage {
    std::uint64_t base;
    std::uint32_t size;
    const void* image;
    bool (*read)(const void*, std::uint32_t, std::span<std::byte>) noexcept;
};

/// Fingerprint the read-only initialized regions of a bounded x64 PE32+ image.
/// Support only AMD64 DIR64 base relocations and a declared import address table.
/// The selected role must be backed by initialized read-only executable bytes.
[[nodiscard]] core::Result<SourceDigest>
digest_checkpoint_pe_image(const CheckpointPeImage&, std::uint32_t provider_rva,
                           std::uint64_t& remaining_bytes, core::Operation,
                           const std::stop_token&) noexcept;

} // namespace uvlas::io::detail
