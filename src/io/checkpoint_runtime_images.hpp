#pragma once

#include "checkpoint_chunk.hpp"

#include <string_view>

namespace uvlas::io::detail {

struct LoadedCheckpointDirectory;

struct CheckpointRuntimeImageLimits {
    std::uint64_t maximum_loaded_objects;
    /// On Windows this also bounds bytes read for checked PE headers and relocations.
    std::uint64_t maximum_hashed_bytes;
};

/// A runtime provenance subrecord for x64 glibc ELF and x64 MSVC PE. Its roles
/// are UVLAS code, the C runtime, fma, the C++ runtime and exception support.
/// Statically linked providers can share the same image.
inline constexpr std::string_view checkpoint_runtime_images_name = "environment-runtime-images";
inline constexpr core::Index checkpoint_runtime_images_words = 1 + 5 * 5;

/// Version 1 is a rank-one u64 chunk. Word 0 is version 1. The five role digests,
/// in the order above, each occupy five u64 words: the SHA-256 bytes in
/// standard digest order, then the provider symbol's image-relative address.
/// A digest frames the loaded image's readable, nonwritable PT_LOAD file ranges
/// by ELF virtual address, flags and byte size.
/// Mutable state, load addresses, filesystem paths and unrelated loaded images
/// are excluded. No dynamic text relocations are accepted.
/// Version 2 uses the same shape for PE, with read-only initialized ranges and
/// normalized x64 base relocations. The loader's import address slots are omitted.
[[nodiscard]] core::Result<CheckpointChunk>
encode_checkpoint_runtime_images(CheckpointRuntimeImageLimits, CheckpointChunkLimits,
                                 core::ResourcePlan&, const std::stop_token&) noexcept;

/// After authenticating the container, independently capture the live runtime
/// images and compare them. An unsupported loader/layout cannot supply this
/// part of the environment. The other provenance and execution conditions
/// required for bitwise restart are checked separately.
[[nodiscard]] core::Result<void> verify_checkpoint_runtime_images(const LoadedCheckpointDirectory&,
                                                                  CheckpointRuntimeImageLimits,
                                                                  core::ResourcePlan&,
                                                                  const std::stop_token&) noexcept;

} // namespace uvlas::io::detail
