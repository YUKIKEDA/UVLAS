#pragma once
#include "io/j1_checkpoint.hpp"

namespace uvlas::io {
// The host selects a specific committed directory for standalone replay.
// Save paths here are host-selected and must already exist.
struct PrescribedCheckpoint {
    const CheckedCase& source;
    CaseReplayLimits limits;
    std::optional<std::filesystem::path> resume;
    struct Save {
        std::filesystem::path parent;
        std::uint64_t every;
    };
    std::optional<Save> save;
    std::uint64_t forcing_bytes;
};
} // namespace uvlas::io
