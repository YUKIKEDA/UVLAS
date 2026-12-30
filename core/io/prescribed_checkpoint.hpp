#pragma once
#include "io/j1_checkpoint.hpp"

namespace uvlas::io {
// The host selects a specific committed directory for standalone replay.
// Host paths must exist. Case paths are single components under the captured root.
struct PrescribedCheckpoint {
    const CheckedCase& source;
    CaseReplayLimits limits;
    std::optional<std::filesystem::path> resume;
    enum class Root { Host, Case };
    struct Save {
        std::filesystem::path parent;
        std::uint64_t every;
        Root root = Root::Host;
    };
    std::optional<Save> save;
    std::uint64_t forcing_bytes;
};
} // namespace uvlas::io
