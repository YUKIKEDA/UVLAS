#pragma once

#include <stop_token>

namespace uvlas::app {

/// Stop a read-only command before any stdout bytes are committed.
/// The CLI restores ordinary signal handling for a potentially blocked stream.
struct CliReadControl {
    std::stop_token stop{};
    bool (*finish_read)() = nullptr;

    [[nodiscard]] bool interrupted() const {
        return (finish_read && finish_read()) || stop.stop_requested();
    }
};

} // namespace uvlas::app
