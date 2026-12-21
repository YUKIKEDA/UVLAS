#pragma once
#include "numeric/failure.hpp"

#include <string>
namespace uvlas::app {
struct BuildInfo {
    std::string json;
    bool comparable;
};
[[nodiscard]] numeric::Result<BuildInfo> build_info() noexcept;
} // namespace uvlas::app
