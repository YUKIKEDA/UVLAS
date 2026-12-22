#pragma once
#include "numeric/failure.hpp"

#include <pybind11/pytypes.h>

#include <string>

namespace uvlas::app {
// Called with the GIL held. The returned source has no Python dependencies.
[[nodiscard]] numeric::Result<std::string> snapshot_dictionary(pybind11::handle) noexcept;
[[nodiscard]] numeric::Result<std::string> snapshot_wake_step(pybind11::handle) noexcept;
} // namespace uvlas::app
