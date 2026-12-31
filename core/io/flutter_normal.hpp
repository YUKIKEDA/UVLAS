#pragma once
#include "coupled/history_vector.hpp"
#include "io/static_numerics.hpp"

namespace uvlas::io {
// Necessary physical ceiling for a nonzero right mode. Does not certify
// the growth uncertainty, an observation budget or spectral coverage.
[[nodiscard]] numeric::Result<void> check_modal_normals(const StaticNumerics&, numeric::Multiplier,
                                                        std::size_t faces,
                                                        std::span<const coupled::j1::ModalNormal>,
                                                        structure::PgTraceLimits,
                                                        const std::stop_token& = {}) noexcept;
} // namespace uvlas::io
