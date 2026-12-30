#pragma once
#include "io/checked_case.hpp"
namespace uvlas::app {
[[nodiscard]] numeric::Result<void> prepare(const std::filesystem::path&,
                                            const std::filesystem::path&,
                                            const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<void> prepare(const io::CheckedCase&, const std::filesystem::path&,
                                            const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<std::string> run_static(const io::CheckedCase&,
                                                      const std::filesystem::path&,
                                                      std::optional<std::string_view>,
                                                      const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<std::string> run_static(const std::filesystem::path&,
                                                      const std::filesystem::path&,
                                                      std::optional<std::string_view>,
                                                      const std::stop_token& = {}) noexcept;
} // namespace uvlas::app
