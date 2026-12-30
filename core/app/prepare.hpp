#pragma once
#include "io/references.hpp"
namespace uvlas::app {
[[nodiscard]] numeric::Result<void> prepare(const std::filesystem::path&,
                                            const std::filesystem::path&,
                                            const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<void> prepare(const io::ReferenceInput&, const std::filesystem::path&,
                                            const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<std::string> run_static(const io::ReferenceInput&,
                                                      const std::filesystem::path&,
                                                      std::string_view, unsigned intervals,
                                                      const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<std::string> run_static(const std::filesystem::path&,
                                                      const std::filesystem::path&,
                                                      std::string_view, unsigned intervals,
                                                      const std::stop_token& = {}) noexcept;
} // namespace uvlas::app
