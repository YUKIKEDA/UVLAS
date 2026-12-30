#pragma once
#include "io/references.hpp"
#include "io/static_execution.hpp"
namespace uvlas::app {
struct Publication {
    const io::StaticObservations& observations;
    const numeric::ExecutionRecord& execution;
    const io::StaticObservations* comparison;
};
[[nodiscard]] numeric::Result<std::string> static_destination(const io::ReferenceInput&) noexcept;
[[nodiscard]] numeric::Result<std::string> publish_static(const io::ReferenceInput&,
                                                          const std::string&, const io::Rational*,
                                                          unsigned, const io::StaticNumerics*,
                                                          const numeric::Result<Publication>&,
                                                          const std::stop_token&) noexcept;
} // namespace uvlas::app
