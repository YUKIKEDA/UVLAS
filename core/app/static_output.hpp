#pragma once
#include "io/references.hpp"
#include "io/static_execution.hpp"
namespace uvlas::app {
// Subsequent accepted samples use the original Case's time origin and
// segment 0. The initial sample is held in Publication::observations.
struct TimedSample {
    std::uint64_t accepted;
    io::StaticObservations values;
};
struct Publication {
    const io::StaticObservations& observations;
    const numeric::ExecutionRecord& execution;
    const io::StaticObservations* comparison;
    std::span<const TimedSample> subsequent{};
    std::uint64_t first_accepted{};
};
[[nodiscard]] numeric::Result<std::string> static_destination(const io::ReferenceInput&,
                                                              bool transient = false) noexcept;
[[nodiscard]] numeric::Result<std::string> publish_static(const io::ReferenceInput&,
                                                          const std::string&, const io::Rational*,
                                                          unsigned, const io::StaticNumerics*,
                                                          const numeric::Result<Publication>&,
                                                          const std::stop_token&) noexcept;
} // namespace uvlas::app
