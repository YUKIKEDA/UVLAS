#pragma once
#include "coupled/initial_history.hpp"
#include "coupled/recovery_j1.hpp"

#include <functional>
#include <variant>

namespace uvlas::coupled::j1 {
// The predecessor contains one stencil, never a recursive chain of archives.
using Predecessor =
    std::variant<std::span<const unsigned char>, std::reference_wrapper<const ParentHistory>>;
struct EndpointHistoryLimits {
    InitialHistoryLimits start;
    std::uint64_t bytes;
    structure::PgTraceLimits work;
};
struct MaterialReplay;
struct EndpointPolicy {
    InitialLimits initial;
    RecoveryLimits recovery;
    std::shared_ptr<const MaterialReplay> material{};
};
struct EndpointForcing {
    structure::PgChartInput external;
    aero::Position wind, origin;
};
struct ReplayedEndpoint {
    ParentHistory current;
    TransientAction action;
    RecoveredEndpoint recovered;
};
// Ordered byte lengths: leading policy/forcing and prior header, prior PG,
// prior wake, initial rates or prior digest, current PG, current wake, output.
// TwoWord offsets refer to the unsplit image, never to memory addresses.
struct EndpointLayout {
    std::array<std::uint64_t, 7> lengths{};
    std::vector<std::uint64_t> pairs;
    bool operator==(const EndpointLayout&) const = default;
};
[[nodiscard]] numeric::Result<EndpointLayout>
endpoint_layout(const ReplayedEndpoint&, EndpointForcing, const EndpointPolicy&,
                std::span<const unsigned char>, EndpointHistoryLimits,
                const std::stop_token& stop = {}) noexcept;
// The caller supplies the Case forcing at the requested instant. The block
// retains the forcing, original output rows and the two stencils needed
// to verify the output independently of any live solver owner.
[[nodiscard]] numeric::Result<structure::shell::PlateBytes>
save_endpoint(const TransientModel&, Predecessor, EndpointForcing, const TransientAction&,
              const EndpointPolicy&, EndpointHistoryLimits,
              const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<ReplayedEndpoint>
restore_endpoint(const TransientModel&, transfer::Key, aero::ReleaseEpoch, EndpointForcing,
                 std::span<const unsigned char>, const EndpointPolicy&, EndpointHistoryLimits,
                 const std::stop_token& stop = {},
                 const InitialForcing* expected_start = nullptr) noexcept;
} // namespace uvlas::coupled::j1
