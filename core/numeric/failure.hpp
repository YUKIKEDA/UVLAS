#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <expected>
#include <optional>

namespace uvlas::numeric {
using Index = std::int64_t;

enum class Code : std::uint8_t {
    InvalidInput,
    Unsupported,
    GeometryInvalid,
    RankUnresolved,
    ChartSingular,
    Nonfinite,
    FactorizationFailed,
    LinearUnconverged,
    NonlinearUnconverged,
    EigenCoverageUnresolved,
    PrecisionUnsupported,
    PrecisionUnresolved,
    ResourceExceeded,
    Cancelled,
    StaleGeneration,
    CheckpointCorrupt,
    CheckpointIncompatible
};
struct Generation {
    std::uint64_t value;
};
struct ModelId {
    std::uint64_t value;
};
struct ParentId {
    std::uint64_t value;
};
struct TrialId {
    std::uint64_t value;
};
struct AcceptedId {
    std::uint64_t value;
};
struct PhysicalId {
    std::uint64_t value;
};
enum class ResourceKind : std::uint8_t { Bytes, Iterations, Actions, Nanoseconds, Bits };
struct Resource {
    ResourceKind kind;
    std::uint64_t required, observed;
};

// N4-08. Diagnostics must also survive allocation failure and unwinding.
struct Failure {
    Code code;
    std::array<char, 64> operation{};
    std::optional<ModelId> model;
    std::optional<ParentId> parent;
    std::optional<TrialId> trial;
    std::optional<Generation> generation;
    std::optional<AcceptedId> accepted;
    std::optional<PhysicalId> id;
    std::optional<Index> component;
    std::optional<Resource> resource;

    template <std::size_t N>
    constexpr Failure(Code reason, const char (&name)[N]) noexcept : code(reason) {
        static_assert(N <= 64);
        std::copy_n(name, N - 1, operation.begin());
    }
};

template <class T>
using Result = std::expected<T, Failure>;
} // namespace uvlas::numeric
