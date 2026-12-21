#pragma once
#include "aero/topology.hpp"

namespace uvlas::aero {
using DofId = Id<struct DofTag>;
using UnitId = Id<struct UnitTag>;
using BasisId = Id<struct BasisTag>;
struct Dof {
    DofId id;
    UnitId unit;
    BasisId basis;
    std::uint64_t version;
    numeric::WordPair velocity;
};
struct Derivative {
    DofId column;
    numeric::WordPair coefficient;
};
// sign * sum(limbs[i] * 2^(32*(first+i)-4296)), m/s.
struct Velocity {
    int sign;
    std::uint16_t first;
    std::span<const std::uint32_t> limbs;
};
struct Motion {
    std::span<const Dof> dofs;
    std::span<const numeric::Index> offsets; // point-major xyz, in topology input order
    std::span<const Derivative> jacobian;
    std::span<const Position> explicit_rate;
    std::span<const Velocity> assertions{}; // optional, all rows in the same order
};

// Certifies full row equality at this snapshot, not the material map provider.
class Kinematics final {
public:
    using Owner = std::shared_ptr<const Kinematics>;
    static numeric::Result<Owner> check(Topology::Owner topology, Motion input,
                                        std::stop_token stop = {}) noexcept;
    Kinematics(const Kinematics&) = delete;
    Kinematics& operator=(const Kinematics&) = delete;
    const Topology& topology() const& noexcept {
        return *topology_;
    }
    Motion motion() const& noexcept;
    numeric::Result<Velocity> velocity(numeric::Index row) const& noexcept;

private:
    struct Packed {
        int sign;
        std::uint16_t first, count;
        std::size_t offset;
    };
    Kinematics() = default;
    Topology::Owner topology_;
    std::vector<Dof> dofs_;
    std::vector<numeric::Index> offsets_;
    std::vector<Derivative> jacobian_;
    std::vector<Position> explicit_rate_;
    std::vector<Packed> rows_;
    std::vector<std::uint32_t> limbs_;
    std::vector<Velocity> assertions_;
};
} // namespace uvlas::aero
