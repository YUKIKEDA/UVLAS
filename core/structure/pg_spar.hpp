#pragma once
#include "structure/beam.hpp"
#include "structure/pg_wing_mass.hpp"

namespace uvlas::structure::shell {
struct SparReference {
    beam::Nodes nodes;
    Scalar length;
};
struct SparSegment {
    beam::Nodes nodes;
    Scalar length;
    beam::Element element;
};
struct SparTrace {
    // One chart address of a point on the lower skin, at zeta=-1.
    unsigned row, column;
    Scalar s, t;
    Vec position;
    Scalar area; // surface measure per unit local span and metre of width
    // Beam material coordinate and the full body offset R^T*(S-p).
    Scalar coordinate;
    Vec eta;
};
struct SparBand {
    unsigned column;
    Scalar lower, upper;
};
struct BondKinematics {
    Vec position, velocity, acceleration;
};
struct SparBond {
    SparTrace reference;
    Vec local_gap; // reference skin minus top face in the section frame
    beam::PointResponse top, attached;
    [[nodiscard]] numeric::Result<BondKinematics>
    residual(const BondKinematics& skin, const beam::Increment& beam_acceleration) const noexcept;
    // For a physical force on the skin. The beam receives the opposite
    // force through the full arm, including the offset from the top face.
    [[nodiscard]] numeric::Result<beam::Increment> reaction(const Vec& force) const noexcept;
};
class PgSparMesh {
public:
    // One beam element per material span row. The supplied section must
    // match the centred rectangle and is calibrated per metre of arc.
    static numeric::Result<PgSparMesh>
    make(const WingSkin&, WingGrid, const WingSpar&, const Scalar& density, const beam::Section&,
         const std::stop_token& stop = {}, std::span<const SparReference> references = {}) noexcept;
    [[nodiscard]] std::span<const SparSegment> segments() const& noexcept {
        return segments_;
    }
    std::span<const SparSegment> segments() const&& = delete;
    // Continuous reference map for a contact strip. local_span
    // is in [0,1]; width is signed in metres along the beam's width axis.
    [[nodiscard]] numeric::Result<SparTrace> trace(unsigned row, const Scalar& local_span,
                                                   const Scalar& width) const noexcept;

    // Partition the whole top face by the skin charts at this station.
    [[nodiscard]] numeric::Result<std::vector<SparBand>>
    bands(unsigned row, const Scalar& local_span) const noexcept;
    [[nodiscard]] numeric::Result<SparBond> bond(unsigned row, const Scalar& local_span,
                                                 const Scalar& width, const beam::Nodes& nodes,
                                                 const beam::Increment& velocity) const noexcept;

private:
    PgSparMesh() = default;
    WingSkin skin_{};
    WingSpar spar_{};
    unsigned columns_{};
    std::vector<SparSegment> segments_;
};
} // namespace uvlas::structure::shell
