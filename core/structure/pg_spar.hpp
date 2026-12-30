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
    // Continuous reference map for a candidate contact strip. local_span
    // is in [0,1]; width is signed in metres along the beam's width axis.
    // Does not choose a bond region or enforce a finite set of samples.
    [[nodiscard]] numeric::Result<SparTrace> trace(unsigned row, const Scalar& local_span,
                                                   const Scalar& width) const noexcept;

private:
    PgSparMesh() = default;
    WingSkin skin_{};
    WingSpar spar_{};
    unsigned columns_{};
    std::vector<SparSegment> segments_;
};
} // namespace uvlas::structure::shell
