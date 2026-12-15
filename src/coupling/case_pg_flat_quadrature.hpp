#pragma once

#include "case_pg_lateral_traction.hpp"

#include <array>
#include <uvlas/io/si_case.hpp>

namespace uvlas::coupling::detail {

/// Exact normalized factors shared between the Duffy volume and lateral face rules.
/// The view borrows the Case quadrature owner and the spans borrow this view.
class CasePgFlatQuadratureView {
public:
    [[nodiscard]] structure::PgVolumeProductRule volume() const& noexcept;
    [[nodiscard]] structure::PgVolumeProductRule volume() const&& = delete;
    [[nodiscard]] CasePgLateralTractionRule lateral() const& noexcept;
    [[nodiscard]] CasePgLateralTractionRule lateral() const&& = delete;

    [[nodiscard]] unsigned surface_degree() const noexcept;
    [[nodiscard]] unsigned thickness_degree() const noexcept;

private:
    friend class CasePgFlatQuadrature;
    // V1's largest 1D rule has degree 38 and 39 nodes.
    static constexpr unsigned maximum_nodes = 39;
    struct Node {
        structure::ExactRational coordinate, weight;
    };
    struct Line {
        std::array<structure::PgLineQuadratureNode, maximum_nodes> nodes;
        unsigned count;
    };
    [[nodiscard]] static Line bind(std::span<const Node>) noexcept;
    CasePgFlatQuadratureView(std::span<const Node> radial, std::span<const Node> transverse,
                             std::span<const Node> depth) noexcept
        : radial_(bind(radial)), transverse_(bind(transverse)), depth_(bind(depth)) {}
    Line radial_, transverse_, depth_;
};

/// Own the V1 line rules for both FD-10 physical quadratures from a structural static or transient
/// Case. Preparation proves exact positive line factors before a solve can borrow them. The
/// geometric and material degree bounds, membership, physical error budgets and det F must still be
/// established by the flat shell action owner for each cell and layer.
class CasePgFlatQuadrature {
public:
    CasePgFlatQuadrature(CasePgFlatQuadrature&&) noexcept = default;
    CasePgFlatQuadrature& operator=(CasePgFlatQuadrature&&) noexcept = default;

    [[nodiscard]] static core::Result<CasePgFlatQuadrature>
    prepare(const io::SiCase&, const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

    [[nodiscard]] core::Result<CasePgFlatQuadratureView> primary() const& noexcept;
    [[nodiscard]] core::Result<CasePgFlatQuadratureView> primary() const&& = delete;
    [[nodiscard]] core::Result<CasePgFlatQuadratureView> independent() const& noexcept;
    [[nodiscard]] core::Result<CasePgFlatQuadratureView> independent() const&& = delete;

    [[nodiscard]] io::SchemaIdentity source() const noexcept {
        return source_;
    }
    [[nodiscard]] structure::PgReferenceCallInfo work() const noexcept {
        return work_;
    }

private:
    using Storage = core::PlannedBuffer<CasePgFlatQuadratureView::Node>;
    enum Slot : std::uint8_t {
        Thickness,
        IndependentThickness,
        Surface,
        HigherSurface,
        HighestSurface,
        RuleCount
    };
    CasePgFlatQuadrature(io::SchemaIdentity source, std::array<Storage, RuleCount>&& rules,
                         structure::PgReferenceCallInfo work) noexcept
        : source_(source), rules_(std::move(rules)), work_(work) {}

    [[nodiscard]] core::Result<CasePgFlatQuadratureView> rule(Slot radial, Slot transverse,
                                                              Slot depth) const noexcept;

    io::SchemaIdentity source_;
    std::array<Storage, RuleCount> rules_;
    structure::PgReferenceCallInfo work_;
};

} // namespace uvlas::coupling::detail
