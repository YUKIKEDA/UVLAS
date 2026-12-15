#pragma once

#include "case_material_original_layout.hpp"
#include "case_pg_support_motion.hpp"

namespace uvlas::coupling::detail {

/// Physical panel IDs issued by the discrete geometry assembler, in Case
/// chord-major order. Every Case surface contributes one row to the table.
struct CaseAeroSurfacePanels {
    std::uint64_t surface{};
    std::span<const aero::detail::PhysicalFaceId> physical_panels;
};

struct CaseMaterialSurfaceModelLimits {
    CaseMaterialChartLimits material;
    structure::PgReferenceLimits alias;
    std::uint64_t maximum_surfaces{}, maximum_bound_panels{}, maximum_alias_checks{};
    std::uint64_t maximum_assembly_steps{};
};

struct CaseMaterialSurfaceCorner {
    CaseMaterialSurfaceCorner(CaseMaterialChartIdentity identity,
                              CaseMaterialOriginalCorner corner) noexcept
        : surface(identity), original(corner) {}
    CaseMaterialChartIdentity surface;
    CaseMaterialOriginalCorner original;
};

struct CaseStructuralAeroLoadRoute {
    CaseMaterialSurfaceCorner corner;
    structure::PgPreparedPatchIdentity patch;
};

struct CaseFixedAeroLoadRoute {
    std::uint64_t surface{};
};

struct CasePrescribedAeroLoadRoute {
    std::uint64_t surface{};
};

using CaseAeroLoadRoute =
    std::variant<CaseStructuralAeroLoadRoute, CaseFixedAeroLoadRoute, CasePrescribedAeroLoadRoute>;

/// Owns all surfaces' original load routes for one checked contact.
/// Registered canonical vertices are qualified across each incident material site
/// before the model is published.
class CaseMaterialSurfaceModel {
public:
    CaseMaterialSurfaceModel(CaseMaterialSurfaceModel&&) noexcept;
    CaseMaterialSurfaceModel& operator=(CaseMaterialSurfaceModel&&) noexcept;
    CaseMaterialSurfaceModel(const CaseMaterialSurfaceModel&) = delete;
    CaseMaterialSurfaceModel& operator=(const CaseMaterialSurfaceModel&) = delete;
    ~CaseMaterialSurfaceModel();

    [[nodiscard]] static core::Result<CaseMaterialSurfaceModel>
    prepare(const io::SiCase&, std::span<const CaseAeroSurfacePanels>,
            const aero::detail::GlobalContactState&, const CaseStructuralSupport&,
            std::span<const structure::PgConstraintPatchBinding>,
            const CaseMaterialSurfaceModelLimits&, core::Workspace&, core::ResourcePlan&) noexcept;

    [[nodiscard]] std::size_t surface_count() const noexcept;

    [[nodiscard]] core::Result<CaseMaterialSurfaceCorner>
    corner(aero::detail::FacetId, std::uint8_t local_vertex) const noexcept;

    /// Derive one structural surface's PG vertices and collocations from its
    /// qualified Case, original quadrilaterals and conditioned patch.
    [[nodiscard]] core::Result<PgAeroMap>
    prepare_pg_map(std::uint64_t surface, const structure::PgPreparedPatch&,
                   const structure::PgPreparedReferenceProjection&,
                   double maximum_tangent_row_error, const structure::PgReferenceLimits&,
                   core::ResourcePlan&) const noexcept;

    /// Classify an actual original contribution from this contact as structural,
    /// fixed or prescribed. The aerodynamic contribution remains in the load result.
    [[nodiscard]] core::Result<CaseAeroLoadRoute>
    load_route(const DiscreteCirculationLoads&, std::size_t original_index) const noexcept;

    [[nodiscard]] core::Result<CaseAeroLoadRoute>
    load_route(const DiscreteKnownLoads&, std::size_t original_index) const noexcept;

    [[nodiscard]] core::Result<CaseMaterialOriginalEnclosedForce>
    pullback(const DiscreteCirculationLoads&, std::size_t, const structure::PgPreparedPatch&,
             const structure::PgPreparedReferenceProjection&, const structure::PgReferenceLimits&,
             const structure::PgVolumePositionLimits&, core::ResourcePlan&) const noexcept;

    [[nodiscard]] core::Result<CaseMaterialOriginalEnclosedForce>
    pullback(const DiscreteKnownLoads&, std::size_t, const structure::PgPreparedPatch&,
             const structure::PgPreparedReferenceProjection&, const structure::PgReferenceLimits&,
             const structure::PgVolumePositionLimits&, core::ResourcePlan&) const noexcept;
    /// Transpose the fixed material row against the original force variation.
    [[nodiscard]] core::Result<CaseMaterialOriginalEnclosedForce> pullback_direction(
        const DiscreteKnownLoads&, std::size_t, const structure::PgPreparedPatch&,
        const structure::PgPreparedReferenceProjection&, const structure::PgReferenceLimits&,
        const structure::PgVolumePositionLimits&, core::ResourcePlan&) const noexcept;

private:
    struct Surface;
    struct Route;
    struct OriginalLoad;
    [[nodiscard]] static core::Result<OriginalLoad> original(const DiscreteCirculationLoads&,
                                                             std::size_t) noexcept;
    [[nodiscard]] core::Result<OriginalLoad> original(const DiscreteKnownLoads&, std::size_t,
                                                      bool tangent = false) const noexcept;
    [[nodiscard]] core::Result<const Route*> check_original(const OriginalLoad&) const noexcept;
    [[nodiscard]] core::Result<CaseAeroLoadRoute> classify(const OriginalLoad&) const noexcept;
    [[nodiscard]] core::Result<CaseMaterialOriginalEnclosedForce>
    pullback_original(const OriginalLoad&, const structure::PgPreparedPatch&,
                      const structure::PgPreparedReferenceProjection&,
                      const structure::PgReferenceLimits&, const structure::PgVolumePositionLimits&,
                      core::ResourcePlan&) const noexcept;
    CaseMaterialSurfaceModel(core::PlannedBuffer<Surface>, core::PlannedBuffer<Route>,
                             aero::detail::PreparedTopologyOwner, aero::detail::GeometryContext,
                             std::array<std::byte, 32>, io::SchemaIdentity) noexcept;
    [[nodiscard]] const Route* find(aero::detail::FacetId, std::uint8_t) const noexcept;
    core::PlannedBuffer<Surface> surfaces_;
    core::PlannedBuffer<Route> routes_;
    aero::detail::PreparedTopologyOwner topology_;
    aero::detail::GeometryContext context_;
    std::array<std::byte, 32> geometry_;
    io::SchemaIdentity case_;
};

} // namespace uvlas::coupling::detail
