#pragma once

#include "case_flow_clock.hpp"

#include <memory>
#include <uvlas/structure/pg_boundary_tangents.hpp>
#include <uvlas/structure/pg_material_tangents.hpp>

namespace uvlas::coupling::detail {

class CaseMaterialSurfaceModel;
struct CaseAeroSurfacePanels;
struct WakeMaterialSnapshot;
struct WakeMaterialPoint;
struct WakeTransportLimits;
class WakeMaterialTransition;

/// Physical face and its fixed structural collocation. Location uses the
/// actual PG coordinates without claiming a piecewise-affine material stencil.
struct PgAeroCollocation {
    aero::detail::FacetId facet{0};
    aero::detail::QueryId query{0};
    bool reverse_orientation = false;
};

class PgAeroMap {
public:
    PgAeroMap(PgAeroMap&&) noexcept = default;
    PgAeroMap& operator=(PgAeroMap&&) noexcept = default;
    PgAeroMap(const PgAeroMap&) = delete;
    PgAeroMap& operator=(const PgAeroMap&) = delete;

    /// Material points are ordered as canonical vertices followed by collocations.
    /// An aerodynamic alias always uses its owner's row.
    [[nodiscard]] static core::Result<PgAeroMap>
    prepare(const structure::PgPreparedPatch&, std::span<const aero::detail::PointId>,
            std::span<const PgAeroCollocation>, std::span<const structure::PgBoundaryPositionPoint>,
            const structure::PgPreparedReferenceProjection&, double maximum_tangent_error,
            const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

    /// The role order is the same. Material points may be within a layer.
    /// Directions apply only to collocations and are exact in (s,t,zeta).
    [[nodiscard]] static core::Result<PgAeroMap>
    prepare_material(const structure::PgPreparedPatch&, std::span<const aero::detail::PointId>,
                     std::span<const PgAeroCollocation>,
                     std::span<const structure::PgReferencePoint>,
                     std::span<const structure::PgMaterialDirections>,
                     const structure::PgPreparedReferenceProjection&, double maximum_tangent_error,
                     const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

    [[nodiscard]] structure::PgPreparedPatchIdentity source() const noexcept;

private:
    friend struct PgAeroBuilder;
    friend struct PgAeroTrialData;
    friend class CaseMaterialSurfaceModel;
    struct CaseSurface {
        io::SchemaIdentity source;
        std::uint64_t surface;
        aero::detail::PreparedTopologyOwner topology;
    };
    void bind_case_surface(io::SchemaIdentity, std::uint64_t,
                           const aero::detail::PreparedTopologyOwner&) noexcept;
    struct Data;
    explicit PgAeroMap(std::shared_ptr<const Data>) noexcept;
    template <class Position, class Tangents>
    [[nodiscard]] static core::Result<PgAeroMap>
    prepare_impl(std::span<const aero::detail::PointId>, std::span<const PgAeroCollocation>,
                 std::size_t material_count, const structure::PgReferenceLimits&,
                 core::ResourcePlan&, const Position&, const Tangents&) noexcept;
    std::shared_ptr<const Data> data_;
    std::optional<CaseSurface> case_surface_;
};

struct PgAeroState {
    structure::PgPreparedPatchIdentity patch;
    aero::detail::GeometryContext context;
    structure::PgCartesianWords position, velocity;
    aero::detail::P1ActionStamp stamp;
};

struct PgAeroLimits {
    /// Separate dimensional projection limits, for metres and metres per second.
    structure::PgVolumePositionLimits position, velocity, tangents;
    aero::detail::GeometryLimits geometry;
    aero::detail::GlobalLimits contact;
    std::uint64_t maximum_steps{};
    double maximum_midpoint_velocity_error{};
    double maximum_reference_geometry_error{}; ///< Euclidean displacement, in metres.
};

struct PgAeroChart {
    const aero::detail::GlobalTopology& topology;
    const aero::detail::GeometryInput& geometry;
    std::span<const aero::detail::EdgeId> load_edges; ///< Ascending canonical non-TE edges.
};

/// One prescribed surface in the same geometry as the prepared PG chart.
struct PgPrescribedAeroStage {
    std::uint64_t surface{};
    const PrescribedAeroAttachment& prepared;
    const PrescribedAeroAttachment& current;
    std::span<const aero::detail::PointId> moving_points;
    std::span<const PrescribedAeroRow> rows;
    const PrescribedAeroProjection& projection;
    PrescribedAeroSamplingLimits limits;
};

/// Material points belong to the current mixed chart. The trial checks
/// releases and retained points against the parent at the preceding Case node.
struct CaseMixedAeroWake {
    const WakeMaterialSnapshot& parent;
    std::span<const WakeMaterialPoint> points;
    aero::detail::ReleaseEpoch epoch;
    const WakeTransportLimits& limits;
};

struct CaseMixedAeroAssembly {
    const PgAeroChart& chart;
    std::span<const CaseAeroSurfacePanels> surfaces;
    const case_clock_detail::Grid& clock;
    const case_clock_detail::Grid& current_clock;
    CaseFlowClockQuery address;
    const CaseFlowClockLimits& clock_limits;
    const CaseMixedAeroWake* wake{};
};

struct PgAeroVertexDirection {
    PgAeroVertexDirection(aero::detail::PointId id, const NonpenetrationVector& delta) noexcept
        : point(id), displacement(delta) {}
    aero::detail::PointId point;
    NonpenetrationVector displacement;
};

/// PG vertices only. Prescribed motion and wake positions are held fixed.
/// Vertex IDs and edge IDs are ascending. Rows follow trial collocations.
struct PgAeroMotion {
    core::PlannedBuffer<std::optional<PgAeroVertexDirection>> vertices;
    core::PlannedBuffer<std::optional<CirculationCollocationDirection>> rows;
    core::PlannedBuffer<std::optional<EdgeMidpointVelocity>> midpoints;
    std::uint64_t used_steps{};
};

struct PgWakeIncrement {
    aero::detail::MaterialReleaseKey release;
    aero::detail::PointId point;
    NonpenetrationVector displacement;
    PgWakeIncrement(aero::detail::MaterialReleaseKey key, aero::detail::PointId id,
                    const NonpenetrationVector& delta) noexcept
        : release(key), point(id), displacement(delta) {}
};

struct PgWakeDirectionData;

/// Own one ordered perturbation of the trial's PG field and free particles.
/// History, prescribed motion, known-flow inputs and core radius stay fixed.
class PgWakeDirection {
public:
    PgWakeDirection(PgWakeDirection&&) noexcept;
    PgWakeDirection& operator=(PgWakeDirection&&) noexcept;
    PgWakeDirection(const PgWakeDirection&) = delete;
    PgWakeDirection& operator=(const PgWakeDirection&) = delete;
    ~PgWakeDirection();
    [[nodiscard]] core::Result<DiscreteFreeWakeDirection> wake() const& noexcept;
    [[nodiscard]] core::Result<DiscreteFreeWakeDirection> wake() const&& = delete;
    /// For a circulation solve with implicit BDF2 rates.
    [[nodiscard]] core::Result<DiscreteImplicitVectorLoadDirection>
        loads(core::NumericalGeneration) const& noexcept;
    [[nodiscard]] core::Result<DiscreteImplicitVectorLoadDirection>
        loads(core::NumericalGeneration) const&& = delete;

private:
    friend class PgAeroTrial;
    explicit PgWakeDirection(core::PlannedBuffer<PgWakeDirectionData>&&) noexcept;
    core::PlannedBuffer<PgWakeDirectionData> data_;
};

struct PgAeroTrialData;

class PgAeroTrial {
public:
    PgAeroTrial(PgAeroTrial&&) noexcept;
    PgAeroTrial& operator=(PgAeroTrial&&) noexcept;
    PgAeroTrial(const PgAeroTrial&) = delete;
    PgAeroTrial& operator=(const PgAeroTrial&) = delete;
    ~PgAeroTrial();

    [[nodiscard]] core::Result<std::reference_wrapper<const aero::detail::GlobalContactState>>
    contact() const& noexcept;
    [[nodiscard]] core::Result<std::reference_wrapper<const aero::detail::GlobalContactState>>
    contact() const&& = delete;
    [[nodiscard]] std::size_t collocation_count() const noexcept;
    [[nodiscard]] core::Result<DiscreteCollocation> collocation(std::size_t) const& noexcept;
    [[nodiscard]] core::Result<DiscreteCollocation> collocation(std::size_t) const&& = delete;
    [[nodiscard]] std::size_t midpoint_count() const noexcept;
    [[nodiscard]] core::Result<EdgeMidpointVelocity> midpoint(std::size_t) const noexcept;
    /// The exact time, input stamp and requested side of the mixed trial.
    [[nodiscard]] core::Result<CaseUniformFlowQuery> known_flow_time() const& noexcept;
    [[nodiscard]] core::Result<CaseUniformFlowQuery> known_flow_time() const&& = delete;
    [[nodiscard]] std::optional<CaseFlowClockQuery> clock_address() const noexcept;
    /// Correspondence owned by a mixed wake trial, absent on a bound-only trial.
    [[nodiscard]] core::Result<std::reference_wrapper<const WakeMaterialTransition>>
    wake_material() const& noexcept;
    [[nodiscard]] core::Result<std::reference_wrapper<const WakeMaterialTransition>>
    wake_material() const&& = delete;

    /// Apply the frozen PG map to a coefficient variation at the named trial.
    /// Includes all prescribed rows and edges as zero directions.
    [[nodiscard]] core::Result<PgAeroMotion>
    structural_direction(const PgAeroState&, const PgAeroLimits&, core::Workspace&,
                         core::ResourcePlan&, const std::stop_token& = {}) const noexcept;

    /// Supply one increment per material row, in the same release order.
    [[nodiscard]] core::Result<PgWakeDirection>
    coupled_direction(const PgAeroState&, std::span<const PgWakeIncrement>, const PgAeroLimits&,
                      core::Workspace&, core::ResourcePlan&,
                      const std::stop_token& = {}) const noexcept;

    /// Scatter canonical assembled point forces for a single-owner trial.
    /// A mixed trial routes its original contributions through CaseMaterialSurfaceModel.
    /// Project the exact force enclosures without dropping either words or radii.
    [[nodiscard]] core::Result<core::PlannedBuffer<std::optional<DiscreteLoadVector>>>
    pullback_nodal_forces(const DiscreteCirculationLoads&, core::Precision,
                          double maximum_absolute_error, std::uint64_t maximum_steps,
                          core::ResourcePlan&, const std::stop_token& = {}) const noexcept;

private:
    friend struct PgAeroBuilder;
    explicit PgAeroTrial(core::PlannedBuffer<PgAeroTrialData>&&) noexcept;
    core::PlannedBuffer<PgAeroTrialData> data_;
};

[[nodiscard]] core::Result<PgAeroTrial>
evaluate_pg_aero_trial(const PgAeroMap&, const PgAeroState&, const PgAeroChart&,
                       const PgAeroLimits&, core::Workspace&, aero::detail::GeometryWorkspace&,
                       aero::detail::GlobalWorkspace&, core::ResourcePlan&,
                       const std::stop_token& = {}) noexcept;

/// Stage all positions before checking the shared geometry, then resolve all
/// nonpenetration rows and load edges on that same checked snapshot.
[[nodiscard]] core::Result<PgAeroTrial>
evaluate_mixed_pg_aero_trial(const io::SiCase&, const PgAeroMap&, const PgAeroState&,
                             const PgAeroChart&, std::span<const PgPrescribedAeroStage>,
                             CaseMotionTimeQuery, aero::detail::pchip::CurveWorkspace&,
                             const PgAeroLimits&, core::Workspace&,
                             aero::detail::GeometryWorkspace&, aero::detail::GlobalWorkspace&,
                             core::ResourcePlan&, const std::stop_token& = {}) noexcept;

/// Bind material rows, Case face ownership and a qualified common clock before
/// publishing the same trial interface used by the circulation and load solve.
[[nodiscard]] core::Result<PgAeroTrial> evaluate_case_mixed_pg_aero_trial(
    const io::SiCase&, const PgAeroMap&, const PgAeroState&, const CaseMixedAeroAssembly&,
    std::span<const PgPrescribedAeroStage>, aero::detail::pchip::CurveWorkspace&,
    const PgAeroLimits&, core::Workspace&, aero::detail::GeometryWorkspace&,
    aero::detail::GlobalWorkspace&, core::ResourcePlan&, const std::stop_token& = {}) noexcept;

} // namespace uvlas::coupling::detail
