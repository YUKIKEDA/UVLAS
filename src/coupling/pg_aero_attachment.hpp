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

/// Opt in to the bound kinematics retained for a fixed-circulation initial derivative.
struct CaseAeroKinematicsRequest {
    CaseAeroKinematicsRequest(const structure::PgVolumePositionLimits& rate_limits,
                              aero::detail::pchip::JetOrder prescribed) noexcept
        : tangent_rate(rate_limits), prescribed_order(prescribed) {}

    structure::PgVolumePositionLimits tangent_rate;
    aero::detail::pchip::JetOrder prescribed_order;
};

struct CaseMixedAeroAssembly {
    const PgAeroChart& chart;
    std::span<const CaseAeroSurfacePanels> surfaces;
    const case_clock_detail::Grid& clock;
    const case_clock_detail::Grid& current_clock;
    CaseFlowClockQuery address;
    const CaseFlowClockLimits& clock_limits;
    const CaseMixedAeroWake* wake{};
    const CaseAeroKinematicsRequest* kinematics{};
};

struct CaseAeroVertexVelocity {
    aero::detail::PointId point;
    DiscreteLoadVector velocity;
};

enum class CaseAeroKinematicsAttachment : std::uint8_t { StructuralPg, Prescribed };

struct CaseAeroCollocationKinematics {
    CaseAeroCollocationKinematics(aero::detail::PhysicalFaceId physical,
                                  CaseAeroKinematicsAttachment owner, std::size_t row,
                                  const DiscreteLoadVector& velocity,
                                  const std::array<DiscreteLoadVector, 2>& tangents,
                                  const std::optional<DiscreteLoadVector>& acceleration) noexcept
        : face(physical),
          attachment(owner),
          collocation(row),
          position_rate(velocity),
          tangent_rates(tangents),
          prescribed_acceleration(acceleration) {}

    aero::detail::PhysicalFaceId face;
    CaseAeroKinematicsAttachment attachment;
    std::size_t
        collocation; ///< Original trial row, including its query and tangent representation.
    DiscreteLoadVector position_rate;                ///< Physical material velocity, in m/s.
    std::array<DiscreteLoadVector, 2> tangent_rates; ///< In the original tangent order per second.
    std::optional<DiscreteLoadVector> prescribed_acceleration; ///< Certified Second, if requested.
};

/// Borrow immutable bound kinematics checked with the same trial contact and clock.
struct CaseAeroKinematicsView {
    io::SchemaIdentity source;
    DiscreteLoadSource geometry;
    CaseFlowClockQuery address;
    CaseUniformFlowQuery time;
    std::span<const std::optional<CaseAeroVertexVelocity>> vertices;    ///< Canonical bound IDs.
    std::span<const std::optional<CaseAeroCollocationKinematics>> rows; ///< Physical face order.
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

/// Current boundary motion on a contact-qualified trailing edge. Positions
/// and endpoint velocities use the wake-induction traversal of the edge.
struct CaseTrailingEdgeMotion {
    CaseTrailingEdgeMotion(aero::detail::TrailingEdgeRow trailing,
                           std::array<aero::detail::PointId, 2> endpoints,
                           const std::array<NonpenetrationVector, 2>& coordinates,
                           const std::array<DiscreteLoadVector, 2>& motion) noexcept
        : transfer(trailing), points(endpoints), positions(coordinates), velocities(motion) {}
    aero::detail::TrailingEdgeRow transfer;
    std::array<aero::detail::PointId, 2> points;
    std::array<NonpenetrationVector, 2> positions;
    std::array<DiscreteLoadVector, 2> velocities;
};

struct CaseTrailingEdgeSlip {
    CaseTrailingEdgeMotion motion;
    std::array<DiscreteLoadVector, 2> fluid;
    std::array<DiscreteLoadVector, 2> slip; ///< Fluid minus boundary velocity, in m/s.
    std::uint64_t used_steps{};
};

struct CaseTrailingEdgeSample {
    aero::detail::ScalarWords canonical_fraction;
    DiscreteLoadVector fluid, slip;
};

struct CaseTrailingEdgeSamples {
    CaseTrailingEdgeMotion motion;
    core::PlannedBuffer<std::optional<CaseTrailingEdgeSample>> rows;
    std::uint64_t used_steps{};
};

/// The bare, growing material-wake contribution to the J1 initial system.
struct BareMaterialJ1Rows {
    BareBoundCirculationOperator bound;       ///< AD = A_bb, with the original face order.
    structure::PgPreparedPatchIdentity patch; ///< Full PG Cartesian acceleration owner.
    std::size_t acceleration_columns;         ///< Three axes for each original PG column.
    core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>>
        velocity_derivative; ///< B, row-major [face, acceleration].
    core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>>
        noncirculatory_load; ///< H, row-major [force, face].
    core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>>
        known_derivative; ///< Positive d (fixed-circulation derivative plus birth), in m/s².
    core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>>
        circulatory_force; ///< Qc in the original PG force columns, in N.
    std::uint64_t used_steps;
};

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
    /// The typed Case trial retains its trailing edges in canonical edge-ID order.
    [[nodiscard]] std::size_t trailing_edge_count() const noexcept;
    [[nodiscard]] core::Result<CaseTrailingEdgeMotion> trailing_edge(std::size_t) const noexcept;
    /// Evaluate the two directed endpoints using the actual, qualified free-wake
    /// circulation and input of this trial. Interior slip is not interpolated here.
    [[nodiscard]] core::Result<CaseTrailingEdgeSlip>
    trailing_edge_slip(std::size_t, const DiscreteNonpenetrationInput&,
                       const DiscreteKnownFlowInput&, const DiscreteKnownLoads&,
                       const DiscreteFreeWakeLimits&, aero::detail::SharedP1Workspace&,
                       aero::detail::LocalPacketWorkspace&, aero::detail::P1Workspace&,
                       core::ResourcePlan&, const std::stop_token& = {}) const noexcept;
    /// Evaluate interior fractions in canonical edge order. Boundary motion is
    /// interpolated on the retained straight segment; fluid velocity is evaluated there.
    [[nodiscard]] core::Result<CaseTrailingEdgeSamples>
    sample_trailing_edge_slip(std::size_t, const DiscreteNonpenetrationInput&,
                              const DiscreteKnownFlowInput&, const DiscreteKnownLoads&,
                              std::span<const aero::detail::ScalarWords> fractions,
                              std::uint64_t maximum_samples, const DiscreteNonpenetrationLimits&,
                              aero::detail::SharedP1Workspace&, aero::detail::LocalPacketWorkspace&,
                              aero::detail::P1Workspace&, core::ResourcePlan&,
                              const std::stop_token& = {}) const noexcept;
    /// Enclose the initial material-birth term from this bare typed Case stage.
    /// Uses the actual bound solve and its original collocation rows. The
    /// native finite-source W-P1 path is outside this continuum certificate.
    [[nodiscard]] core::Result<BareMaterialWakeBirth>
    material_wake_birth(const DiscreteNonpenetrationInput&, const DiscreteKnownFlowInput&,
                        const DiscreteKnownLoads&, const MaterialWakeBirthLimits&,
                        aero::detail::SharedP1Workspace&, aero::detail::LocalPacketWorkspace&,
                        aero::detail::P1Workspace&, core::ResourcePlan&,
                        const std::stop_token& = {}) const noexcept;
    /// Replay AD, B, H, d and Qc from the same bare typed Case solve and work budget.
    /// The birth limit also bounds the projected radius of each combined d row.
    [[nodiscard]] core::Result<BareMaterialJ1Rows>
    bare_material_j1_rows(const io::SiCase&, const DiscreteNonpenetrationInput&,
                          const DiscreteKnownFlowInput&, const DiscreteKnownLoads&,
                          const MaterialWakeBirthLimits&, aero::detail::SharedP1Workspace&,
                          aero::detail::LocalPacketWorkspace&, aero::detail::P1Workspace&,
                          core::ResourcePlan&, const std::stop_token& = {}) const noexcept;

    /// Borrow the original structural words owned by the bare right-side starting trial.
    [[nodiscard]] core::Result<PgAeroState> startup_state() const& noexcept;
    [[nodiscard]] core::Result<PgAeroState> startup_state() const&& = delete;

    /// Opt-in physical boundary derivatives. Free wake point rates have their own owner.
    [[nodiscard]] core::Result<CaseAeroKinematicsView> kinematics() const& noexcept;
    [[nodiscard]] core::Result<CaseAeroKinematicsView> kinematics() const&& = delete;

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
