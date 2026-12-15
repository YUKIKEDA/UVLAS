#pragma once

#include "case_beam_mass_action.hpp"
#include "j1_initial_system.hpp"

#include <variant>

namespace uvlas::coupling::detail {

struct CaseBeamFirstProjectionLimits;

struct CaseBeamCenterlineMotion {
    std::array<BeamMassInterval, 3> offset_metres;
    std::array<BeamMassInterval, 3> world_metres_per_second;
    std::optional<std::array<BeamMassInterval, 3>> physical_metres_per_second_squared;
};

struct CaseBeamPhysicalNode {
    CaseBeamReferenceEndpoint pose;
    structure::detail::BeamMatrix3 anchor;
    CaseBeamWorldVelocity velocity;
};

/// World translation and fixed-anchor rotation, in original endpoint order.
struct CaseBeamInertiaDirection {
    std::array<BeamMassInterval, 12> placement, chart_velocity;
};

struct CaseBeamInertiaNewtonResult {
    core::EvaluationTarget target;
    std::array<CaseBeamMassRow, 2> ends;
    /// Charged scalar operations plus visited polynomial coefficient pairs.
    std::uint64_t used_work{};
};

struct CaseBeamStructuralAction {
    CaseBeamStructuralAction(core::EvaluationTarget trial, CaseFlowClockQuery at) noexcept
        : target(trial), clock(at) {}

    core::EvaluationTarget target;
    CaseFlowClockQuery clock;
    std::array<CaseBeamMassRow, 2> ends{}, direction{};
    BeamMassInterval stored_energy_joules{}, dissipated_power_watts{};
    std::uint64_t used_work{};
};

/// Original fixed-support row. Units are metres or radians, according to component.
struct CaseBeamFixedSupportRow {
    std::uint64_t support{};
    std::uint8_t component{}, endpoint{};
    BeamMassInterval position, velocity, acceleration_rhs;
    /// World translation and fixed-anchor rotation, in original endpoint order.
    std::array<BeamMassInterval, 12> chart_gradient;
};

/// Physical state decoded by the step owner from a committed payload.
struct CaseBeamAcceptedPlacement {
    CaseBeamAcceptedWorldVelocity velocity;
    std::reference_wrapper<const CaseBeamCurrentPlacement> placement;
};

struct CaseBeamBdf2Kinematics {
    CaseBeamBdf2Kinematics(core::EvaluationTarget trial, CaseFlowClockQuery at) noexcept
        : target(trial), clock(at) {}

    struct Endpoint {
        std::array<BeamMassInterval, 3> world_metres_per_second;
        std::array<BeamMassInterval, 3> right_chart_radians_per_second;
    };
    core::EvaluationTarget target;
    CaseFlowClockQuery clock;
    /// Original D_h r-u of both endpoints in the trial's fixed chart.
    std::array<Endpoint, 2> ends{};
};

/// Evaluate the original free-beam kinematic rows. Parent and predecessor
/// poses are both expressed in the current anchor chart before differencing.
[[nodiscard]] core::Result<CaseBeamBdf2Kinematics> evaluate_case_beam_bdf2_kinematics(
    const CaseBeamReference&, const CaseBeamCurrentPlacement&, CaseBeamMassGenerations,
    const case_clock_detail::Grid&, const core::TrialState&, const CaseBeamProjectedWorldVelocity&,
    std::span<const CaseBeamAcceptedPlacement, 2>, const CaseFlowClockLimits&,
    const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, core::ResourcePlan&) noexcept;

struct CaseBeamFixedSupportRows {
    core::EvaluationTarget target;
    CaseReferenceClockSample time;
    core::PlannedBuffer<CaseBeamFixedSupportRow> rows;
    structure::PgReferenceCallInfo geometry_work;
    std::uint64_t used_work{};
};

struct CaseBeamExplicitSupportRateScales {
    /// XYZ m/s then XYZ rad/s in the original support row axes.
    std::array<BeamMassInterval, 6> rates;
};

struct CaseBeamCaseTranslationRateScales {
    /// Translation uses the Case structural_velocity in world XYZ.
    /// Supply original rotation row scales in rad/s when the support has rotation rows.
    std::array<BeamMassInterval, 3> rotation_rates{};
};

struct CaseBeamInitialStateAccuracy {
    /// Multipliers of the declared Case position and selected rate scales, capped by N4-05.
    BeamMassInterval position_fraction, velocity_fraction;
    std::variant<CaseBeamExplicitSupportRateScales, CaseBeamCaseTranslationRateScales>
        support_rate_scales;
};

struct CaseBeamInitialStateResidual {
    BeamMassInterval maximum_position_fraction, maximum_velocity_fraction;
};

struct CaseBeamInitialStateQualification {
    CaseBeamFixedSupportRows constraints;
    CaseBeamInitialStateResidual residual;
};

/// Certify the original position and velocity constraints of the unmodified
/// trial at the initial right-hand side of its Case clock interval.
[[nodiscard]] core::Result<CaseBeamInitialStateQualification> qualify_case_beam_initial_state(
    const io::SiCase&, const CaseBeamReference&, const CaseBeamCurrentPlacement&,
    CaseBeamMassGenerations, const case_clock_detail::Grid&, const core::TrialState&,
    const CaseBeamProjectedWorldVelocity&, const CaseBeamInitialStateAccuracy&,
    const CaseFlowClockLimits&, const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
    core::ResourcePlan&) noexcept;

struct CaseBeamInitialAngularAcceleration {
    /// World XYZ angular acceleration in rad/s².
    std::array<BeamMassInterval, 3> world_bias, world_direction;
};

/// Explicit SI initial-system scales. Each endpoint uses XYZ m/s² followed by
/// XYZ rad/s². Constraint scales are in s^-2 in normalized original row order.
struct CaseBeamInitialDenseScales {
    std::array<BeamMassInterval, 12> acceleration;
    std::span<const BeamMassInterval> constraint_acceleration;
};

struct CaseBeamInitialMassMatrix {
    core::PlannedBuffer<BeamMassInterval> row_major;
    std::array<BeamMassInterval, 12> acceleration_scales;
    core::PlannedBuffer<BeamMassInterval> constraint_acceleration_scales;
};

struct CaseBeamInitialStructureResult {
    CaseBeamFixedSupportRows constraints;
    CaseBeamMassGenerations generations;
    io::SchemaIdentity source;
    std::uint64_t beam{};
    std::array<CaseBeamAccelerationDirection, 2> acceleration_direction;
    /// M times the supplied fixed-chart acceleration direction.
    std::array<CaseBeamMassRow, 2> mass_action;
    /// k_I + f_e + f_v - f_L at zero fixed-chart acceleration.
    std::array<CaseBeamMassRow, 2> residual_at_zero_acceleration;
    std::array<CaseBeamInitialAngularAcceleration, 2> angular_acceleration;
    std::uint64_t used_work{};
    std::optional<CaseBeamInitialMassMatrix> dense_mass;
    std::optional<CaseBeamInitialStateResidual> qualified_state;
    /// Full derivative of the stationary residual in the fixed placement chart.
    std::optional<std::array<CaseBeamMassRow, 2>> stationary_tangent;
};

/// Initial ceiling for each original component of the force balance (N4-05).
inline constexpr double case_beam_force_balance_fraction = 1e-10;

/// The twelve acceleration and original force/moment scales are in endpoint
/// order. A fixed support adds one multiplier and one acceleration row per component.
struct CaseBeamEndpointBalanceRequest {
    CaseBeamEndpointBalanceRequest(numerics::linear::Scales declared,
                                   numerics::linear::Precision<double> requested,
                                   numerics::linear::Accuracy accuracy,
                                   numerics::linear::Limits capacities,
                                   J1InitialAccuracy original_accuracy,
                                   core::RhsGeneration generation, std::uint64_t steps,
                                   std::optional<J1EndpointRefinement> correction) noexcept
        : scales(declared),
          precision(requested),
          algebraic(accuracy),
          linear_limits(capacities),
          original(original_accuracy),
          rhs(generation),
          maximum_interval_steps(steps),
          refinement(correction) {}

    numerics::linear::Scales scales;
    numerics::linear::Precision<double> precision;
    numerics::linear::Accuracy algebraic;
    numerics::linear::Limits linear_limits;
    J1InitialAccuracy original;
    core::RhsGeneration rhs;
    std::uint64_t maximum_interval_steps;
    std::optional<J1EndpointRefinement> refinement;
};

struct CaseBeamWorldAccelerationBounds {
    std::array<BeamMassInterval, 3> translation_metres_per_second_squared;
    std::array<BeamMassInterval, 3> spatial_rotation_radians_per_second_squared;
};

struct CaseBeamPhysicalSample {
    core::EvaluationTarget target;
    std::array<CaseBeamWorldAccelerationBounds, 2> world;
};

/// The actual retained physical state on the Case clock. The acceleration
/// solve at startup has no associated BDF history or older physical state.
struct CaseBeamInitialAccelerationBalance {
    CaseBeamFixedSupportRows supports;
    J1EndpointBalanceSolution physical;
    std::array<CaseBeamMassRow, 2> original_residual_at_zero_acceleration;
    std::array<CaseBeamAccelerationDirection, 2> physical_chart;
    std::array<CaseBeamWorldAccelerationBounds, 2> physical_world;
    /// Physical world force on each endpoint, -G^T lambda for Cartesian supports.
    std::array<std::array<BeamMassInterval, 3>, 2> support_force_newtons;
    std::optional<CaseBeamInitialStateResidual> qualified_initial_support;
};

struct CaseBeamEndpointBalance {
    CaseBeamFixedSupportRows supports;
    J1EndpointBalanceSolution physical;
    /// Same real trial and clock. Angular components use fixed Case spatial axes.
    CaseBeamBdf2Acceleration algorithmic;
    std::array<CaseBeamMassRow, 2> original_residual_at_zero_acceleration;
    std::array<CaseBeamWorldAccelerationBounds, 2> physical_world, physical_minus_bdf2;
    std::array<std::array<BeamMassInterval, 3>, 2> physical_support_force_newtons;
    std::array<std::array<BeamMassInterval, 3>, 2> algorithmic_support_force_newtons;
    std::array<BeamMassInterval, 12> algorithmic_original_momentum;
};

struct CaseBeamFirstEndpointBalance {
    CaseBeamInitialAccelerationBalance physical;
    std::array<CaseBeamWorldAccelerationBounds, 2> algorithmic, physical_minus_algorithmic;
    std::array<std::array<BeamMassInterval, 3>, 2> algorithmic_support_force_newtons;
    std::array<BeamMassInterval, 12> algorithmic_original_momentum;
};

struct CaseBeamInitialScales {
    /// Translation followed by fixed-chart rotation, in XYZ within each group.
    std::array<BeamMassInterval, 6> position;
    /// Physical world translation followed by angular velocity.
    std::array<BeamMassInterval, 6> physical_velocity;
    /// Original translational forces followed by fixed-chart moments.
    std::array<BeamMassInterval, 6> force;
    /// Physical reaction force followed by reaction moment, in Case axis order.
    std::array<BeamMassInterval, 6> reaction;
    BeamMassInterval multiplier_work;
};

struct CaseBeamIndependentInitialRow {
    BeamMassInterval original_scale;
    /// C/c, (G qdot)/c, b_c/c and (G delta-qddot)/c.
    BeamMassInterval position, velocity, acceleration_rhs, acceleration_action;
    std::array<BeamMassInterval, 12> gradient;
};

struct CaseBeamScaledInitialBlock {
    /// Dense row-major D_f^-1 M D_a, D_bc^-1 (G/c) D_a, and D_f^-1 (G/c)^T D_lambda.
    core::PlannedBuffer<BeamMassInterval> mass, constraints, multiplier_force;
    /// First 12 entries are the structure RHS; the rest are independent supports.
    core::PlannedBuffer<BeamMassInterval> right_hand_side;
};

struct CaseBeamInitialBlock {
    CaseBeamInitialStructureResult original;
    CaseBeamInitialScales scales;
    core::PlannedBuffer<CaseBeamIndependentInitialRow> normalized;
    /// Indices in the original declaration order; for this certified support family T = I.
    core::PlannedBuffer<std::size_t> independent;
    std::array<BeamMassInterval, 12> scaled_mass_action, scaled_residual_at_zero_acceleration;
    std::uint64_t used_work{};
    std::optional<CaseBeamScaledInitialBlock> scaled_dense;
};

/// Certify the independent fixed-support block and bind the Case's original SI scales.
[[nodiscard]] core::Result<CaseBeamInitialBlock>
qualify_case_beam_initial_block(const io::SiCase&, CaseBeamInitialStructureResult&&,
                                const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
                                core::ResourcePlan&) noexcept;

/// (G/c)^T (work_scale * lambda) in the original beam force/moment rows.
[[nodiscard]] core::Result<std::array<CaseBeamMassRow, 2>>
apply_case_beam_initial_multipliers(const CaseBeamInitialBlock&, std::span<const BeamMassInterval>,
                                    const CaseBeamMassLimits&) noexcept;

/// Original C, G, G qdot and -C_qq[qdot,qdot] for fixed endpoint supports.
/// Does not require BDF history. The acceleration unknown is the fixed-chart qddot.
[[nodiscard]] core::Result<CaseBeamFixedSupportRows> evaluate_case_beam_fixed_supports(
    const io::SiCase&, const CaseBeamReference&, const CaseBeamCurrentPlacement&,
    CaseBeamMassGenerations, const case_clock_detail::Grid&, const core::TrialState&,
    const CaseBeamProjectedWorldVelocity&, const CaseFlowClockLimits&,
    const structure::PgReferenceLimits&, const CaseBeamMassLimits&, core::ResourcePlan&) noexcept;

/// The immutable reference screw, initial strain and constitutive law of one Case beam.
class CaseBeamConstitutiveReference {
public:
    [[nodiscard]] static core::Result<CaseBeamConstitutiveReference>
    prepare(const CaseBeamReference&, CaseBeamBdf2Generations,
            const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
            const CaseBeamMassLimits&, core::ResourcePlan&) noexcept;

    CaseBeamConstitutiveReference(CaseBeamConstitutiveReference&&) noexcept;
    CaseBeamConstitutiveReference& operator=(CaseBeamConstitutiveReference&&) noexcept;
    CaseBeamConstitutiveReference(const CaseBeamConstitutiveReference&) = delete;
    CaseBeamConstitutiveReference& operator=(const CaseBeamConstitutiveReference&) = delete;
    ~CaseBeamConstitutiveReference();

private:
    struct Data;
    friend class CaseBeamInertiaNewton;
    explicit CaseBeamConstitutiveReference(core::PlannedBuffer<Data>&&) noexcept;
    core::PlannedBuffer<Data> data_;
};

/// Worker-owned storage. Prepare once and borrow it for each trial direction.
class CaseBeamInertiaWorkspace {
public:
    [[nodiscard]] static core::Result<CaseBeamInertiaWorkspace>
    create(core::ResourcePlan&) noexcept;
    CaseBeamInertiaWorkspace(CaseBeamInertiaWorkspace&&) noexcept;
    CaseBeamInertiaWorkspace& operator=(CaseBeamInertiaWorkspace&&) noexcept;
    CaseBeamInertiaWorkspace(const CaseBeamInertiaWorkspace&) = delete;
    CaseBeamInertiaWorkspace& operator=(const CaseBeamInertiaWorkspace&) = delete;
    ~CaseBeamInertiaWorkspace();

private:
    struct Data;
    friend class CaseBeamInertiaNewton;
    explicit CaseBeamInertiaWorkspace(core::PlannedBuffer<Data>&&) noexcept;
    core::PlannedBuffer<Data> data_;
};

/// Qualifies one trial revision. Provide its SI Case when evaluating prescribed loads.
/// Directional actions neither read retained payloads again nor allocate after
/// stage and workspace preparation.
class CaseBeamStepState;
class CaseBeamLoadedInitial;

/// Immutable original row-major matrices in endpoint XYZ translation and right-chart rotation.
struct CaseBeamRestOperators {
    core::EvaluationTarget target;
    // Damping is the derivative of the internal viscous force with respect
    // to endpoint velocity in the same chart, not a displacement tangent.
    core::PlannedBuffer<BeamMassInterval> stiffness, mass, damping;
};

class CaseBeamStepTrial;

struct CaseBeamFrameInput {
    structure::ExactRational fraction;
    std::array<structure::ExactRational, 2> section_yz_metres;
    std::array<BeamMassInterval, 3> world_newtons{}, body_newton_metres{};
    std::array<BeamMassInterval, 12> placement_direction{};
};

struct CaseBeamFrameValue {
    std::array<BeamMassInterval, 3> world_metres{};
    std::array<BeamMassInterval, 9> rotation{}; // Row-major, local axes in world components.
};

struct CaseBeamFrameColumn {
    CaseBeamFrameValue gradient, directional_gradient;
    BeamMassInterval generalized_load, directional_load;
};

struct CaseBeamFrameResult {
    core::EvaluationTarget target;
    CaseBeamFrameValue value;
    core::PlannedBuffer<CaseBeamFrameColumn> columns;
    std::uint64_t used_work{};
};

enum class CaseBeamCutNormal : std::uint8_t { Increasing, Decreasing, Unspecified };

struct CaseBeamSectionCut {
    structure::ExactRational fraction;
    CaseBeamCutNormal normal{CaseBeamCutNormal::Unspecified};
    std::array<BeamMassInterval, 3> world_origin_metres;
};

struct CaseBeamCutWrench {
    // Positive material direction, section origin, [N, Vy, Vz, T, My, Mz].
    std::array<BeamMassInterval, 6> material{};
    // Oriented cut, requested world point.
    std::array<BeamMassInterval, 3> world_newtons{}, world_newton_metres{};
};

struct CaseBeamSectionRecovery {
    core::EvaluationTarget target;
    CaseBeamCutNormal normal{CaseBeamCutNormal::Unspecified};
    BeamMassInterval fraction;
    std::array<BeamMassInterval, 3> world_origin_metres;
    CaseBeamFrameValue frame{};
    CaseBeamCutWrench elastic{}, viscous{}, total{};
    static constexpr bool local_stress_available = false;
    std::uint64_t used_work{};
};

class CaseBeamInertiaNewton {
public:
    /// SI-D06: material resultants per reference strain and the physical
    /// wrench on one member's cut. Do not average interface traces.
    [[nodiscard]] static core::Result<CaseBeamSectionRecovery>
    recover_section(const CaseBeamReference&, const CaseBeamConstitutiveReference&,
                    const CaseBeamStepTrial&, CaseBeamMassGenerations, const CaseBeamSectionCut&,
                    const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
                    const CaseBeamMassLimits&, CaseBeamInertiaWorkspace&,
                    core::ResourcePlan&) noexcept;

    /// BM-D06 rigid cross-section point on the supplied trial. Each column
    /// gives its derivative in one original endpoint coordinate, the mixed
    /// second derivative with the requested direction, and the dual load.
    [[nodiscard]] static core::Result<CaseBeamFrameResult>
    section_frame(const CaseBeamReference&, const CaseBeamStepTrial&, CaseBeamMassGenerations,
                  const CaseBeamFrameInput&, const structure::detail::BeamLogPrecision&,
                  const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
                  CaseBeamInertiaWorkspace&, core::ResourcePlan&) noexcept;

    [[nodiscard]] static core::Result<CaseBeamInertiaNewton>
    prepare(const CaseBeamReference&, const CaseBeamCurrentPlacement&, CaseBeamMassGenerations,
            const case_clock_detail::Grid&, const core::TrialState&,
            const CaseBeamProjectedWorldVelocity&, std::span<const CaseBeamAcceptedWorldVelocity>,
            const CaseFlowClockLimits&, const structure::detail::BeamLogPrecision&,
            const structure::PgReferenceLimits&, const CaseBeamMassLimits&, core::ResourcePlan&,
            const io::SiCase* load_source = nullptr) noexcept;

    /// Original stiffness, consistent mass and damping at unloaded stationary equilibrium.
    [[nodiscard]] static core::Result<CaseBeamRestOperators>
    linearize_rest(const io::SiCase&, const CaseBeamLoadedInitial&, const CaseBeamReference&,
                   const CaseBeamConstitutiveReference&, CaseBeamMassGenerations,
                   const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
                   const CaseBeamMassLimits&, CaseBeamInertiaWorkspace&,
                   core::ResourcePlan&) noexcept;

    /// Evaluate the first BDF2 stage using the adopted algorithmic Taylor
    /// starter from an actually committed initial state and its physical acceleration.
    [[nodiscard]] static core::Result<CaseBeamInertiaNewton>
    prepare_first(const CaseBeamReference&, const CaseBeamCurrentPlacement&,
                  CaseBeamMassGenerations, const case_clock_detail::Grid&, const core::TrialState&,
                  const CaseBeamProjectedWorldVelocity&, const CaseBeamStepState&,
                  const CaseBeamInitialAccelerationBalance&, const CaseFlowClockLimits&,
                  const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
                  const CaseBeamMassLimits&, core::ResourcePlan&, const io::SiCase&) noexcept;

    [[nodiscard]] core::Result<CaseBeamBdf2Kinematics>
    first_kinematics(const core::TrialState&) const noexcept;

    /// Evaluate the same original structural and support rows at an initial
    /// clock node, with a pure mass action and no synthetic BDF history.
    /// Supply state accuracy to certify the input before assembling the block.
    /// A placement seed requests a static tangent at zero rates and acceleration.
    /// It cannot be combined with a mass direction or an acceleration block.
    [[nodiscard]] static core::Result<CaseBeamInitialStructureResult> evaluate_initial(
        const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
        const CaseBeamCurrentPlacement&, CaseBeamMassGenerations, const case_clock_detail::Grid&,
        const core::TrialState&, const CaseBeamProjectedWorldVelocity&,
        const std::array<CaseBeamAccelerationDirection, 2>&, const CaseFlowClockLimits&,
        const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
        const CaseBeamMassLimits&, CaseBeamInertiaWorkspace&, core::ResourcePlan&,
        const CaseBeamInitialDenseScales* dense_scales = nullptr,
        const CaseBeamInitialStateAccuracy* state_accuracy = nullptr,
        const std::array<BeamMassInterval, 12>* stationary_seed = nullptr) noexcept;

    /// Recover initial physical acceleration and any fixed Cartesian reactions.
    /// A supported structural beam must qualify its retained position and velocity.
    [[nodiscard]] static core::Result<CaseBeamInitialAccelerationBalance> recover_initial(
        const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
        const CaseBeamCurrentPlacement&, CaseBeamMassGenerations, const case_clock_detail::Grid&,
        const core::TrialState&, const CaseBeamProjectedWorldVelocity&, const CaseFlowClockLimits&,
        const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
        const CaseBeamMassLimits&, const CaseBeamEndpointBalanceRequest&, CaseBeamInertiaWorkspace&,
        core::ResourcePlan&, const CaseBeamInitialStateAccuracy* = nullptr) noexcept;

    [[nodiscard]] core::Result<CaseBeamFirstEndpointBalance> recover_first_endpoint(
        const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
        const CaseBeamCurrentPlacement&, CaseBeamMassGenerations, const case_clock_detail::Grid&,
        const core::TrialState&, const CaseBeamProjectedWorldVelocity&, const CaseFlowClockLimits&,
        const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
        const CaseBeamMassLimits&, const CaseBeamEndpointBalanceRequest&, CaseBeamInertiaWorkspace&,
        core::ResourcePlan&) const noexcept;

    /// Recover physical acceleration on the BDF2 trial's endpoint from actual loads.
    /// Fixed Cartesian supports must satisfy the original endpoint rows exactly.
    [[nodiscard]] static core::Result<CaseBeamEndpointBalance> recover_endpoint(
        const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
        const CaseBeamCurrentPlacement&, CaseBeamMassGenerations, const case_clock_detail::Grid&,
        const core::TrialState&, const CaseBeamProjectedWorldVelocity&,
        std::span<const CaseBeamAcceptedWorldVelocity>, const CaseFlowClockLimits&,
        const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
        const CaseBeamMassLimits&, const CaseBeamEndpointBalanceRequest&, CaseBeamInertiaWorkspace&,
        core::ResourcePlan&) noexcept;

    [[nodiscard]] core::Result<CaseBeamInertiaNewtonResult>
    apply(const core::TrialState&, CaseBeamMassGenerations, const CaseBeamInertiaDirection&,
          const CaseBeamMassLimits&, CaseBeamInertiaWorkspace&) const noexcept;

    /// World displacement from the first node and absolute world velocity at s/L.
    /// Acceleration requires a same-target physical balance, never the BDF stencil.
    /// The trial and the frame generations must still match the prepared stage.
    [[nodiscard]] core::Result<CaseBeamCenterlineMotion>
    centerline_motion(const core::TrialState&, CaseBeamMassGenerations,
                      const structure::ExactRational&, const CaseBeamMassLimits&,
                      CaseBeamInertiaWorkspace&,
                      const CaseBeamPhysicalSample* physical = nullptr) const noexcept;

    /// Structural original rows M a + b + f_e + f_v - f_L,
    /// in the trial's fixed chart.
    [[nodiscard]] core::Result<CaseBeamStructuralAction>
    apply_structure(const core::TrialState&, CaseBeamMassGenerations,
                    const CaseBeamConstitutiveReference&, const CaseBeamInertiaDirection&,
                    const CaseBeamMassLimits&, CaseBeamInertiaWorkspace&) const noexcept;

    CaseBeamInertiaNewton(CaseBeamInertiaNewton&&) noexcept;
    CaseBeamInertiaNewton& operator=(CaseBeamInertiaNewton&&) noexcept;
    CaseBeamInertiaNewton(const CaseBeamInertiaNewton&) = delete;
    CaseBeamInertiaNewton& operator=(const CaseBeamInertiaNewton&) = delete;
    ~CaseBeamInertiaNewton();

private:
    struct Data;
    friend struct CaseBeamWeldIntegrator;
    friend struct CaseBeamWeldRest;
    friend struct CaseBeamWeldPreload;

    // Shared rest calculation. A repeated block is supplied only after exact
    // translation equivalence has been established for both reference and
    // current frames. The original force checks still use each member's scales.
    [[nodiscard]] static core::Result<CaseBeamRestOperators> stationary_member(
        const io::SiCase&, const CaseBeamCurrentPlacement&, const CaseBeamProjectedWorldVelocity&,
        const CaseBeamReference&, const CaseBeamConstitutiveReference&, CaseBeamMassGenerations,
        const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
        const CaseBeamMassLimits&, CaseBeamInertiaWorkspace&, core::ResourcePlan&,
        std::uint64_t& used, const CaseBeamRestOperators* repeated,
        const core::EvaluationTarget* balanced = nullptr) noexcept;

    [[nodiscard]] static core::Result<CaseBeamInertiaNewton> prepare_first_with_history(
        const CaseBeamReference&, const CaseBeamCurrentPlacement&, CaseBeamMassGenerations,
        const case_clock_detail::Grid&, const core::TrialState&,
        const CaseBeamProjectedWorldVelocity&, const CaseBeamCurrentPlacement&,
        const CaseBeamProjectedWorldVelocity&, core::ParentIdentity,
        const structure::ExactRational&, const std::array<CaseBeamWorldAccelerationBounds, 2>&,
        const CaseFlowClockLimits&, const structure::detail::BeamLogPrecision&,
        const structure::PgReferenceLimits&, const CaseBeamMassLimits&, core::ResourcePlan&,
        const io::SiCase&) noexcept;

    [[nodiscard]] static core::Result<CaseBeamInertiaNewton>
    prepare_at_acceleration(const CaseBeamReference&, const CaseBeamCurrentPlacement&,
                            CaseBeamMassGenerations, const case_clock_detail::Grid&,
                            const core::TrialState&, const CaseBeamProjectedWorldVelocity&,
                            const std::array<CaseBeamWorldAccelerationBounds, 2>&,
                            const CaseFlowClockLimits&, const structure::detail::BeamLogPrecision&,
                            const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
                            core::ResourcePlan&, const io::SiCase*) noexcept;

    [[nodiscard]] static core::Result<CaseBeamInitialAccelerationBalance> recover_physical_balance(
        const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
        const CaseBeamCurrentPlacement&, CaseBeamMassGenerations, const case_clock_detail::Grid&,
        const core::TrialState&, const CaseBeamProjectedWorldVelocity&, const CaseFlowClockLimits&,
        const structure::detail::BeamLogPrecision&, structure::PgReferenceLimits&,
        const CaseBeamMassLimits&, const CaseBeamEndpointBalanceRequest&, CaseBeamInertiaWorkspace&,
        core::ResourcePlan&, const CaseBeamInitialStateAccuracy* = nullptr,
        bool fixed_endpoint = false) noexcept;

    [[nodiscard]] static core::Result<CaseBeamInitialStructureResult> evaluate_acceleration_balance(
        const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
        const CaseBeamCurrentPlacement&, CaseBeamMassGenerations, const case_clock_detail::Grid&,
        const core::TrialState&, const CaseBeamProjectedWorldVelocity&,
        const std::array<CaseBeamAccelerationDirection, 2>&, const CaseFlowClockLimits&,
        const structure::detail::BeamLogPrecision&, structure::PgReferenceLimits&,
        const CaseBeamMassLimits&, CaseBeamInertiaWorkspace&, core::ResourcePlan&,
        const CaseBeamInitialDenseScales*, const CaseBeamInitialStateAccuracy*, bool,
        const std::array<BeamMassInterval, 12>* stationary_seed = nullptr) noexcept;

    [[nodiscard]] core::Result<CaseBeamStructuralAction>
    apply_bound(const core::TrialState&, CaseBeamMassGenerations,
                const CaseBeamConstitutiveReference*, const CaseBeamInertiaDirection&,
                const CaseBeamMassLimits&, CaseBeamInertiaWorkspace&) const noexcept;
    explicit CaseBeamInertiaNewton(core::PlannedBuffer<Data>&&) noexcept;
    core::PlannedBuffer<Data> data_;
};

} // namespace uvlas::coupling::detail
