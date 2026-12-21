#pragma once

#include "case_beam_step_state.hpp"

namespace uvlas::coupling::detail {

struct CaseBeamWeldMember {
    CaseBeamReference reference;
    CaseBeamConstitutiveReference law;
    CaseBeamStepTrial trial;
};

struct CaseBeamWeldEdge {
    std::uint64_t joint{};
    std::size_t first{}, second{};
    bool independent{};
};

struct CaseBeamWeldStep {
    std::optional<core::EvaluationTarget> target;
    std::array<BeamMassInterval, 3> translation_metres{}, rotation_radians{};
};

struct CaseBeamWeldTangent {
    std::array<BeamMassInterval, 3> force_newtons{}, moment_newton_metres{};
};

struct CaseBeamWeldNode {
    std::uint64_t beam{};
    std::size_t representative{};
    std::optional<core::EvaluationTarget> target;
    CaseBeamMassRow original{};
    // Populated only at representatives. Both vectors use world axes.
    std::array<BeamMassInterval, 3> force_newtons{}, moment_newton_metres{};
    std::optional<CaseBeamWeldTangent> tangent;
};

struct CaseBeamWeldAssembly {
    core::PlannedBuffer<CaseBeamWeldNode> nodes;
    core::PlannedBuffer<CaseBeamWeldEdge> edges;
    structure::PgReferenceCallInfo graph_work;
    std::uint64_t scalar_work{};
};

/// Assemble original zero-acceleration balances for stationary prescribed
/// trials in Case order. Node 2*i is start, 2*i+1 is end. The exact limits
/// apply to the graph and separately to each local evaluation. The scalar
/// work ceiling and resource plan cover the whole assembly.
/// A nonempty seed has one entry per endpoint in the same order. Bind
/// every endpoint to its trial and supply zero entries off representatives.
/// Representative increments use world axes in a fixed exponential chart.
[[nodiscard]] core::Result<CaseBeamWeldAssembly>
evaluate_case_beam_welds(const io::SiCase&, std::span<const CaseBeamWeldMember>,
                         CaseBeamMassGenerations, const case_clock_detail::Grid&,
                         const CaseFlowClockLimits&, const structure::detail::BeamLogPrecision&,
                         const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
                         CaseBeamInertiaWorkspace&, core::ResourcePlan&,
                         std::span<const CaseBeamWeldStep> seed = {}) noexcept;
/// A statically determinate, straight chain in Case order. The first start
/// is clamped. Loads are constant world forces along one principal axis
/// or bending couples about one principal axis at material ends.
/// For axial forces or pure couples, a later member may run in reverse with
/// material axes Q = diag(-1,-1,1) relative to the first. Weld endpoints must
/// explicitly connect neighbouring physical ends. Output retains Case order.
/// The final rational poses and their residuals are retained. Both assemblies use
/// original world reactions at the clamp, with no reaction subtracted.
struct CaseBeamChainEquilibrium {
    core::PlannedBuffer<std::optional<CaseBeamStepTrial>> trials;
    CaseBeamWeldAssembly linearization, equilibrium;
    structure::detail::BeamVector reaction_newtons, reaction_newton_metres;
    std::uint64_t scalar_work{};
};

[[nodiscard]] core::Result<CaseBeamChainEquilibrium>
solve_case_beam_chain(const io::SiCase&, std::span<const CaseBeamWeldMember>,
                      CaseBeamMassGenerations, const case_clock_detail::Grid&,
                      const CaseFlowClockLimits&, const structure::detail::BeamLogPrecision&,
                      const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
                      CaseBeamInertiaWorkspace&, core::ResourcePlan&) noexcept;

struct CaseBeamWeldAcceleration {
    core::PlannedBuffer<CaseBeamWorldAccelerationBounds> world;
    // Each original row is M a + b + f_e - f_L. The transported row at
    // representative zero is the clamp wrench. Other representatives balance.
    CaseBeamWeldAssembly balance;
    std::uint64_t scalar_work{};
};

/// Initial right limit of a structural cold start at rest or with a matching
/// spin on the last beam end and attached rigid body. The first
/// start is clamped in all six components. No history is advanced or committed.
[[nodiscard]] core::Result<CaseBeamWeldAcceleration> recover_case_weld_acceleration(
    const io::SiCase&, std::span<const CaseBeamWeldMember>, CaseBeamMassGenerations,
    const case_clock_detail::Grid&, const CaseFlowClockLimits&,
    const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, const CaseBeamInitialStateAccuracy&, CaseBeamInertiaWorkspace&,
    core::ResourcePlan&) noexcept;

/// One additive particle on one beam centreline. Concentrated masses have
/// no independent rotation, velocity, or nonzero rotary inertia at the point.
struct CaseBeamWeldParticle {
    std::uint64_t mass_id{}, beam{};
    std::size_t member{};
    core::PlannedBuffer<char> source;
    structure::ExactRational mass_kg, station_metres;
};

/// Validate a member's mass ledger with the same rules as the complete chain.
/// Rows for other members carry only their beam ID.
[[nodiscard]] core::Result<core::PlannedBuffer<CaseBeamWeldParticle>>
case_beam_member_particles(const io::SiCase&, const io::schema::Model&,
                           const CaseBeamReferenceData&,
                           structure::detail::ReferenceArithmetic&) noexcept;

/// One added rigid body sharing the final beam end frame.
struct CaseBeamWeldTipBody {
    std::uint64_t mass_id{}, beam{};
    core::PlannedBuffer<char> source;
    structure::ExactRational mass_kg;
    structure::detail::BeamVector centre_metres;
    structure::detail::BeamMatrix3 central_inertia_kg_m2;
};

/// Qualify the single body against the explicitly named member and cold tip state.
[[nodiscard]] core::Result<CaseBeamWeldTipBody>
case_beam_tip_body(const io::SiCase&, const io::schema::Case&, const io::schema::MassRigid&,
                   const CaseBeamReferenceData&, structure::detail::ReferenceArithmetic&) noexcept;

/// Row-major 6x6 endpoint blocks in node order, with the fixed start retained.
/// Block 3*i is the diagonal at node i, 3*i+1 and 3*i+2 are the upper and
/// lower neighbors (i,i+1) and (i+1,i). The first six coordinates are fixed.
/// Endpoint 2*i maps to node i, endpoint 2*i+1 to node i+1. Restrictions:
/// no loads, no offset at welds, original rest poses and zero velocities.
struct CaseBeamWeldRest {
    using Block = std::array<BeamMassInterval, 36>;
    core::PlannedBuffer<Block> stiffness, mass, damping;
    core::PlannedBuffer<CaseBeamWeldParticle> added_particles;
    std::optional<CaseBeamWeldTipBody> tip_body;
    core::PlannedBuffer<CaseBeamWeldNode> nodes;
    core::PlannedBuffer<CaseBeamWeldEdge> edges;
    std::uint64_t scalar_work{}, evaluations{};
    [[nodiscard]] static core::Result<CaseBeamWeldRest>
    assemble(const io::SiCase&, std::span<const CaseBeamWeldMember>, CaseBeamMassGenerations,
             const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
             const CaseBeamMassLimits&, CaseBeamInertiaWorkspace&, core::ResourcePlan&) noexcept;
};

/// A fresh axial or pure bending equilibrium and its original blocks in
/// CaseBeamWeldRest order. Rotations use the right chart anchored at each
/// solved node. Fixed rows and nonconservative load tangents are retained.
/// No self-adjoint modal reduction or stability assumption is made.
struct CaseBeamWeldPreload {
    struct Data {
        CaseBeamChainEquilibrium state;
        core::PlannedBuffer<CaseBeamWeldRest::Block> stiffness, mass, damping;
        std::uint64_t scalar_work{};
        bool conservative{}, time_zero{};
    };
    [[nodiscard]] const Data& view() const& noexcept {
        return data_;
    }
    [[nodiscard]] const Data& view() const&& = delete;
    [[nodiscard]] CaseBeamChainEquilibrium release_state() && noexcept {
        return std::move(data_.state);
    }
    [[nodiscard]] static core::Result<CaseBeamWeldPreload>
    solve(const io::SiCase&, std::span<const CaseBeamWeldMember>, CaseBeamMassGenerations,
          const case_clock_detail::Grid&, const CaseFlowClockLimits&,
          const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
          const CaseBeamMassLimits&, CaseBeamInertiaWorkspace&, core::ResourcePlan&) noexcept;

private:
    CaseBeamWeldPreload() = default;
    Data data_;
};
} // namespace uvlas::coupling::detail
