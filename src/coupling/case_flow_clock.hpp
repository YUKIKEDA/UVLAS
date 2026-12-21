#pragma once

#include "case_aero_attachment.hpp"
#include "case_known_flow.hpp"
#include "io/si_exact_words.hpp"

namespace uvlas::coupling::detail {

using CaseClockRestart = decltype(std::declval<io::schema::TimeInterval>().restart.selected());

struct CaseFlowClockLimits {
    CaseUniformFlowLimits fields; ///< The arithmetic and field caps apply to each evaluation role.
    std::uint64_t maximum_intervals = 0;
    std::uint64_t maximum_steps_per_interval = 0;
};

struct CaseFlowClockQuery {
    CaseFlowClockQuery(aero::detail::pchip::PchipInputStamp input, std::uint64_t segment,
                       std::uint64_t node, aero::detail::pchip::RequestedSide requested) noexcept
        : stamp(input), interval(segment), step(node), side(requested) {}

    aero::detail::pchip::PchipInputStamp stamp;
    std::uint64_t interval, step; ///< Zero-based interval and node. The terminal node is included.
    aero::detail::pchip::RequestedSide side;
};

namespace case_clock_detail {
struct Builder;
struct Grid {
    struct Interval {
        structure::ExactRational begin, end, step;
        std::uint64_t steps = 0;
        CaseClockRestart restart = CaseClockRestart::ItemInitial;
    };
    io::SchemaIdentity source;
    aero::detail::pchip::PchipInputStamp stamp;
    core::PlannedBuffer<Interval> intervals;
    [[nodiscard]] core::Result<std::uint64_t> interval_steps(std::uint64_t) const noexcept;
};
} // namespace case_clock_detail

struct CaseReferenceClockSample {
    structure::ExactRational seconds;
    CaseFlowClockQuery address;
    CaseClockRestart restart;
};

/// Prepare the case grid and validate declared motion/load events without selecting a flow.
[[nodiscard]] core::Result<case_clock_detail::Grid>
prepare_case_reference_clock(const io::SiCase&, aero::detail::pchip::PchipInputStamp,
                             const CaseFlowClockLimits&, std::uint64_t maximum_event_work,
                             core::ResourcePlan&, const std::stop_token& = {},
                             core::FailureDetails = {}) noexcept;

[[nodiscard]] core::Result<CaseReferenceClockSample>
evaluate_case_reference_clock(const case_clock_detail::Grid&,
                              const case_clock_detail::Grid& current, CaseFlowClockQuery,
                              const CaseFlowClockLimits&, core::ResourcePlan&,
                              const std::stop_token& = {}, core::FailureDetails = {}) noexcept;

class CaseClockedFlows {
public:
    CaseClockedFlows(CaseClockedFlows&&) noexcept = default;
    CaseClockedFlows& operator=(CaseClockedFlows&&) noexcept = default;
    CaseClockedFlows(const CaseClockedFlows&) = delete;
    CaseClockedFlows& operator=(const CaseClockedFlows&) = delete;

    [[nodiscard]] std::size_t interval_count() const noexcept {
        return grid_.intervals.size();
    }
    [[nodiscard]] core::Result<std::uint64_t> interval_steps(std::uint64_t) const noexcept;

private:
    friend struct case_clock_detail::Builder;
    CaseClockedFlows(case_clock_detail::Grid&&, CaseUniformFlowReady&&,
                     CasePrescribedWakeReady&&) noexcept;

    case_clock_detail::Grid grid_;
    CaseUniformFlowReady ambient_;
    CasePrescribedWakeReady wake_;
};

/// Own the exact clock coordinate and both projected fields for the same query.
class CaseClockedFlowSample {
public:
    CaseClockedFlowSample(CaseClockedFlowSample&&) noexcept = default;
    CaseClockedFlowSample& operator=(CaseClockedFlowSample&&) noexcept = default;
    CaseClockedFlowSample(const CaseClockedFlowSample&) = delete;
    CaseClockedFlowSample& operator=(const CaseClockedFlowSample&) = delete;

    [[nodiscard]] io::SchemaIdentity source() const noexcept {
        return source_;
    }
    [[nodiscard]] CaseFlowClockQuery address() const noexcept {
        return address_;
    }
    [[nodiscard]] CaseClockRestart restart() const noexcept {
        return restart_;
    }
    [[nodiscard]] core::Result<aero::detail::pchip::RationalView> time() const& noexcept;
    [[nodiscard]] core::Result<aero::detail::pchip::RationalView> time() const&& = delete;
    [[nodiscard]] core::Result<aero::detail::pchip::RationalView> step_seconds() const& noexcept;
    [[nodiscard]] core::Result<aero::detail::pchip::RationalView> step_seconds() const&& = delete;
    [[nodiscard]] const ProjectedCaseUniformFlow& ambient() const& noexcept {
        return ambient_;
    }
    [[nodiscard]] const ProjectedCaseUniformFlow& ambient() const&& = delete;
    [[nodiscard]] const ProjectedCasePrescribedWake& prescribed() const& noexcept {
        return wake_;
    }
    [[nodiscard]] const ProjectedCasePrescribedWake& prescribed() const&& = delete;

private:
    friend struct case_clock_detail::Builder;
    friend struct NonpenetrationBuilder;
    CaseClockedFlowSample(io::SchemaIdentity source, CaseFlowClockQuery address,
                          CaseClockRestart restart, io::detail::SiRationalWords&& instant,
                          io::detail::SiRationalWords&& interval_step,
                          ProjectedCaseUniformFlow&& ambient,
                          ProjectedCasePrescribedWake&& wake) noexcept;

    io::SchemaIdentity source_;
    CaseFlowClockQuery address_;
    CaseClockRestart restart_;
    io::detail::SiRationalWords instant_, interval_step_;
    ProjectedCaseUniformFlow ambient_;
    ProjectedCasePrescribedWake wake_;
};

/// Read the checked transient grid and its no-gust ambient and prescribed wake fields.
[[nodiscard]] core::Result<CaseClockedFlows>
prepare_case_clocked_flows(const io::SiCase&, aero::detail::pchip::PchipInputStamp,
                           aero::detail::UniformFlowWorkspace&, const CaseFlowClockLimits&,
                           core::ResourcePlan&, const std::stop_token& = {},
                           core::FailureDetails = {}) noexcept;

/// Validate the independent current grid and both fields before publishing a pair.
/// The addressed interval owns its right-sided initial and left-sided terminal node.
[[nodiscard]] core::Result<CaseClockedFlowSample> evaluate_case_clocked_flows(
    const CaseClockedFlows&, const CaseClockedFlows& current, CaseFlowClockQuery,
    const CaseFlowProjectionRequest& ambient, const CaseFlowProjectionRequest& wake,
    aero::detail::UniformFlowWorkspace&, const CaseFlowClockLimits&, core::ResourcePlan&,
    const std::stop_token& = {}, core::FailureDetails = {}) noexcept;

/// The exact clock and prescribed wake share one set of limits. Ambient caps apply to each
/// known-flow input series and to its separate interval-arithmetic projection.
struct CaseClockedKnownFlowLimits {
    CaseFlowClockLimits clock_and_wake;
    CaseKnownFlowLimits ambient;
};

class CaseClockedKnownFlows {
public:
    CaseClockedKnownFlows(CaseClockedKnownFlows&&) noexcept = default;
    CaseClockedKnownFlows& operator=(CaseClockedKnownFlows&&) noexcept = default;
    CaseClockedKnownFlows(const CaseClockedKnownFlows&) = delete;
    CaseClockedKnownFlows& operator=(const CaseClockedKnownFlows&) = delete;

    [[nodiscard]] std::size_t interval_count() const noexcept {
        return grid_.intervals.size();
    }
    [[nodiscard]] core::Result<std::uint64_t> interval_steps(std::uint64_t i) const noexcept {
        return grid_.interval_steps(i);
    }

private:
    friend struct case_clock_detail::Builder;
    CaseClockedKnownFlows(case_clock_detail::Grid&& grid, CaseKnownFlowReady&& ambient,
                          CasePrescribedWakeReady&& wake) noexcept
        : grid_(std::move(grid)), ambient_(std::move(ambient)), wake_(std::move(wake)) {}
    case_clock_detail::Grid grid_;
    CaseKnownFlowReady ambient_;
    CasePrescribedWakeReady wake_;
};

/// Known-flow value and derivatives at a global position, paired with the independent
/// prescribed wake sample at the same qualified stage.
class CaseClockedKnownFlowSample {
public:
    CaseClockedKnownFlowSample(CaseClockedKnownFlowSample&&) noexcept = default;
    CaseClockedKnownFlowSample& operator=(CaseClockedKnownFlowSample&&) noexcept = default;
    CaseClockedKnownFlowSample(const CaseClockedKnownFlowSample&) = delete;
    CaseClockedKnownFlowSample& operator=(const CaseClockedKnownFlowSample&) = delete;

    [[nodiscard]] io::SchemaIdentity source() const noexcept {
        return source_;
    }
    [[nodiscard]] CaseFlowClockQuery address() const noexcept {
        return address_;
    }
    [[nodiscard]] CaseClockRestart restart() const noexcept {
        return restart_;
    }
    [[nodiscard]] core::Result<aero::detail::pchip::RationalView> time() const& noexcept {
        return ambient_.time();
    }
    [[nodiscard]] core::Result<aero::detail::pchip::RationalView> time() const&& = delete;
    [[nodiscard]] core::Result<aero::detail::pchip::RationalView> step_seconds() const& noexcept;
    [[nodiscard]] core::Result<aero::detail::pchip::RationalView> step_seconds() const&& = delete;
    [[nodiscard]] const CaseKnownFlowJet& ambient() const& noexcept {
        return ambient_;
    }
    [[nodiscard]] const CaseKnownFlowJet& ambient() const&& = delete;
    [[nodiscard]] const ProjectedCasePrescribedWake& prescribed() const& noexcept {
        return wake_;
    }
    [[nodiscard]] const ProjectedCasePrescribedWake& prescribed() const&& = delete;

private:
    friend struct case_clock_detail::Builder;
    CaseClockedKnownFlowSample(io::SchemaIdentity source, CaseFlowClockQuery address,
                               CaseClockRestart restart, io::detail::SiRationalWords&& step,
                               CaseKnownFlowJet&& ambient,
                               ProjectedCasePrescribedWake&& wake) noexcept
        : source_(source),
          address_(address),
          restart_(restart),
          step_(std::move(step)),
          ambient_(std::move(ambient)),
          wake_(std::move(wake)) {}

    io::SchemaIdentity source_;
    CaseFlowClockQuery address_;
    CaseClockRestart restart_;
    io::detail::SiRationalWords step_;
    CaseKnownFlowJet ambient_;
    ProjectedCasePrescribedWake wake_;
};

[[nodiscard]] core::Result<CaseClockedKnownFlows>
prepare_case_clocked_known_flows(const io::SiCase&, aero::detail::pchip::PchipInputStamp,
                                 aero::detail::UniformFlowWorkspace&,
                                 const CaseClockedKnownFlowLimits&, core::ResourcePlan&,
                                 const std::stop_token& = {}, core::FailureDetails = {}) noexcept;

/// Compare the entire current schedule and resolve its exact node and requested side.
[[nodiscard]] core::Result<CaseClockedKnownFlowSample> evaluate_case_clocked_known_flows(
    const CaseClockedKnownFlows&, const CaseClockedKnownFlows& current, CaseFlowClockQuery,
    const std::array<aero::detail::pchip::RationalView, 3>& position,
    const CaseKnownFlowProjection& ambient, const CaseFlowProjectionRequest& wake,
    aero::detail::UniformFlowWorkspace&, const CaseClockedKnownFlowLimits&, core::ResourcePlan&,
    const std::stop_token& = {}, core::FailureDetails = {}) noexcept;

struct CaseClockedPrescribedLimits {
    CaseClockedKnownFlowLimits flow;
    CaseMotionLimits motion;
    /// Preparation cap shared by event visits and the periodic arithmetic forecast.
    std::uint64_t maximum_event_work{};
};

class CaseClockedPrescribedInputs {
public:
    CaseClockedPrescribedInputs(CaseClockedPrescribedInputs&&) noexcept = default;
    CaseClockedPrescribedInputs& operator=(CaseClockedPrescribedInputs&&) noexcept = default;
    CaseClockedPrescribedInputs(const CaseClockedPrescribedInputs&) = delete;
    CaseClockedPrescribedInputs& operator=(const CaseClockedPrescribedInputs&) = delete;

private:
    friend struct case_clock_detail::Builder;
    CaseClockedPrescribedInputs(case_clock_detail::Grid&& grid, CaseKnownFlowReady&& ambient,
                                std::optional<CasePrescribedWakeReady>&& prescribed,
                                PrescribedAeroAttachment&& attachment) noexcept
        : grid_(std::move(grid)),
          ambient_(std::move(ambient)),
          prescribed_(std::move(prescribed)),
          attachment_(std::move(attachment)) {}

    case_clock_detail::Grid grid_;
    CaseKnownFlowReady ambient_;
    std::optional<CasePrescribedWakeReady> prescribed_;
    PrescribedAeroAttachment attachment_;
};

/// Owned input record for one clock and selected prescribed motion. An absent
/// prescribed-transport record represents the already qualified free mode.
class CaseClockedPrescribedSnapshot {
public:
    CaseClockedPrescribedSnapshot(CaseClockedPrescribedSnapshot&&) noexcept = default;
    CaseClockedPrescribedSnapshot& operator=(CaseClockedPrescribedSnapshot&&) noexcept = default;
    CaseClockedPrescribedSnapshot(const CaseClockedPrescribedSnapshot&) = delete;
    CaseClockedPrescribedSnapshot& operator=(const CaseClockedPrescribedSnapshot&) = delete;

private:
    friend struct case_clock_detail::Builder;
    CaseClockedPrescribedSnapshot(case_clock_detail::Grid&& clock, CaseKnownFlowSnapshot&& known,
                                  std::optional<CasePrescribedWakeSnapshot>&& prescribed,
                                  CaseMotionSnapshot&& motion) noexcept
        : grid_(std::move(clock)),
          ambient_(std::move(known)),
          prescribed_(std::move(prescribed)),
          motion_(std::move(motion)) {}

    case_clock_detail::Grid grid_;
    CaseKnownFlowSnapshot ambient_;
    std::optional<CasePrescribedWakeSnapshot> prescribed_;
    CaseMotionSnapshot motion_;
};

struct CaseClockedPrescribedSample {
    io::SchemaIdentity source;
    CaseFlowClockQuery address;
    CaseClockRestart restart;
    io::detail::SiRationalWords step;
    CaseKnownFlowJet ambient;
    std::optional<ProjectedCasePrescribedWake> prescribed;
    CaseMotionEvaluation motion;
};

[[nodiscard]] core::Result<CaseClockedPrescribedInputs> prepare_case_clocked_prescribed_inputs(
    const io::SiCase&, const io::schema::AeroAttachmentPrescribed&,
    aero::detail::pchip::PchipInputStamp, aero::detail::UniformFlowWorkspace&,
    aero::detail::pchip::CurveWorkspace&, const CaseClockedPrescribedLimits&, core::ResourcePlan&,
    const std::stop_token& = {}, core::FailureDetails = {}) noexcept;

/// Save input content, independently of any current clock node or accepted history.
[[nodiscard]] core::Result<CaseClockedPrescribedSnapshot> snapshot_case_clocked_prescribed_inputs(
    const CaseClockedPrescribedInputs&, aero::detail::UniformFlowWorkspace&,
    aero::detail::pchip::CurveWorkspace&, const CaseClockedPrescribedLimits&, core::ResourcePlan&,
    const std::stop_token& = {}, core::FailureDetails = {}) noexcept;

/// Requalify the owned clock and all input roles before returning a new prepared owner.
[[nodiscard]] core::Result<CaseClockedPrescribedInputs> restore_case_clocked_prescribed_inputs(
    const CaseClockedPrescribedSnapshot&, const CaseClockedPrescribedInputs& current,
    aero::detail::UniformFlowWorkspace&, aero::detail::pchip::CurveWorkspace&,
    const CaseClockedPrescribedLimits&, core::ResourcePlan&, const std::stop_token& = {},
    core::FailureDetails = {}) noexcept;

[[nodiscard]] core::Result<CaseClockedPrescribedSample> evaluate_case_clocked_prescribed_inputs(
    const CaseClockedPrescribedInputs&, const CaseClockedPrescribedInputs& current,
    CaseFlowClockQuery, const std::array<aero::detail::pchip::RationalView, 3>& position,
    const CaseKnownFlowProjection&, const std::optional<CaseFlowProjectionRequest>& wake,
    aero::detail::pchip::JetOrder motion_order, const CaseMotionProjection&,
    aero::detail::UniformFlowWorkspace&, aero::detail::pchip::CurveWorkspace&,
    const CaseClockedPrescribedLimits&, core::ResourcePlan&, const std::stop_token& = {},
    core::FailureDetails = {}) noexcept;

/// Bind an actual attachment trial to the exact time and side of a checked clock node.
[[nodiscard]] core::Result<PrescribedAeroTrial> evaluate_case_clocked_prescribed_attachment(
    const CaseClockedPrescribedInputs&, const CaseClockedPrescribedInputs& current,
    CaseFlowClockQuery, const PrescribedAeroReference&, const PrescribedAeroProjection&,
    aero::detail::pchip::CurveWorkspace&, aero::detail::GeometryWorkspace&,
    aero::detail::GlobalWorkspace&, const CaseFlowClockLimits&, const PrescribedAeroLimits&,
    core::ResourcePlan&, const std::stop_token& = {}, core::FailureDetails = {}) noexcept;

} // namespace uvlas::coupling::detail
