#pragma once

#include "structure/beam_reference_log.hpp"

#include <cstdint>
#include <functional>
#include <optional>
#include <uvlas/io/si_case.hpp>

namespace uvlas::coupling::detail {

class CaseNastranReferenceInputs;

enum class CaseBeamSectionKind : std::uint8_t { Matrix, Circle, Rectangle };

struct CaseBeamReferenceEndpoint {
    structure::detail::BeamMatrix3 rotation;
    structure::detail::BeamVector origin_metres;
};

/// Read and qualify an endpoint or relative frame within a partition entry.
[[nodiscard]] CaseBeamReferenceEndpoint
case_beam_read_frame(const io::SiCase&, const io::schema::Frame&, const structure::ExactRational&,
                     structure::detail::ReferenceArithmetic&);

using CaseBeamLoadList = decltype(io::schema::Beam::loads);
using CaseBeamLoad = decltype(std::declval<CaseBeamLoadList>().at(0)->record());

/// Analysis gravity applies to each member. Other Analysis loads name their owner explicitly.
[[nodiscard]] CaseBeamLoadList case_beam_analysis_loads(const io::schema::Case&);
[[nodiscard]] bool case_beam_receives_analysis_load(const CaseBeamLoad&, std::uint64_t beam);
[[nodiscard]] bool case_beam_matches_target(const io::schema::Target&, std::uint64_t beam) noexcept;

/// Exact Case-owned input for reference Log and constitutive preparation.
struct CaseBeamReferenceData {
    std::array<CaseBeamReferenceEndpoint, 2> endpoints;
    structure::ExactRational material_length_metres, arc_scale, residual_energy_per_metre;
    structure::detail::BeamSectionData section;
    std::array<structure::ExactRational, 6> initial_strain;
    structure::detail::BeamMatrix viscosity;
    core::PlannedBuffer<char> declared_section_source;
    io::SchemaIdentity case_source;
    std::uint64_t beam{}, applicable_load_count{};
    CaseBeamSectionKind section_kind{};
    structure::detail::BeamSectionSymmetry section_symmetry_policy{};
    bool has_case_masses{};
    structure::PgReferenceCallInfo work;
};

/// One Case fixed-support declaration on a beam endpoint. Components are
/// retained in declaration order and use world translation then rotation Log.
struct CaseBeamFixedSupportSelection {
    std::uint64_t support{};
    std::array<std::uint8_t, 6> components{};
    std::uint8_t endpoint{}, size{};
    bool rotation{};
};

/// Validate the Case target, endpoint and supported fixed motion before
/// either structural member prepares its original rows.
[[nodiscard]] CaseBeamFixedSupportSelection
case_beam_fixed_support_selection(const io::SiCase&, const io::schema::SupportConstraint&,
                                  const CaseBeamReferenceData&,
                                  structure::detail::ReferenceArithmetic&);

class CaseBeamReference {
public:
    CaseBeamReference(CaseBeamReference&&) noexcept = default;
    CaseBeamReference& operator=(CaseBeamReference&&) noexcept = default;
    CaseBeamReference(const CaseBeamReference&) = delete;
    CaseBeamReference& operator=(const CaseBeamReference&) = delete;

    [[nodiscard]] core::Result<std::reference_wrapper<const CaseBeamReferenceData>>
    view() const& noexcept;
    [[nodiscard]] core::Result<std::reference_wrapper<const CaseBeamReferenceData>>
    view() const&& = delete;

private:
    explicit CaseBeamReference(
        core::PlannedBuffer<std::optional<CaseBeamReferenceData>> data) noexcept
        : data_(std::move(data)) {}
    friend core::Result<CaseBeamReference>
    prepare_case_beam_reference_input(const io::SiCase&, std::uint64_t,
                                      structure::detail::BeamSectionSymmetry,
                                      const structure::PgReferenceLimits&, core::ResourcePlan&,
                                      const CaseNastranReferenceInputs*) noexcept;
    core::PlannedBuffer<std::optional<CaseBeamReferenceData>> data_;
};

/// With imported inputs, require one matching authenticated CBEAM before returning a member.
[[nodiscard]] core::Result<CaseBeamReference>
prepare_case_beam_reference_input(const io::SiCase&, std::uint64_t beam,
                                  structure::detail::BeamSectionSymmetry,
                                  const structure::PgReferenceLimits&, core::ResourcePlan&,
                                  const CaseNastranReferenceInputs* imported = nullptr) noexcept;

[[nodiscard]] core::Result<structure::detail::BeamReferenceLog>
qualify_case_beam_reference_log(const CaseBeamReference&,
                                const structure::detail::BeamLogPrecision&,
                                const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
