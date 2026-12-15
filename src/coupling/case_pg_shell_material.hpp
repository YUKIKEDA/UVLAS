#pragma once

#include <uvlas/io/si_case.hpp>
#include <uvlas/numerics/storage.hpp>
#include <uvlas/structure/pg_shell_material.hpp>

namespace uvlas::coupling::detail {

class CasePgMaterialPatch;
class CaseStaticPgPointPatch;
class PgAeroTrial;
struct CheckpointPreparedHashLimits;

struct CasePgShellLayer {
    core::LayerId id{0};
    std::uint64_t material_id{};
    structure::ExactRational lower, upper;
    std::size_t law{};
};

/// Fixed coordinates of one reference point. Material and Cartesian
/// coordinates are SI lengths and use the same exact radical sqrt(g).
struct CasePgMaterialCoordinates {
    const std::array<structure::ExactRational, 3>& chart; ///< s, t, zeta.
    const structure::PgReferenceVector& material_metres;
    const structure::PgReferenceVector& world_reference_metres;
    const structure::ExactRational& g;
    bool has_material_metres = true;
};

struct CasePgInitialGreenValue {
    core::LayerId layer;
    structure::ExactRational g;
    std::array<structure::PgReferenceScalar, 6> mandel;
    std::array<structure::ExactRational, 6> declared_error;
    structure::PgReferenceCallInfo work;

    [[nodiscard]] structure::PgInitialGreenEnclosure enclosure() const& noexcept {
        return {g, mandel, declared_error};
    }
    [[nodiscard]] structure::PgInitialGreenEnclosure enclosure() const&& = delete;
};

struct CasePgProjectedAxisValue {
    structure::PgReferenceVector direction;
    std::array<structure::ExactRational, 3> direction_error;
    structure::PgMaterialEnclosure cosine, sine;
};

struct CasePgExplicitAxisValue {
    std::array<structure::PgReferenceScalar, 9> columns;
};

struct CasePgAxisValue {
    core::LayerId layer;
    std::variant<CasePgProjectedAxisValue, CasePgExplicitAxisValue> value;
    structure::PgReferenceCallInfo work;

    [[nodiscard]] structure::PgShellPointAxes axes() const& noexcept;
    [[nodiscard]] structure::PgShellPointAxes axes() const&& = delete;
};

/// Own the layer intervals and reusable normalized laws for a qualified Case
/// shell. Fields of the reference axis and initial strain still belong to the
/// typed original Case. Retrieve them only against the same source identity.
class CasePgShellMaterials {
public:
    CasePgShellMaterials(CasePgShellMaterials&&) noexcept = default;
    CasePgShellMaterials& operator=(CasePgShellMaterials&&) noexcept = default;
    CasePgShellMaterials(const CasePgShellMaterials&) = delete;
    CasePgShellMaterials& operator=(const CasePgShellMaterials&) = delete;

    [[nodiscard]] static core::Result<CasePgShellMaterials>
    prepare(const io::SiCase&, std::uint64_t shell_id, const structure::PgReferenceLimits&,
            core::ResourcePlan&) noexcept;

    [[nodiscard]] std::span<const CasePgShellLayer> layers() const& noexcept {
        return layers_.values();
    }
    [[nodiscard]] std::span<const CasePgShellLayer> layers() const&& = delete;
    [[nodiscard]] std::size_t law_count() const noexcept {
        return layers_.size() == 0 ? 0 : law_count_;
    }
    [[nodiscard]] structure::PgReferenceCallInfo call_info() const noexcept {
        return work_;
    }
    [[nodiscard]] core::Result<std::reference_wrapper<const structure::PgShellElasticLaw>>
    law_for(core::Index layer) const& noexcept;
    [[nodiscard]] core::Result<std::reference_wrapper<const structure::PgShellElasticLaw>>
        law_for(core::Index) const&& = delete;
    [[nodiscard]] core::Result<io::schema::Layer> source_layer(const io::SiCase&,
                                                               core::Index layer) const noexcept;
    [[nodiscard]] core::Result<io::schema::Layer> source_layer(const io::SiCase&&,
                                                               core::Index) const = delete;

    /// Evaluate the fixed initial field for this selected layer. At a shared
    /// interface, the caller selects the layer for the requested physical side.
    [[nodiscard]] core::Result<CasePgInitialGreenValue>
    sample_initial_green(const io::SiCase&, core::Index layer, const CasePgMaterialCoordinates&,
                         const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

    [[nodiscard]] core::Result<CasePgAxisValue> sample_axes(const io::SiCase&, core::Index layer,
                                                            const CasePgMaterialCoordinates&,
                                                            const structure::PgReferenceLimits&,
                                                            core::ResourcePlan&) const noexcept;

private:
    friend class CasePgShellVolume;
    friend class CaseFlatCheckpointGroups;

    /// Complete material input of the qualified single-shell flat static route.
    [[nodiscard]] core::Result<io::SourceDigest>
    checkpoint_flat_static_material_digest(const io::SiCase&, CheckpointPreparedHashLimits,
                                           const structure::PgReferenceLimits&, core::ResourcePlan&,
                                           core::Operation) const noexcept;

    using Laws = core::PlannedBuffer<std::optional<structure::PgShellElasticLaw>>;
    CasePgShellMaterials(io::SchemaIdentity, core::Index shell,
                         core::PlannedBuffer<CasePgShellLayer>&&, Laws&&, std::size_t law_count,
                         structure::PgReferenceCallInfo) noexcept;

    io::SchemaIdentity source_;
    core::Index shell_;
    core::PlannedBuffer<CasePgShellLayer> layers_;
    Laws laws_;
    std::size_t law_count_;
    structure::PgReferenceCallInfo work_;
};

struct CasePgInterfacePoint {
    CasePgInterfacePoint(core::Index face, core::LayerId lower, core::LayerId upper,
                         const structure::ExactRational& chart_u,
                         const structure::ExactRational& chart_v) noexcept
        : triangle(face), lower_layer(lower), upper_layer(upper), u(chart_u), v(chart_v) {}

    core::Index triangle;
    core::LayerId lower_layer, upper_layer;
    const structure::ExactRational& u;
    const structure::ExactRational& v;
};

struct CasePgLayerStress {
    core::LayerId layer;
    core::Index face;
    structure::PgPartitionFaceSide outward;
    structure::ExactRational zeta, g;
    structure::PgReferenceVector reference_position_metres;
    structure::PgReferenceVector outward_area_vector_metres_squared;
    structure::PgShellCartesianEnclosure current_position_metres;
    structure::PgShellMaterialPointResponse stress;
};

struct CasePgVolumeStress {
    structure::PgPreparedPatchIdentity patch;
    core::LayerId layer;
    structure::PgReferenceVector reference_position_metres;
    structure::PgShellCartesianEnclosure current_position_metres;
    structure::PgShellMaterialPointResponse stress;
    structure::PgReferenceCallInfo work;
};

struct CasePgInterfaceStress {
    structure::PgPreparedPatchIdentity patch;
    CasePgLayerStress lower, upper;
    structure::PgReferenceCallInfo work;
};

/// A finite-rule shell mass with the Case and Shell supplying the densities.
class CasePgShellMassMatrix {
public:
    [[nodiscard]] io::SchemaIdentity source() const noexcept {
        return source_;
    }
    [[nodiscard]] numerics::PatchId shell() const noexcept {
        return shell_;
    }
    [[nodiscard]] const structure::PgShellMassMatrix& assembled() const& noexcept {
        return assembled_;
    }
    [[nodiscard]] const structure::PgShellMassMatrix& assembled() const&& = delete;

private:
    friend class CasePgShellVolume;
    CasePgShellMassMatrix(io::SchemaIdentity source, numerics::PatchId shell,
                          structure::PgShellMassMatrix&& assembled) noexcept
        : source_(source), shell_(shell), assembled_(std::move(assembled)) {}

    io::SchemaIdentity source_;
    numerics::PatchId shell_;
    structure::PgShellMassMatrix assembled_;
};

/// Own the rule and sampled fixed Case fields for one authenticated shell.
class CasePgShellVolume {
public:
    /// Every field coordinate comes from the owning reference point and frame.
    [[nodiscard]] static core::Result<CasePgShellVolume>
    prepare(const io::SiCase&, const CasePgMaterialPatch&,
            std::span<const structure::PgOwnedDiscreteVolumePoint>,
            const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

    [[nodiscard]] core::Result<structure::PgShellElasticVolumeAction>
    elastic(const CasePgMaterialPatch&, const structure::PgShellPatchState&,
            const std::optional<structure::PgShellPatchDirection>&,
            const structure::PgShellVolumeResolution&, const structure::PgReferenceLimits&,
            core::ResourcePlan&) const noexcept;

    /// Evaluate internal force on the original words actually used by the bare J1 trial.
    [[nodiscard]] core::Result<structure::PgShellElasticVolumeAction>
    elastic_from_trial(const CasePgMaterialPatch&, const PgAeroTrial&,
                       const structure::PgShellVolumeResolution&,
                       const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

    /// Evaluate objective material viscosity using the actual J1 trial q and v.
    [[nodiscard]] core::Result<structure::PgShellViscousVolumeAction>
    viscous_from_trial(const io::SiCase&, const CasePgMaterialPatch&, const PgAeroTrial&,
                       const structure::PgShellViscousVolumeResolution&,
                       const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

    /// Use the Case's SI layer densities and the separately selected mass rule.
    [[nodiscard]] core::Result<structure::PgShellMassVolumeAction>
    mass(const CasePgMaterialPatch&, std::span<const structure::PgOwnedDiscreteVolumePoint>,
         const structure::PgShellPatchDirection&, const structure::PgShellMassResolution&,
         const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

    /// Read a common positive density for the authenticated Case layers.
    [[nodiscard]] core::Result<structure::ExactRational>
    common_density(const CasePgMaterialPatch&, const structure::PgReferenceLimits&,
                   core::ResourcePlan&) const noexcept;

    /// Assemble the original scalar mass coefficients from the selected SI mass rule.
    [[nodiscard]] core::Result<CasePgShellMassMatrix>
    mass_matrix(const CasePgMaterialPatch&, std::span<const structure::PgOwnedDiscreteVolumePoint>,
                const structure::PgShellMassMatrixResolution&, const structure::PgReferenceLimits&,
                core::ResourcePlan&) const noexcept;

    /// Return the selected layer's elastic stresses at an interior reference volume point.
    [[nodiscard]] core::Result<CasePgVolumeStress>
    recover_volume_point(const io::SiCase&, const CaseStaticPgPointPatch&,
                         const structure::PgShellPatchState&, core::LayerId,
                         const structure::PgReferenceVolumePoint&,
                         const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

    /// Return elastic stresses on the two physical sides of a named interface.
    [[nodiscard]] core::Result<CasePgInterfaceStress>
    recover_interface(const io::SiCase&, const CaseStaticPgPointPatch&,
                      const structure::PgShellPatchState&, const CasePgInterfacePoint&,
                      const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

private:
    struct Sample {
        structure::PgOwnedDiscreteVolumePoint quadrature;
        core::Index layer{};
        std::optional<CasePgInitialGreenValue> initial;
        std::optional<CasePgAxisValue> axes;
    };
    CasePgShellVolume(io::SchemaIdentity, structure::PgPreparedPatchIdentity, std::uint64_t,
                      CasePgShellMaterials&&, core::PlannedBuffer<Sample>&&) noexcept;
    [[nodiscard]] const structure::PgPreparedPatch& checked_patch(const CasePgMaterialPatch&) const;
    [[nodiscard]] std::uint64_t retained_slots() const;

    io::SchemaIdentity source_;
    structure::PgPreparedPatchIdentity patch_;
    std::uint64_t shell_;
    CasePgShellMaterials materials_;
    core::PlannedBuffer<Sample> samples_;
};

} // namespace uvlas::coupling::detail
