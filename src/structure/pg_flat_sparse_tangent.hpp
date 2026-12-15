#pragma once

#include "pg_flat_elastic_action.hpp"
#include "pg_flat_reduction.hpp"

namespace uvlas::structure::detail {

/// Owns a symmetric original stiffness center and its entrywise error bound.
/// Each append merges one verified, sorted element triangle; a failed merge
/// leaves all previous entries available.
class PgFlatSparseTangent final : public PgFlatOriginalTangent {
public:
    PgFlatSparseTangent(PgFlatSparseTangent&& other) noexcept
        : chart_(other.chart_),
          triples_(std::exchange(other.triples_, -1)),
          maximum_entries_(other.maximum_entries_),
          entries_(std::move(other.entries_)),
          staging_(std::move(other.staging_)),
          used_(std::exchange(other.used_, 0)),
          entry_radius_(std::move(other.entry_radius_)) {
        transfer_origin(other);
    }

    ~PgFlatSparseTangent() override {
        detach();
    }

    PgFlatSparseTangent& operator=(PgFlatSparseTangent&& other) noexcept {
        if (this != &other) {
            detach();
            transfer_origin(other);
            chart_ = other.chart_;
            triples_ = std::exchange(other.triples_, -1);
            maximum_entries_ = other.maximum_entries_;
            entries_ = std::move(other.entries_);
            staging_ = std::move(other.staging_);
            used_ = std::exchange(other.used_, 0);
            entry_radius_ = std::move(other.entry_radius_);
        }
        return *this;
    }

    [[nodiscard]] static core::Result<PgFlatSparseTangent> prepare(PgSparseChartIdentity,
                                                                   core::Index original_triples,
                                                                   std::uint64_t maximum_entries,
                                                                   core::ResourcePlan&) noexcept;

    /// Place an element triangle at first_triple in the full chart. Element
    /// entries are unique, sorted (column,row), nonzero and wholly upper.
    [[nodiscard]] core::Result<PgReferenceCallInfo>
    append(core::Index first_triple, core::Index patch_triples,
           std::span<const PgFlatNativeStiffnessEntry>, const PgReferenceLimits&,
           core::ResourcePlan&, const ExactRational& entry_radius = {}) noexcept;

    // Only the most recently issued first-volume buffer may return to its
    // solve. A growing or multi-patch merge can replace it independently.
    class Workspace {
    public:
        explicit Workspace(core::ResourcePlan& plan) noexcept : plan_(plan) {}
        Workspace(const Workspace&) = delete;
        Workspace& operator=(const Workspace&) = delete;
        Workspace(Workspace&&) = delete;
        Workspace& operator=(Workspace&&) = delete;
        ~Workspace() {
            revoke();
        }

        // Consume only the current matrix. Unrelated owners remain untouched.
        void retire(PgFlatSparseTangent&) noexcept;

    private:
        friend class PgFlatSparseTangent;
        core::ResourcePlan& plan_;
        void revoke() noexcept;
        const PgFlatSparseTangent* issued_{};
        core::PlannedBuffer<PgFlatNativeStiffnessEntry> spare_;
    };

    /// Install the first triangle by moving coefficients out of the caller's scratch.
    /// A full patch can consume later scratch inputs (used becomes zero)
    /// even on arithmetic failure. Only success changes the published matrix.
    [[nodiscard]] core::Result<PgReferenceCallInfo>
    append_owned(core::Index first_triple, core::Index patch_triples,
                 PgFlatNativeStiffnessTriangle&, const PgReferenceLimits&, core::ResourcePlan&,
                 Workspace* = nullptr) noexcept;

    [[nodiscard]] std::span<const PgFlatNativeStiffnessEntry> entries() const& noexcept {
        return entries_.values().first(used_);
    }
    [[nodiscard]] std::span<const PgFlatNativeStiffnessEntry> entries() const&& = delete;

    [[nodiscard]] std::uint64_t retained_rational_slots() const noexcept {
        return std::uint64_t{1} + entries_.size() + staging_.size();
    }

    /// External limb payload of both buffers while neither one is modified.
    [[nodiscard]] core::Result<std::uint64_t> frozen_payload() const noexcept;

    [[nodiscard]] const ExactRational* absolute_entry_radius() const noexcept override {
        return &entry_radius_;
    }

    [[nodiscard]] core::Result<core::PlannedBuffer<PgCartesianExactPosition>>
    apply(PgSparseChartInput, const PgReferenceLimits&,
          core::ResourcePlan&) const noexcept override;

private:
    [[nodiscard]] std::span<const PgFlatNativeStiffnessEntry>
    exact_pattern(PgSparseChartIdentity chart, std::size_t triples) const noexcept override {
        if (chart != chart_ || !std::cmp_equal(triples, triples_) || entry_radius_.sign() != 0)
            return {};
        return entries();
    }

    [[nodiscard]] std::uint64_t column_rationals() const noexcept override {
        // One denominator and one integer pair per native Cartesian component.
        return triples_ > 0 ? static_cast<std::uint64_t>(triples_) * 3 + 1 : 0;
    }
    [[nodiscard]] core::Result<core::PlannedBuffer<PgCartesianExactPosition>>
    apply_column(PgSparseChartInput, const PgReferenceLimits&, core::ResourcePlan&,
                 PgFlatColumnScratch*) const noexcept override;

    using Entries = core::PlannedBuffer<PgFlatNativeStiffnessEntry>;
    PgFlatSparseTangent(PgSparseChartIdentity chart, core::Index triples,
                        std::uint64_t maximum_entries) noexcept
        : chart_(chart), triples_(triples), maximum_entries_(maximum_entries) {}

    // The workspace never borrows coefficient storage. Both lifetimes may
    // end first, and publication may move a matrix through several owners.
    void detach() noexcept;
    void transfer_origin(PgFlatSparseTangent&) noexcept;
    mutable Workspace* origin_{};
    PgSparseChartIdentity chart_;
    core::Index triples_;
    std::uint64_t maximum_entries_ = 0;
    Entries entries_, staging_;
    std::size_t used_ = 0;
    ExactRational entry_radius_;
};

} // namespace uvlas::structure::detail
