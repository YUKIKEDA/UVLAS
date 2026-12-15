#pragma once

#include <uvlas/numerics/storage.hpp>

namespace uvlas::numerics::detail {
/// Internal producers relinquish all mutable views on success. Validation
/// precedes every move so a failed transfer leaves all three buffers intact.
struct OwnedCsc {
    /// Copy a canonical pattern and transfer independently computed coefficients.
    [[nodiscard]] static core::Result<SparseReal> with_pattern(const SparseReal& pattern,
                                                               core::PlannedBuffer<double>&& values,
                                                               core::ResourcePlan& plan,
                                                               core::Operation operation) noexcept;

    /// Transfer the populated prefix. Any unused capacity stays charged.
    [[nodiscard]] static core::Result<SparseReal>
    take(std::size_t used, core::Index rows, core::Index columns,
         core::PlannedBuffer<core::Index>&& offsets, core::PlannedBuffer<core::Index>&& indices,
         core::PlannedBuffer<double>&& values, core::Operation operation) noexcept;
};
} // namespace uvlas::numerics::detail
