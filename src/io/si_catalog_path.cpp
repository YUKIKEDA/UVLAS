#include "si_catalog_path.hpp"

#include "si_case_detail.hpp"

#include <algorithm>
#include <limits>

namespace uvlas::io::detail {
core::Result<core::PlannedBuffer<char>> si_catalog_path(const SiCatalog& catalog, std::uint64_t row,
                                                        std::uint64_t max_bytes,
                                                        core::ResourcePlan& plan,
                                                        const std::stop_token& stop) noexcept {
    constexpr auto op = core::Operation::PrepareModel;
    const auto* owner = SiFactory::storage(catalog);
    if (stop.stop_requested())
        return std::unexpected(core::Failure{core::FailureCode::Cancelled, op});
    if (!owner || row >= owner->entries.size() || owner->snapshot.size() != 1)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, op});
    const auto& source = owner->snapshot.values().front();
    const auto leaf = owner->entries.values()[static_cast<std::size_t>(row)].node;
    const auto nodes = owner->nodes.values();
    // Walk twice in reverse order. This avoids a depth-sized stack or
    // temporary strings, and admits exactly the escaped byte count.
    const auto walk = [&](auto emit) -> core::Result<void> {
        auto index = leaf;
        while (index < nodes.size()) {
            if (stop.stop_requested())
                return std::unexpected(core::Failure{core::FailureCode::Cancelled, op});
            const auto& node = nodes[static_cast<std::size_t>(index)];
            if (!node.parent)
                return {};
            if (const auto member = node.parent_member) {
                const auto& key = source.members.values()[static_cast<std::size_t>(*member)].key;
                const std::string_view text{source.text.values().data() + key.offset, key.size};
                for (std::size_t i = text.size(); i > 0; --i) {
                    if (stop.stop_requested())
                        return std::unexpected(core::Failure{core::FailureCode::Cancelled, op});
                    const char ch = text[i - 1];
                    if (ch == '~' || ch == '/') {
                        if (!emit(ch == '~' ? '0' : '1') || !emit('~'))
                            return std::unexpected(
                                core::Failure{core::FailureCode::ResourceExceeded, op});
                    } else if (!emit(ch))
                        return std::unexpected(
                            core::Failure{core::FailureCode::ResourceExceeded, op});
                }
            } else if (const auto element = node.parent_array_index) {
                auto value = *element;
                do {
                    if (!emit(static_cast<char>('0' + value % 10)))
                        return std::unexpected(
                            core::Failure{core::FailureCode::ResourceExceeded, op});
                    value /= 10;
                } while (value);
            } else
                break;
            if (!emit('/'))
                return std::unexpected(core::Failure{core::FailureCode::ResourceExceeded, op});
            index = *node.parent;
        }
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, op});
    };
    const auto limit =
        std::min({max_bytes, plan.remaining_bytes(),
                  static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max())});
    std::uint64_t count = 0;
    const auto measured = walk([&](char) {
        if (count >= limit)
            return false;
        ++count;
        return true;
    });
    if (!measured)
        return std::unexpected(measured.error());
    auto result = plan.allocate<char>(static_cast<core::Index>(count), op);
    if (!result)
        return result;
    const auto copied = walk([&](char ch) {
        if (count == 0)
            return false;
        result->values()[static_cast<std::size_t>(--count)] = ch;
        return true;
    });
    if (!copied)
        return std::unexpected(copied.error());
    return result;
}
} // namespace uvlas::io::detail
