#pragma once
#include "io/external_json.hpp"
#include "numeric/owned_array.hpp"

#include <algorithm>
#include <utility>

namespace uvlas::io::mesh_detail {
using U = std::uint64_t;
using Size = std::size_t;
using Text = std::string_view;
using numeric::Code;
inline void valid(bool value) {
    if (!value)
        throw Code::InvalidInput;
}
inline void admit(bool value) {
    if (!value)
        throw Code::ResourceExceeded;
}
inline void supported(bool value) {
    if (!value)
        throw Code::Unsupported;
}
class Plan {
    DocumentBudget& memory_;
    U work_;
    std::stop_token cancel_;

public:
    Plan(DocumentBudget& memory, U work, std::stop_token cancel)
        : memory_(memory), work_(work), cancel_(cancel) {
        step(0);
    }
    void step(U amount = 1) {
        if (cancel_.stop_requested())
            throw Code::Cancelled;
        admit(amount <= work_);
        work_ -= amount;
    }
    template <class T>
    void reserve(const numeric::Array<T>& target, U n) {
        admit(n <= target.max_size() && memory_.charged <= memory_.capacity &&
              n <= (memory_.capacity - memory_.charged) / sizeof(T));
        memory_.charged += n * sizeof(T);
    }
    template <class List, class Key, class Projection>
    auto find(const List& list, Key key, Projection project) {
        auto it = std::lower_bound(list.begin(), list.end(), key, [&](auto& item, Key value) {
            step();
            return project(item) < value;
        });
        valid(it != list.end() && project(*it) == key);
        return it;
    }
};
template <class T, class Issue, class F>
numeric::Result<T> guarded(SourceId source, std::optional<Issue>& issue, F&& execute) noexcept try {
    auto& slot = issue.emplace();
    slot.source = source;
    auto result = execute(slot);
    issue.reset();
    return result;
} catch (Code code) {
    return std::unexpected(numeric::Failure{code, "PrepareModel"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{Code::ResourceExceeded, "PrepareModel"});
} catch (...) {
    return std::unexpected(numeric::Failure{Code::InvalidInput, "PrepareModel"});
}
} // namespace uvlas::io::mesh_detail
