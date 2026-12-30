#pragma once
#include <cstdint>
#include <limits>
#include <memory>
#include <type_traits>
#include <vector>

namespace uvlas::numeric {
// Cumulative payload of successful array requests for one serial invocation.
// Storage can outlive this scope. Releases never access or credit any scope.
class ArrayBudget {
    static inline thread_local ArrayBudget* active_{};
    std::uint64_t limit_, charged_;
    bool denied_{};

public:
    explicit ArrayBudget(std::uint64_t limit, std::uint64_t initial = 0)
        : limit_(limit), charged_(initial) {
        if (active_ || initial > limit)
            throw std::bad_alloc{};
        active_ = this;
    }
    ArrayBudget(const ArrayBudget&) = delete;
    ArrayBudget& operator=(const ArrayBudget&) = delete;
    ~ArrayBudget() {
        active_ = nullptr;
    }
    [[nodiscard]] static std::uint64_t used() noexcept {
        return active_ ? active_->charged_ : 0;
    }
    [[nodiscard]] bool denied() const noexcept {
        return denied_;
    }

    // Hold the request during construction. If it throws, keep any successful
    // nested requests charged even after their storage has been released.
    template <class T, class Allocate>
    static auto request(std::size_t n, Allocate allocate) {
        auto* scope = active_;
        if (n > std::numeric_limits<std::size_t>::max() / sizeof(T) ||
            (scope && n > (scope->limit_ - scope->charged_) / sizeof(T))) {
            if (scope)
                scope->denied_ = true;
            throw std::bad_alloc{};
        }
        if (!scope)
            return allocate(n);
        const auto bytes = n * sizeof(T);
        scope->charged_ += bytes;
        try {
            return allocate(n);
        } catch (...) {
            scope->charged_ -= bytes;
            throw;
        }
    }
};

// A rebound allocator can serve implementation metadata (e.g. MSVC debug
// iterator proxies). Only the element storage is an owned payload.
template <class T, class Element = T>
struct ArrayAllocator {
    using value_type = T;
    template <class U>
    struct rebind {
        using other = ArrayAllocator<U, Element>;
    };
    ArrayAllocator() noexcept = default;
    template <class U>
    ArrayAllocator(const ArrayAllocator<U, Element>&) noexcept {}
    [[nodiscard]] T* allocate(std::size_t n) {
        if constexpr (std::is_same_v<T, Element>)
            return ArrayBudget::request<T>(
                n, [](std::size_t count) { return std::allocator<T>{}.allocate(count); });
        else
            return std::allocator<T>{}.allocate(n);
    }
    void deallocate(T* p, std::size_t n) noexcept {
        std::allocator<T>{}.deallocate(p, n);
    }
    template <class U>
    bool operator==(const ArrayAllocator<U, Element>&) const noexcept {
        return true;
    }
};
template <class T>
using Array = std::vector<T, ArrayAllocator<T>>;
template <class T>
[[nodiscard]] auto owned_array(std::size_t n) {
    return ArrayBudget::request<T>(n,
                                   [](std::size_t count) { return std::make_unique<T[]>(count); });
}
} // namespace uvlas::numeric
