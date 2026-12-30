#pragma once
#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <limits>
#include <memory>
#include <type_traits>

namespace uvlas::numeric {
// Additional admission for a single-threaded execution. A limb buffer may
// survive its run or be destroyed on another thread. Store an epoch, never
// a pointer to a stack object. Foreign releases cannot fund this execution.
class LimbBudget {
    template <class>
    friend struct LimbAllocator;
    static inline thread_local LimbBudget* current_{};
    static inline std::atomic<std::uint64_t> next_{1};
    std::uint64_t epoch_, cap_, held_{}, peak_{}, forecast_{};
    bool denied_{};

public:
    explicit LimbBudget(std::uint64_t cap)
        : epoch_(next_.load(std::memory_order_relaxed)), cap_(cap) {
        if (current_)
            throw std::bad_alloc{};
        for (;;) {
            if (epoch_ == std::numeric_limits<std::uint64_t>::max())
                throw std::bad_alloc{};
            if (next_.compare_exchange_weak(epoch_, epoch_ + 1, std::memory_order_relaxed))
                break;
        }
        current_ = this;
    }
    LimbBudget(const LimbBudget&) = delete;
    LimbBudget& operator=(const LimbBudget&) = delete;
    ~LimbBudget() {
        current_ = nullptr;
    }
    // Existing exact operands owned by the checked input remain live for
    // this entire invocation. They are released by their owner, not here.
    void borrow(std::uint64_t bytes) {
        if (!admit(bytes))
            throw std::bad_alloc{};
        held_ += bytes;
        peak_ = std::max(peak_, held_);
    }
    // A separate backend may forecast a whole operation, including its
    // own limb requests. Compare against the live set at the boundary.
    [[nodiscard]] static bool admit(std::uint64_t extra) noexcept {
        auto* scope = current_;
        if (!scope)
            return true;
        if (extra > scope->cap_ - scope->held_) {
            scope->denied_ = true;
            return false;
        }
        scope->forecast_ = std::max(scope->forecast_, scope->held_ + extra);
        return true;
    }
    [[nodiscard]] std::uint64_t forecast() const noexcept {
        return std::max(forecast_, peak_);
    }
    [[nodiscard]] std::uint64_t peak() const noexcept {
        return peak_;
    }
    [[nodiscard]] std::uint64_t held() const noexcept {
        return held_;
    }
    [[nodiscard]] bool denied() const noexcept {
        return denied_;
    }
};

template <class T>
struct LimbAllocator {
    using value_type = T;
    LimbAllocator() = default;
    template <class U>
    LimbAllocator(const LimbAllocator<U>&) noexcept {}
    template <class U>
    bool operator==(const LimbAllocator<U>&) const noexcept {
        return true;
    }
    [[nodiscard]] T* allocate(std::size_t n) {
        static_assert(std::is_unsigned_v<T> && sizeof(T) == sizeof(std::uint64_t));
        auto* scope = LimbBudget::current_;
        if (n >= std::numeric_limits<std::size_t>::max() / sizeof(T) ||
            (scope && n + 1 > (scope->cap_ - scope->held_) / sizeof(T))) {
            if (scope)
                scope->denied_ = true;
            throw std::bad_alloc{};
        }
        // Boost has already rounded its request up to the growth capacity.
        // It releases the old buffer only after this new one is populated.
        T* p = std::allocator<T>{}.allocate(n + 1);
        std::construct_at(p, scope ? scope->epoch_ : 0);
        if (scope) {
            scope->held_ += (n + 1) * sizeof(T);
            scope->peak_ = std::max(scope->peak_, scope->held_);
        }
        return p + 1;
    }
    void deallocate(T* p, std::size_t n) noexcept {
        auto* scope = LimbBudget::current_;
        const auto epoch = p[-1];
        std::allocator<T>{}.deallocate(p - 1, n + 1);
        if (scope && epoch == scope->epoch_)
            scope->held_ -= (n + 1) * sizeof(T);
    }
};
using ExactBackend =
    boost::multiprecision::cpp_int_backend<0, 0, boost::multiprecision::signed_magnitude,
                                           boost::multiprecision::unchecked,
                                           LimbAllocator<boost::multiprecision::limb_type>>;
using ExactInteger = boost::multiprecision::number<ExactBackend>;
using ExactRational =
    boost::multiprecision::number<boost::multiprecision::rational_adaptor<ExactBackend>>;
} // namespace uvlas::numeric
