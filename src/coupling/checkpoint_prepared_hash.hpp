#pragma once

#include "aero/p1_interval_private.hpp"
#include "aero/pchip_rational_slots.hpp"
#include "io/si_exact_words.hpp"
#include "io/source_digest.hpp"

#include <array>
#include <limits>
#include <uvlas/structure/exact_polynomial.hpp>

namespace uvlas::coupling::detail {

struct CheckpointPreparedHashLimits {
    std::uint64_t maximum_integer_words;
    std::uint64_t maximum_work;
};

/// Bounded exact decimal framing and SHA-256 for versioned prepared inputs.
class CheckpointPreparedHash {
public:
    CheckpointPreparedHash(std::string_view domain, core::ResourcePlan& plan,
                           core::Operation operation, const std::stop_token& stop,
                           CheckpointPreparedHashLimits limits)
        : work_{0, limits.maximum_work, stop}, plan_(plan), operation_(operation) {
        work_.step();
        constexpr auto max_digits =
            static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max());
        if (limits.maximum_integer_words == 0 ||
            limits.maximum_integer_words > (max_digits - 1) / 10) {
            reject(core::FailureCode::ResourceExceeded);
        }
        words_ = take(plan_.allocate<std::uint32_t>(
                          static_cast<core::Index>(limits.maximum_integer_words), operation),
                      operation);
        digits_ =
            take(plan_.allocate<char>(
                     static_cast<core::Index>(limits.maximum_integer_words * 10 + 1), operation),
                 operation);
        bytes(std::as_bytes(std::span{domain}));
    }

    void bytes(std::span<const std::byte> value) {
        work_.step();
        hash_.update(value.data(), value.size());
    }

    void word(std::uint64_t value) {
        std::array<std::byte, 8> data{};
        for (auto& octet : data) {
            octet = static_cast<std::byte>(value & 255U);
            value >>= 8U;
        }
        bytes(data);
    }

    void rational(aero::detail::pchip::RationalView value) {
        decimal(value.numerator, value.sign < 0);
        decimal(value.denominator, false);
    }

    void rational(const structure::ExactRational& value) {
        const auto fits = [&](std::uint64_t bits) {
            return bits / 32 + static_cast<std::uint64_t>(bits % 32 != 0) <= words_.size();
        };
        if (!fits(value.numerator_bits()) || !fits(value.denominator_bits())) {
            reject(core::FailureCode::ResourceExceeded);
        }
        const auto stored =
            take(io::detail::copy_rational_words(value, plan_, work_.stop), operation_);
        const auto view = stored.view();
        rational(aero::detail::pchip::RationalView{view.sign, view.numerator, view.denominator});
    }

    [[nodiscard]] io::SourceDigest finish() noexcept {
        return io::detail::finish_source_digest(hash_);
    }

private:
    template <class T>
    T take(core::Result<T> result, core::Operation operation) {
        if (!result) {
            throw core::Failure{result.error().code, operation, result.error().details};
        }
        return std::move(*result);
    }

    [[noreturn]] void reject(core::FailureCode code) const {
        throw core::Failure{code, operation_};
    }

    void decimal(std::span<const std::uint32_t> magnitude, bool negative) {
        work_.step();
        if (magnitude.size() > words_.size()) {
            reject(core::FailureCode::ResourceExceeded);
        }
        auto limbs = words_.values().first(magnitude.size());
        for (std::size_t i = 0; i < limbs.size(); ++i) {
            work_.step();
            limbs[i] = magnitude[i];
        }
        auto digits = digits_.values();
        auto cursor = digits.size();
        do {
            std::uint64_t carry = 0;
            for (std::size_t i = limbs.size(); i > 0; --i) {
                work_.step();
                const auto dividend = (carry << 32U) | limbs[i - 1];
                limbs[i - 1] = static_cast<std::uint32_t>(dividend / 10);
                carry = dividend % 10;
            }
            if (!limbs.empty() && limbs.back() == 0) {
                limbs = limbs.first(limbs.size() - 1);
            }
            digits[--cursor] = static_cast<char>('0' + carry);
        } while (!limbs.empty());
        if (negative) {
            digits[--cursor] = '-';
        }
        const auto result = digits.subspan(cursor);
        word(result.size());
        bytes(std::as_bytes(result));
    }

    aero::detail::p1::Work work_;
    core::ResourcePlan& plan_;
    core::Operation operation_;
    core::PlannedBuffer<std::uint32_t> words_;
    core::PlannedBuffer<char> digits_;
    boost::hash2::sha2_256 hash_;
};

} // namespace uvlas::coupling::detail
