#include "checkpoint_si_requirements.hpp"

#include "../structure/exact_polynomial_detail.hpp"
#include "checkpoint_resume_budget.hpp"
#include "si_case_detail.hpp"
#include "si_catalog_path.hpp"

#include <algorithm>
#include <array>
#include <limits>

namespace uvlas::io::detail {
namespace {
using Code = core::FailureCode;
using Bytes = core::PlannedBuffer<char>;

struct Decimal {
    Bytes storage;
    std::size_t length{};
    [[nodiscard]] std::string_view view() const noexcept {
        return {storage.values().data(), length};
    }
};
struct Row {
    Bytes path;
    SchemaDimension dimensions{{0, 0, 0, 0}};
    std::array<Decimal, 6> integers;
    [[nodiscard]] std::string_view key() const noexcept {
        return {path.values().data(), path.size()};
    }
};

struct Writer {
    CheckpointFingerprintSink& sink;
    void bytes(std::span<const std::byte> value) const {
        if (auto wrote = sink.write(value); !wrote)
            throw wrote.error();
    }
    void word(std::uint64_t value, std::size_t size = 8) const {
        std::array<std::byte, 8> encoded{};
        for (std::size_t i = 0; i < size; ++i) {
            encoded[i] = static_cast<std::byte>(value & 255U);
            value >>= 8;
        }
        bytes(std::span{encoded}.first(size));
    }
    void frame(std::string_view text) const {
        word(text.size());
        bytes(std::as_bytes(std::span{text.data(), text.size()}));
    }
};

core::Result<void> emit_rows(const CheckpointFingerprintRecord& record,
                             CheckpointFingerprintSink& sink) noexcept {
    const auto& rows = *static_cast<const core::PlannedBuffer<Row>*>(record.source);
    try {
        const Writer writer{sink};
        writer.word(rows.size());
        for (const auto& row : rows.values()) {
            writer.frame(row.key());
            for (const auto exponent : row.dimensions.exponents)
                writer.word(static_cast<std::uint16_t>(exponent), 2);
            for (const auto& value : row.integers)
                writer.frame(value.view());
        }
        return {};
    } catch (const core::Failure& error) {
        return std::unexpected(error);
    }
}

template <class T>
T take(core::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}

struct Builder {
    core::ResourcePlan& plan;
    core::Operation operation;
    const std::stop_token& stop;
    std::uint64_t work;
    std::uint64_t remaining;

    void charge(std::uint64_t count) {
        if (stop.stop_requested())
            throw core::Failure{Code::Cancelled, operation};
        if (work < count)
            throw core::Failure{Code::ResourceExceeded, operation};
        work -= count;
    }
    void reserve(std::uint64_t count) {
        if (remaining < count)
            throw core::Failure{Code::ResourceExceeded, operation};
        remaining -= count;
    }

    template <class T>
    [[nodiscard]] core::PlannedBuffer<T> allocate(std::uint64_t count) const {
        if (!std::in_range<core::Index>(count))
            throw core::Failure{Code::ResourceExceeded, operation};
        return take(plan.allocate<T>(static_cast<core::Index>(count), operation));
    }

    // Convert the already reduced nonnegative numerator or positive denominator.
    // Long multiplication by two avoids a second unbudgeted big-integer owner.
    Decimal decimal(const structure::detail::IntegerBackend& raw, std::uint64_t bits) {
        if (raw.sign())
            throw core::Failure{Code::InvalidInput, operation};
        constexpr auto width = std::numeric_limits<boost::multiprecision::limb_type>::digits;
        Decimal result{allocate<char>(std::max(bits, std::uint64_t{1})), 1};
        const auto digits = result.storage.values();
        digits.front() = '0';
        while (bits > 0) {
            charge(result.length);
            --bits;
            auto carry = static_cast<unsigned>((raw.limbs()[bits / width] >> (bits % width)) & 1U);
            for (std::size_t j = 0; j < result.length; ++j) {
                const auto value = 2U * static_cast<unsigned>(digits[j] - '0') + carry;
                digits[j] = static_cast<char>('0' + value % 10U);
                carry = value / 10U;
            }
            if (carry != 0)
                digits[result.length++] = '1';
        }
        std::ranges::reverse(digits.first(result.length));
        reserve(8);
        reserve(result.length);
        return result;
    }
};

} // namespace

core::Result<CheckpointFingerprints> frame_resume_checkpoint_fingerprints(
    const SiCase& prepared,
    std::span<const CheckpointFingerprintGroup, checkpoint_fingerprint_members.size()> input,
    const SiLimits& limits, CheckpointFingerprintLimits caps, core::ResourcePlan& plan,
    core::Operation operation, const std::stop_token& stop) noexcept {
    return core::guard_entry(
        operation, Code::InvalidInput, {}, [&]() -> core::Result<CheckpointFingerprints> {
            try {
                if (stop.stop_requested())
                    throw core::Failure{Code::Cancelled, operation};
                if (limits.stop() != stop)
                    throw core::Failure{Code::InvalidInput, operation};
                const auto* data = SiFactory::storage(prepared);
                if (!data || !data->source)
                    throw core::Failure{Code::StaleGeneration, operation};
                const auto catalog = take(make_si_catalog(*data->source, limits, plan, nullptr));
                const auto count = take(catalog.size());
                const auto max_path = take(limits.get(SiQuota::DiagnosticPathBytes));
                Builder builder{plan, operation, stop, take(limits.get(SiQuota::Work)),
                                caps.maximum_framed_bytes};
                builder.reserve(8);
                auto rows = builder.allocate<Row>(count);
                for (std::size_t i = 0; i < rows.size(); ++i) {
                    builder.charge(1);
                    auto& row = rows.values()[i];
                    row.path = take(si_catalog_path(catalog, i, max_path, plan, stop));
                    builder.reserve(16);
                    builder.reserve(row.path.size());
                    const auto request = si_requirement_view(data->requirements.values()[i],
                                                             data->request_text.values());
                    row.dimensions = request.scale.dimensions;
                    std::size_t index = 0;
                    for (const auto* number :
                         {&request.scale.value, &request.absolute, &request.relative}) {
                        const auto* decimal = std::get_if<SiDecimalInput>(number);
                        using R = structure::ExactRational;
                        const auto value =
                            decimal ? take(R::from_decimal(decimal->token, limits.exact(), plan))
                                    : take(R::from_integer_pair(
                                          std::get<SiRationalInput>(*number).numerator,
                                          std::get<SiRationalInput>(*number).denominator,
                                          limits.exact(), plan));
                        const auto& ratio = structure::detail::ExactFactory::value(value).backend();
                        row.integers[index++] =
                            builder.decimal(ratio.num(), value.numerator_bits());
                        row.integers[index++] =
                            builder.decimal(ratio.denom(), value.denominator_bits());
                    }
                }
                std::ranges::sort(rows.values(), {}, &Row::key);
                const CheckpointFingerprintRecord precision{
                    "si-requirements-v1", caps.maximum_framed_bytes - builder.remaining, &rows,
                    emit_rows};
                const CheckpointFingerprintRecord version{
                    "resume.budget", checkpoint_resume_budget_name.size(), nullptr,
                    [](const auto&, CheckpointFingerprintSink& sink) noexcept {
                        return sink.write(
                            std::as_bytes(std::span{checkpoint_resume_budget_name.data(),
                                                    checkpoint_resume_budget_name.size()}));
                    }};
                std::array<CheckpointFingerprintGroup, checkpoint_fingerprint_members.size()>
                    groups{};
                std::ranges::copy(input, groups.begin());
                const auto extend = [&](std::size_t i, const CheckpointFingerprintRecord& extra) {
                    const auto previous = input[i].records;
                    if (previous.size() >= caps.maximum_records ||
                        previous.size() >= std::numeric_limits<std::size_t>::max() ||
                        input[i].encoding_version == std::numeric_limits<std::uint64_t>::max())
                        throw core::Failure{Code::ResourceExceeded, operation};
                    auto result =
                        builder.allocate<CheckpointFingerprintRecord>(previous.size() + 1);
                    const auto out = result.values();
                    if (!std::ranges::is_sorted(previous, {}, &CheckpointFingerprintRecord::key))
                        throw core::Failure{Code::InvalidInput, operation};
                    std::ranges::merge(previous, std::span{&extra, 1}, out.begin(), {},
                                       &CheckpointFingerprintRecord::key,
                                       &CheckpointFingerprintRecord::key);
                    groups[i] = {input[i].encoding_version + 1, out};
                    return result;
                };
                const auto precision_rows = extend(5, precision);
                const auto version_rows = extend(6, version);
                return frame_case_checkpoint_fingerprints(prepared, groups, caps, operation, stop);
            } catch (const core::Failure& error) {
                return std::unexpected(core::Failure{error.code, operation, error.details});
            }
        });
}
} // namespace uvlas::io::detail
