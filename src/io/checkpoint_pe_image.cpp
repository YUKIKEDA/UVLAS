#include "checkpoint_pe_image.hpp"

#include "source_digest.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstring>
#include <limits>

namespace uvlas::io::detail {
namespace {

using core::Failure;
using core::FailureCode;
using core::Operation;
using core::Result;

constexpr std::uint32_t executable = 0x2000'0000;
constexpr std::uint32_t readable = 0x4000'0000;
constexpr std::uint32_t writable = 0x8000'0000;
constexpr std::uint32_t discardable = 0x0200'0000;

struct Range {
    std::uint32_t start, size;

    [[nodiscard]] bool contains(Range other) const noexcept {
        return other.start >= start && other.start - start <= size &&
               other.size <= size - (other.start - start);
    }
};

template <class Word>
[[nodiscard]] Word word(std::span<const std::byte> bytes, std::size_t offset) noexcept {
    Word result{};
    std::memcpy(&result, bytes.subspan(offset, sizeof(Word)).data(), sizeof(Word));
    if constexpr (std::endian::native == std::endian::big)
        result = std::byteswap(result);
    return result;
}

void hash_word(boost::hash2::sha2_256& hash, std::uint64_t value) noexcept {
    if constexpr (std::endian::native == std::endian::big)
        value = std::byteswap(value);
    hash.update(&value, sizeof(value));
}

struct Section {
    Range memory;
    std::uint32_t initialized, flags;
};

struct Relocation {
    std::uint32_t rva;
};

class ImageDigest {
public:
    ImageDigest(const CheckpointPeImage& pe, std::uint64_t& remaining, Operation operation,
                const std::stop_token& stop) noexcept
        : pe_(pe), remaining_(remaining), operation_(operation), stop_(stop) {}

    [[nodiscard]] SourceDigest calculate(std::uint32_t provider) {
        const auto dos = read_array<64>(0);
        if (word<std::uint16_t>(dos, 0) != 0x5a4d)
            reject(FailureCode::Unsupported);
        const auto nt = word<std::uint32_t>(dos, 60);
        const auto header = read_array<24>(nt);
        const auto count = word<std::uint16_t>(header, 6);
        constexpr std::size_t max_sections = 96;
        if (word<std::uint32_t>(header, 0) != 0x0000'4550 ||
            word<std::uint16_t>(header, 4) != 0x8664 || count == 0 || count > max_sections ||
            word<std::uint16_t>(header, 20) != 240)
            reject(FailureCode::Unsupported);

        const auto optional = read_array<240>(nt + 24);
        if (word<std::uint16_t>(optional, 0) != 0x20b ||
            word<std::uint32_t>(optional, 56) != pe_.size ||
            word<std::uint32_t>(optional, 108) != 16)
            reject(FailureCode::Unsupported);
        const auto base = word<std::uint64_t>(optional, 24);
        if (base == 0)
            reject(FailureCode::Unsupported);
        relocation_delta_ = pe_.base - base;
        const auto directory = [&](std::size_t index) -> Range {
            return {word<std::uint32_t>(optional, 112 + 8 * index),
                    word<std::uint32_t>(optional, 116 + 8 * index)};
        };
        const auto relocations = directory(5);
        iat_ = directory(12);
        if (!range_valid(relocations) || !range_valid(iat_) || iat_.size % 8 != 0 ||
            (relocation_delta_ != 0 && relocations.size == 0))
            reject(FailureCode::Unsupported);

        auto table = nt + 24 + 240;
        auto previous_end = word<std::uint32_t>(optional, 60);
        if (previous_end > pe_.size || table > previous_end || 40U * count > previous_end - table)
            reject(FailureCode::Unsupported);

        std::array<Section, max_sections> sections{};
        bool executable_provider = false;
        bool have_import_slots = iat_.size == 0;
        bool have_relocations = relocations.size == 0;
        for (auto& section : std::span{sections}.first(count)) {
            const auto entry = read_array<40>(table);
            table += 40;
            section.memory = {word<std::uint32_t>(entry, 12), word<std::uint32_t>(entry, 8)};
            section.initialized = std::min(section.memory.size, word<std::uint32_t>(entry, 16));
            section.flags = word<std::uint32_t>(entry, 36);
            if (!range_valid(section.memory) || section.memory.start < previous_end)
                reject(FailureCode::Unsupported);
            previous_end = section.memory.start + section.memory.size;
            const Range initialized{section.memory.start, section.initialized};
            if ((section.flags & (readable | executable | writable | discardable)) ==
                    (readable | executable) &&
                initialized.contains({provider, 1}))
                executable_provider = true;
            if (initialized.contains(iat_)) {
                if (iat_.size != 0 && (section.flags & executable) != 0)
                    reject(FailureCode::Unsupported);
                have_import_slots = true;
            }
            if (initialized.contains(relocations))
                have_relocations = true;
        }
        if (!executable_provider || !have_import_slots || !have_relocations)
            reject(FailureCode::Unsupported);

        relocation_cursor_ = relocations.start;
        relocation_end_ = relocations.start + relocations.size;
        block_end_ = relocation_cursor_;
        auto relocation = next_relocation();

        constexpr std::string_view domain = "uvlas.checkpoint.runtime-pe32plus-image/1";
        boost::hash2::sha2_256 hash;
        hash.update(domain.data(), domain.size());
        hash.update(header.data(), header.size());
        hash.update(optional.data(), optional.size());
        // The relocation table defines where the canonical byte stream differs from the map.
        // Include the table itself so distinct relocation layouts cannot share that byte stream.
        hash_range(hash, relocations);
        for (const auto& section : std::span{sections}.first(count)) {
            hash_word(hash, section.memory.start);
            hash_word(hash, section.memory.size);
            hash_word(hash, section.initialized);
            hash_word(hash, section.flags);
            if ((section.flags & (readable | writable | discardable)) != readable)
                continue;
            const auto start = section.memory.start;
            const auto end = start + section.initialized;
            while (relocation && relocation->rva < start) {
                if (relocation->rva + 8 > start)
                    reject(FailureCode::Unsupported);
                relocation = next_relocation();
            }

            std::uint32_t pos = start;
            while (pos < end) {
                if (iat_.size != 0 && pos == iat_.start) {
                    pos += iat_.size;
                    while (relocation && relocation->rva < pos) {
                        if (relocation->rva + 8 > pos)
                            reject(FailureCode::Unsupported);
                        relocation = next_relocation();
                    }
                    continue;
                }
                if (relocation && pos == relocation->rva) {
                    if (end - pos < 8 ||
                        (iat_.size != 0 && iat_.start > pos && iat_.start - pos < 8))
                        reject(FailureCode::Unsupported);
                    hash_word(hash, word<std::uint64_t>(read_array<8>(pos), 0) - relocation_delta_);
                    pos += 8;
                    relocation = next_relocation();
                    continue;
                }
                auto limit = relocation ? std::min(end, relocation->rva) : end;
                if (iat_.size != 0 && iat_.start > pos)
                    limit = std::min(limit, iat_.start);
                hash_range(hash, {pos, limit - pos});
                pos = limit;
            }
        }

        while (relocation)
            relocation = next_relocation();
        if (stop_.stop_requested())
            reject(FailureCode::Cancelled);
        return finish_source_digest(hash);
    }

private:
    [[noreturn]] void reject(FailureCode code) const {
        throw Failure{code, operation_};
    }

    [[nodiscard]] bool range_valid(Range range) const noexcept {
        return Range{0, pe_.size}.contains(range);
    }

    void read(std::uint32_t offset, std::span<std::byte> bytes) {
        if (stop_.stop_requested())
            reject(FailureCode::Cancelled);
        if (offset > pe_.size || bytes.size() > pe_.size - offset)
            reject(FailureCode::Unsupported);
        if (bytes.size() > remaining_)
            reject(FailureCode::ResourceExceeded);
        remaining_ -= bytes.size();
        const bool read_complete = pe_.read(pe_.image, offset, bytes);
        if (stop_.stop_requested())
            reject(FailureCode::Cancelled);
        if (!read_complete)
            reject(FailureCode::Unsupported);
    }

    void hash_range(boost::hash2::sha2_256& hash, Range range) {
        std::array<std::byte, 4096> buffer{};
        while (range.size != 0) {
            const auto count = std::min(range.size, static_cast<std::uint32_t>(buffer.size()));
            const auto bytes = std::span{buffer}.first(count);
            read(range.start, bytes);
            hash.update(bytes.data(), bytes.size());
            range.start += count;
            range.size -= count;
        }
    }

    template <std::size_t Size>
    [[nodiscard]] std::array<std::byte, Size> read_array(std::uint32_t offset) {
        std::array<std::byte, Size> bytes{};
        read(offset, bytes);
        return bytes;
    }

    [[nodiscard]] std::optional<Relocation> next_relocation() {
        while (relocation_cursor_ < relocation_end_) {
            if (relocation_cursor_ == block_end_) {
                if (relocation_end_ - relocation_cursor_ < 8)
                    reject(FailureCode::Unsupported);
                const auto block = read_array<8>(relocation_cursor_);
                page_ = word<std::uint32_t>(block, 0);
                const auto size = word<std::uint32_t>(block, 4);
                if (size < 8 || size % 4 != 0 || size > relocation_end_ - relocation_cursor_ ||
                    page_ % 4096 != 0 || page_ >= pe_.size)
                    reject(FailureCode::Unsupported);
                block_end_ = relocation_cursor_ + size;
                relocation_cursor_ += 8;
                continue;
            }
            const auto entry = word<std::uint16_t>(read_array<2>(relocation_cursor_), 0);
            relocation_cursor_ += 2;
            const auto type = entry >> 12;
            if (type == 0)
                continue;
            const auto offset = static_cast<std::uint32_t>(entry & 0xfffU);
            if (type != 10 || offset > pe_.size - page_ || !range_valid({page_ + offset, 8}) ||
                page_ + offset < minimum_rva_)
                reject(FailureCode::Unsupported);
            minimum_rva_ = page_ + offset + 8;
            return Relocation{page_ + offset};
        }
        return {};
    }

    const CheckpointPeImage& pe_;
    std::uint64_t& remaining_;
    Operation operation_;
    const std::stop_token& stop_;
    std::uint64_t relocation_delta_{};
    Range iat_{};
    std::uint32_t relocation_cursor_{}, relocation_end_{}, block_end_{}, page_{}, minimum_rva_{};
};

} // namespace

Result<SourceDigest> digest_checkpoint_pe_image(const CheckpointPeImage& pe, std::uint32_t provider,
                                                std::uint64_t& remaining, Operation operation,
                                                const std::stop_token& stop) noexcept {
    if (!pe.read || pe.base == 0 || provider >= pe.size)
        return std::unexpected(Failure{FailureCode::Unsupported, operation});
    try {
        return ImageDigest{pe, remaining, operation, stop}.calculate(provider);
    } catch (const Failure& error) {
        return std::unexpected(error);
    }
}

} // namespace uvlas::io::detail
