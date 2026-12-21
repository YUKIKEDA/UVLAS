#include "io/si_catalog.hpp"

#include "io/si_catalog_detail.hpp"

#include <algorithm>
#include <charconv>
#include <stdexcept>

namespace uvlas::io {
namespace {
using numeric::Code;
using U = std::uint64_t;
struct Writer {
    const std::stop_token& stop;
    U remaining;
    std::string* output;
    void check() const {
        if (stop.stop_requested())
            throw Code::Cancelled;
    }
    void room(U n) {
        if (n > remaining)
            throw Code::ResourceExceeded;
        remaining -= n;
    }
    void put(char c) {
        room(1);
        if (output)
            output->push_back(c);
    }
    void text(std::string_view v) {
        room(v.size());
        if (output)
            output->append(v);
    }
    void integer(auto value) {
        char buffer[32];
        const auto converted = std::to_chars(buffer, buffer + sizeof(buffer), value);
        if (converted.ec != std::errc{})
            throw Code::ResourceExceeded;
        text({buffer, static_cast<std::size_t>(converted.ptr - buffer)});
    }
    void write(const InputDocument::Identity& id, std::span<const SiTarget> rows,
               SiCatalogLimits limits) {
        check();
        if (rows.size() > limits.rows)
            throw Code::ResourceExceeded;
        text(R"({"schema":"uvlas.si-catalog/1","source_byte_count":)");
        integer(static_cast<U>(id.bytes));
        text(R"(,"source_sha256":")");
        for (auto b : id.digest) {
            put(catalog_detail::digits[b >> 4]);
            put(catalog_detail::digits[b & 15U]);
        }
        text(R"(","quantities":[)");
        bool first = true;
        for (const auto& row : rows) {
            check();
            const auto length = row.pointer.size();
            if (length > limits.pointer_bytes || length > limits.total_path_bytes)
                throw Code::ResourceExceeded;
            limits.total_path_bytes -= length;
            if (!first)
                put(',');
            first = false;
            text(R"({"path":)");
            catalog_detail::quote(row.pointer, [&](char c) { put(c); });
            text(R"(,"dimension":[)");
            for (std::size_t i = 0; i < row.dimension.size(); ++i) {
                if (i != 0)
                    put(',');
                integer(row.dimension[i]);
            }
            text("]}");
        }
        text("]}");
        check();
    }
};
} // namespace
numeric::Result<std::string> si_catalog(const FieldCatalog& catalog, SiCatalogLimits limits,
                                        const std::stop_token& stop) noexcept try {
    if (stop.stop_requested())
        throw Code::Cancelled;
    const auto id = catalog.identity();
    if (!id)
        throw Code::StaleGeneration;
    if (id->envelope != Envelope::Case)
        throw Code::InvalidInput;
    // Traverse the same immutable rows twice. No dynamic output allocation
    // until the entire encoded length fits the caller and the string type.
    std::string result;
    const U capacity = std::min<U>(limits.output_bytes, result.max_size());
    Writer plan{stop, capacity, nullptr};
    plan.write(*id, catalog.quantities(), limits);
    const U size = capacity - plan.remaining;
    result.reserve(static_cast<std::size_t>(size));
    Writer sink{stop, size, &result};
    sink.write(*id, catalog.quantities(), limits);
    if (sink.remaining != 0)
        throw Code::StaleGeneration;
    return result;
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "si.catalog"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "si.catalog"));
} catch (const std::length_error&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "si.catalog"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "si.catalog"));
}
} // namespace uvlas::io
