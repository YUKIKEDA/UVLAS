#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace uvlas::io {
enum class ChunkType { F64, I64, U64 };
struct CheckpointChunk {
    std::string name;
    ChunkType dtype{};
    std::vector<std::int64_t> shape;
    std::vector<unsigned char> bytes; // little endian, row-major
    std::array<unsigned char, 32> sha256{};
    bool operator==(const CheckpointChunk&) const = default;
};
} // namespace uvlas::io
