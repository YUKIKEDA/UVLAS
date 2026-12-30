#pragma once
namespace r05 {
inline void term(Count entries, Count width, const char* source, int line) {
    static thread_local Count largest{};
    if (!meter.enabled || entries * width <= largest)
        return;
    largest = entries * width;
    const char* slash = std::strrchr(source, '/');
    auto* file = std::fopen("terms.csv", "a");
    if (!file ||
        std::fprintf(file, "%llu,%llu,%llu,%s,%d\n", entries, width, largest,
                     slash ? slash + 1 : source, line) < 0 ||
        std::fclose(file) != 0)
        std::abort();
}
} // namespace r05
