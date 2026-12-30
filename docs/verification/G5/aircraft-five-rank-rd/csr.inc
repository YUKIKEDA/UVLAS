std::vector<std::uint64_t> selected;
void store(const char* path, const std::vector<Terms>& traces, const Echelon& bank,
           const std::vector<bool>& dependent) {
    using U = std::uint64_t;
    const U n = traces.size();
    const U rows = bank.size();
    std::vector<U> order;
    for (bool free : {false, true}) {
        for (U j = 0; j < n; ++j)
            if (dependent[j] == free)
                order.push_back(j);
    }
    if (order.size() != n ||
        std::count(dependent.begin(), dependent.end(), false) != static_cast<long>(rows))
        throw std::runtime_error("dimension");
    while (selected.size() < n)
        selected.push_back((1ULL << 40) + selected.size());
    std::map<unsigned, U> row;
    std::vector<U> offsets(rows + 1);
    std::vector<Q> scale(rows);
    U i = 0;
    for (const auto& item : bank)
        row.emplace(item.first, i++);
    for (const auto& column : traces) {
        for (const auto& [k, v] : column)
            if (v != 0 && row.contains(k)) {
                const auto a = row.at(k);
                ++offsets[a + 1];
                if (abs(v) > scale[a])
                    scale[a] = abs(v);
            }
    }
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    auto next = offsets;
    std::vector<U> cols(offsets.back());
    std::vector<double> values(cols.size());
    for (U j = 0; j < n; ++j) {
        for (const auto& [k, v] : traces[order[j]])
            if (v != 0 && row.contains(k)) {
                const auto a = row.at(k);
                auto pos = next[a]++;
                cols[pos] = j;
                values[pos] = static_cast<double>(v / scale[a]);
                if (!std::isfinite(values[pos]) || values[pos] == 0.)
                    throw std::runtime_error("range");
            }
    }
    std::ofstream stream(path, std::ios::binary);
    auto write = [&](const auto& data) {
        stream.write(reinterpret_cast<const char*>(data.data()),
                     static_cast<std::streamsize>(8 * data.size()));
    };
    write(selected);
    write(order);
    write(offsets);
    write(cols);
    write(values);
    stream.close();
    if (!stream)
        throw std::runtime_error("write");
}
