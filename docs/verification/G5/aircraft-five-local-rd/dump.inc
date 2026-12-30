    std::ofstream keys(prefix + "rows");
    for (const auto& [key, index] : row)
        keys << index << ' ' << key << '\n';
    std::map<U, std::ofstream> pivots, links;
    for (U j = 0; j < rows; ++j) {
        U id = order[j];
        U panel = selected[id] >= (1ULL << 40) ? 3 : selected[id] / 1024;
        if (!pivots.contains(panel)) {
            pivots[panel].open(prefix + std::to_string(panel) + ".trace");
            links[panel].open(prefix + std::to_string(panel) + ".link");
        }
        Terms values;
        for (const auto& [key, x] : traces[id])
            if (row.contains(key) && x != 0) {
                auto k = row.at(key);
                values.emplace(k, x / scale[k]);
            }
        auto ints = integral(values, false);
        Q factor = Q(ints.begin()->second) / values.at(ints.begin()->first);
        if (id < multipliers.size())
            factor /= multipliers.at(id);
        links[panel] << j << ' ' << id << ' ' << numerator(factor) << ' ' << denominator(factor)
                     << '\n';
        for (const auto& [k, x] : ints)
            pivots[panel] << k << ' ' << x << ' ';
        pivots[panel] << '\n';
        if (!links[panel] || !pivots[panel] || !keys)
            throw std::runtime_error("trace");
    }
