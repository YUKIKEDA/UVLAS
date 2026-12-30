Echelon volume;
for (auto id : order) {
    if (insert(volume, reduce(coeff[id]))) {
        kept.push_back(std::move(traces[id]));
    }
}
if (volume.size() != (j ? 325U : 295U))
    throw std::runtime_error("local rank");
}

using I = std::int64_t;
I inverse(I value) {
    I out = 1;
    for (unsigned n = prime - 2; n; n >>= 1) {
        if (n & 1)
            out = out * value % prime;
        value = value * value % prime;
    }
    if (!out)
        throw std::runtime_error("invalid denominator");
    return out;
}
void add(Mod& result, const Mod& source, I factor) {
    for (auto [k, v] : source) {
        auto& x = result[k];
        x = (x + factor * v) % prime;
        if (!x)
            result.erase(k);
    }
}
constexpr unsigned first = 1U << 20;
void solve() {
    std::vector<Terms> traces;
    for (unsigned panel_id = 0; panel_id < 28; ++panel_id)
        panel_data(panel_id, traces);
    Echelon bank;
    std::vector<Mod> original;
    unsigned free = 0;
    std::size_t entries = 0, active = 0, source = 0;
    std::vector<bool> dependent(traces.size());
    for (unsigned col = 0; col < traces.size(); ++col) {
        Mod x;
        for (const auto& [i, r] : traces[col]) {
            if (i >= first)
                throw std::runtime_error("overlap");
            const I numerator_mod = static_cast<I>(normalize(numerator(r)));
            const I denominator_mod = static_cast<I>(normalize(denominator(r)));
            if (numerator_mod)
                x[i] = numerator_mod * inverse(denominator_mod) % prime;
            if (r != 0)
                ++source;
        }
        original.push_back(x);
        x[first + col] = 1;
        while (x.begin()->first < first) {
            const auto row = x.begin()->first;
            auto old = bank.find(row);
            if (old == bank.end()) {
                I scale = inverse(x.begin()->second);
                for (auto& [k, v] : x)
                    v = v * scale % prime;
                bank.emplace(row, std::move(x));
                x.clear();
                break;
            }
            add(x, old->second, -x.begin()->second);
        }
        if (x.empty())
            continue;
        if (x.at(first + col) != 1)
            throw std::runtime_error("coordinate");
        dependent[col] = true;
        Mod residual;
        for (auto [i, v] : x) {
            if (i < first || (i != first + col && dependent.at(i - first)))
                throw std::runtime_error("basis");
            add(residual, original.at(i - first), v);
            ++entries;
        }
        if (!residual.empty())
            throw std::runtime_error("constraint");
        ++free;
    }
    for (const auto& t : traces) {
        for (const auto& [k, v] : t)
            if (v != 0 && bank.contains(k))
                ++active;
    }
    std::cout << "{\"local\":" << traces.size() << ",\"rank\":" << bank.size()
              << ",\"free\":" << free << ",\"modular_entries\":" << entries
              << ",\"active\":" << active << ",\"source\":" << source << "}\n";
}
}
int main() {
    solve();
}
