constexpr unsigned width = 26;
constexpr unsigned marker = 600000;
using Echelon = std::map<unsigned, Sparse>;

bool insert(Echelon& pivots, Sparse& x, unsigned stop) {
    while (!x.empty() && x.begin()->first < stop) {
        auto k = x.begin()->first;
        auto it = pivots.find(k);
        if (it == pivots.end()) {
            pivots.emplace(k, std::move(x));
            return true;
        }
        cancel(x, it->second, false);
    }
    return false;
}

unsigned choose(unsigned n, unsigned i) {
    unsigned v = 1;
    for (unsigned k = 0; k < i; ++k)
        v = v * (n - k) / (k + 1);
    return v;
}
void solve(unsigned row, const std::string& base) {
    Echelon bank;
    for (unsigned p = 0; p < 4; ++p) {
        auto cols = local(4 * row + p, true, true);
        std::stable_sort(cols.begin(), cols.end(),
                         [](const Terms& a, const Terms& b) { return a.size() < b.size(); });
        for (auto& t : cols) {
            auto v = integral(t, false);
            insert(bank, v, marker);
        }
    }
    std::cerr << row << " raw " << bank.size() << std::endl;
    if (bank.size() != 1024)
        throw std::runtime_error("rank");
    const auto initial = bank.size();
    std::ofstream out(base + "/" + std::to_string(row) + ".basis");
    unsigned variable = 0;
    const std::array<unsigned, 3> degree = {12, 10, 1};
    const std::array<unsigned, 3> scale = {75, 1, 11250};
    for (unsigned end = 0; end < 2; ++end) {
        const bool tip = row == 15 && end == 1;
        for (unsigned p = 0; p < 4; ++p) {
            for (unsigned piece = 0; piece < (tip ? 4U : 1U); ++piece) {
                for (unsigned f = 0; f < 3; ++f) {
                    for (unsigned k = 0; k <= degree[f]; ++k) {
                        Terms poly;
                        for (unsigned s = 0; s < 4; ++s) {
                            if (tip && s != piece)
                                continue;
                            unsigned first =
                                16384 + 1024 * (512 + p + 4 * end) + 128 * s + 32 * f + 31;
                            if (tip) {
                                poly[first - k] = scale[f];
                            } else {
                                Q inv = Q(32 - row, 4 * (32 - row - end));
                                Q x = (2 * s + 1) * inv - 1;
                                for (unsigned n = 0; n <= k; ++n) {
                                    Q z = scale[f] * choose(k, n);
                                    for (unsigned pow = 0; pow < k; ++pow)
                                        z *= pow < n ? inv : x;
                                    poly[first - n] = z;
                                }
                            }
                        }
                        poly[marker + variable++] = 1;
                        auto v = integral(poly, false);
                        if (!insert(bank, v, marker)) {
                            if (v.empty())
                                throw std::runtime_error("empty");
                            for (const auto& [k, x] : v)
                                out << k - marker << ' ' << x << ' ';
                            out << '\n';
                        }
                    }
                }
            }
        }
        std::cerr << row << " end " << end << " vars " << variable << " rank "
                  << bank.size() - initial << std::endl;
    }
    if (!out)
        throw std::runtime_error("output");
}
}
int main(int argc, char** argv) {
    if (argc != 4)
        return 2;
    for (unsigned i = std::stoul(argv[2]); i < 16; i += std::stoul(argv[3]))
        solve(i, argv[1]);
}
