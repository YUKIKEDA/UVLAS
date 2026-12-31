#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>
namespace {
constexpr unsigned start = 2000000, end = 3000000;
using Integer = std::int64_t;
constexpr Integer prime = 2147483647;
using Column = std::vector<std::pair<unsigned, Integer>>;
using Basis = std::map<unsigned, Column>;
void insert(Basis& bank, Column x) {
    while (!x.empty()) {
        auto [key, a] = x.front();
        auto it = bank.find(key);
        if (it == bank.end()) {
            bank.emplace(key, std::move(x));
            return;
        }
        const auto& y = it->second;
        const auto b = y.front().second;
        Column z;
        z.reserve(x.size() + y.size());
        std::size_t i = 1, j = 1;
        while (i < x.size() || j < y.size()) {
            const auto k = i < x.size() ? x[i].first : ~0U;
            const auto m = j < y.size() ? y[j].first : ~0U;
            Integer value = 0;
            if (k <= m)
                value += b * x[i++].second;
            if (m <= k)
                value -= a * y[j++].second;
            value %= prime;
            if (value)
                z.emplace_back(std::min(k, m), value);
        }
        x = std::move(z);
    }
}
} // namespace
int main(int argc, char** argv) {
    if (argc != 2)
        return 1;
    unsigned n = std::stoul(argv[1]);
    std::vector<Column> previous;
    for (unsigned strip = 0; strip < n; ++strip) {
        Basis bank;
        for (auto& col : previous)
            insert(bank, std::move(col));
        previous.clear();
        std::vector<Column> cols(1595);
        for (auto& col : cols) {
            std::string line;
            if (!std::getline(std::cin, line))
                return 2;
            std::istringstream in(line);
            Integer x;
            unsigned k;
            while (in >> k >> x) {
                if (x <= 0 || x >= prime)
                    throw std::runtime_error("range");
                col.emplace_back(k, x);
            }
            if (!in.eof())
                return 3;
            std::sort(col.begin(), col.end());
        }
        std::stable_sort(cols.begin(), cols.end(),
                         [](const auto& a, const auto& b) { return a.size() < b.size(); });
        for (auto& col : cols)
            insert(bank, std::move(col));
        unsigned interior = 0, bottom = 0;
        for (auto& [key, col] : bank) {
            if (key < start)
                ++interior;
            else if (key < end)
                ++bottom;
            else {
                for (auto& entry : col)
                    entry.first -= end - start;
                previous.push_back(std::move(col));
            }
        }
        std::cout << strip << ',' << interior << ',' << bottom << ',' << previous.size()
                  << std::endl;
    }
    return previous.empty() ? 0 : 4;
}
