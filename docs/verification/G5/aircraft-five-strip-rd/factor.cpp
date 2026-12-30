#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>
namespace {
using Z = boost::multiprecision::cpp_int;
constexpr int n = 1595;
const Z unit = Z(1) << 448;
const Z half = unit >> 1;
struct Row {
    std::vector<Z> data = std::vector<Z>(n);
    int pivot = 0;
    bool live = true;
    void scan() {
        pivot = 0;
        for (int j = 1; j < n; ++j)
            if (abs(data[j]) > abs(data[pivot]))
                pivot = j;
    }
    const Z& peak() const {
        return data[pivot];
    }
};
void eliminate(std::vector<Row>& a, int count) {
    Z last = 0;
    for (int k = 0; k < count; ++k) {
        Row* chosen = nullptr;
        for (auto& r : a)
            if (r.live && (!chosen || abs(r.peak()) > abs(chosen->peak())))
                chosen = &r;
        if (!chosen || chosen->peak() == 0)
            throw std::runtime_error("rank");
        auto& row = *chosen;
        row.live = false;
        const int p = row.pivot;
        const Z d = row.peak();
        last = abs(d);
        std::vector<int> active;
        std::cout << p << ' ' << 1.;
        for (int j = 0; j < n; ++j) {
            if (j == p || !row.data[j])
                continue;
            Z x = row.data[j];
            if (d < 0)
                x = -x;
            row.data[j] = ((x << 448) + (last >> 1)) / last;
            active.push_back(j);
            std::cout << ' ' << j << ' ' << row.data[j].convert_to<double>() * 0x1p-448;
        }
        std::cout << '\n';
        for (auto& r : a) {
            if (!r.live || !r.data[p])
                continue;
            Z multiplier = std::move(r.data[p]);
            r.data[p] = 0;
            for (int j : active)
                r.data[j] -= (multiplier * row.data[j] + half) >> 448;
            r.scan();
        }
    }
    Z remaining = 0;
    for (const auto& row : a)
        if (row.live && abs(row.peak()) > remaining)
            remaining = abs(row.peak());
    std::cerr << last << ' ' << remaining << '\n';
}
} // namespace
int main(int argc, char** argv) {
    if (argc != 4)
        return 1;
    std::ifstream input(argv[1]);
    std::string line;
    std::vector<Row> rows;
    while (std::getline(input, line)) {
        std::istringstream stream(line);
        auto& r = rows.emplace_back();
        int j;
        Z x;
        while (stream >> j >> x)
            r.data.at(j) = x;
        if (!stream.eof())
            return 2;
        r.scan();
    }
    if (std::stoi(argv[3]))
        std::reverse(rows.begin(), rows.end());
    std::cout.precision(17);
    eliminate(rows, std::stoi(argv[2]));
    return std::cout ? 0 : 3;
}
