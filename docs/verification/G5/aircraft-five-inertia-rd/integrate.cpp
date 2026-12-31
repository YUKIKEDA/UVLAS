// The standalone experiment reuses the exact same FieldCatalog, SI and web reader as 5.2d.
#include "io/test_static_plate.cpp"

#include <chrono>
#include <iomanip>

namespace inertia {
using namespace uvlas::structure;
using Probe = std::array<double, 12>;
struct Term {
    unsigned key{};
    Probe x{}, y{};
};
template <unsigned N>
void quad(double lo, double hi, const auto& callback) {
    using Rule = boost::math::quadrature::gauss<double, N>;
    const auto h = 0.5 * (hi - lo), c = 0.5 * (hi + lo);
    for (std::size_t j = 0; j < Rule::weights().size(); ++j) {
        const double x = h * Rule::abscissa()[j], w = h * Rule::weights()[j];
        callback(c + x, w);
        if (x != 0)
            callback(c - x, w);
    }
}
std::array<double, 32> powers(double u) {
    std::array<double, 32> result{};
    result[0] = 1;
    for (unsigned j = 1; j < 32; ++j)
        result[j] = result[j - 1] * u;
    return result;
}
struct Metrics {
    double area{}, mass{};
    std::array<double, 8> kg{};
    std::uint64_t count{};
};
void apply(const shell::WingTile& tile, const std::vector<PgLayer>& layers,
           std::vector<Term>& terms, Metrics& metrics) {
    const auto& graph = tile.graph;
    const double length = static_cast<double>(tile.frame.length),
                 w = static_cast<double>(graph.width), skew = static_cast<double>(graph.sweep),
                 tip = static_cast<double>(tile.tip_width),
                 thickness = static_cast<double>(tile.thickness),
                 rho = static_cast<double>(tile.density);
    REQUIRE(graph.n == 2);
    REQUIRE(tip > 0.75);
    REQUIRE(tip <= 1);
    REQUIRE(layers.size() == 8);
    REQUIRE(rho == 1600);
    REQUIRE(thickness == 0.001);
    double a[3][3]{};
    for (const auto& [power, value] : graph.height) {
        REQUIRE(power.first + power.second <= 2);
        a[power.first][power.second] = static_cast<double>(value);
    }
    const double xx = 2 * a[2][0] / (w * w * length), xy = a[1][1] / (w * length) - skew * xx,
                 yy = 2 * a[0][2] / length - 2 * skew * xy - skew * skew * xx;
    std::array<double, 9> depth{};
    depth[0] = -0.5;
    for (unsigned k = 0; k < 8; ++k) {
        REQUIRE(static_cast<double>(layers[k].lower) == 2 * depth[k]);
        depth[k + 1] = 0.5 * static_cast<double>(layers[k].upper);
        REQUIRE(depth[k + 1] > depth[k]);
    }
    REQUIRE(depth[8] == 0.5);
    auto first = terms.begin();
    for (unsigned i = 0; i < 4; ++i)
        for (unsigned j = 0; j < 4; ++j) {
            const auto last = std::find_if(
                first, terms.end(), [&](const Term& r) { return r.key / 3072 != 4 * i + j; });
            REQUIRE(first != last);
            std::vector<double> basis(static_cast<std::size_t>(last - first));
            quad<8>(0.25 * j, 0.25 * (j + 1), [&](double t, double dt) {
                quad<8>(
                    0.25 * i, std::min(0.25 * (i + 1), 1 - (1 - tip) * t),
                    [&](double s, double ds) {
                        const double p = (a[1][0] + 2 * a[2][0] * s + a[1][1] * t) / w;
                        const double q = a[0][1] + 2 * a[0][2] * t + a[1][1] * s - skew * p;
                        const double g = 1 + p * p + q * q, m = std::sqrt(g), h = 1 / (g * m);
                        const double da = length * length * w * ds * dt;
                        metrics.area += da * m;
                        const double tr =
                            ((1 + q * q) * xx - 2 * p * q * xy + (1 + p * p) * yy) / g;
                        const auto u = powers(8 * s - 2 * i - 1), v = powers(8 * t - 2 * j - 1);
                        std::array<Probe, 3> value{}, force{};
                        std::size_t index = 0;
                        for (auto it = first; it != last; ++it) {
                            const unsigned k = it->key / 1024 % 3;
                            const double phi =
                                0.001 * u[it->key / 32 % 32] * v[it->key % 32] * (k == 1 ? h : 1);
                            basis[index++] = phi;
                            for (unsigned r = 0; r < 12; ++r)
                                value[k][r] += phi * it->x[r];
                        }
                        for (unsigned l = 0; l < 8; ++l) {
                            quad<3>(depth[l], depth[l + 1], [&](double z, double dz) {
                                const double d = z * thickness;
                                const double dm = rho * da * dz * thickness *
                                                  (m - d * tr + d * d * (xx * yy - xy * xy) * h);
                                if (!(dm > 0))
                                    throw std::domain_error("invalid volume");
                                ++metrics.count;
                                metrics.mass += dm;
                                metrics.kg[l] += dm;
                                for (unsigned r = 0; r < 12; ++r) {
                                    const double applied =
                                        dm * (value[0][r] + z * (value[1][r] + z * value[2][r]));
                                    force[0][r] += applied;
                                    force[1][r] += z * applied;
                                    force[2][r] += z * z * applied;
                                }
                            });
                        }
                        index = 0;
                        for (auto it = first; it != last; ++it) {
                            const auto& f = force[it->key / 1024 % 3];
                            for (unsigned r = 0; r < 12; ++r)
                                it->y[r] += basis[index] * f[r];
                            ++index;
                        }
                    });
            });
            first = last;
        }
    REQUIRE(first == terms.end());
}
TEST_CASE("A5 five PG inertia", "[.inertia][SH-D07]") {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    const auto box = spar_test::second_box();
    const auto& grid = box.spar.skins.skins.at(0);
    REQUIRE(grid.tiles.size() == 80);
    const auto ready = Clock::now();
    Metrics metrics{};
    std::ifstream in("probe.txt");
    std::ofstream out("force.txt");
    out << std::setprecision(17);
    double seconds = 0;
    for (unsigned i = 0; i < 80; ++i) {
        unsigned id{}, count{};
        REQUIRE(in >> id >> count);
        REQUIRE(id == grid.bindings.at(i).shell);
        REQUIRE(count == (i % 5 ? 2080 : 2016));
        std::vector<Term> terms(count);
        for (auto& term : terms) {
            in >> term.key;
            for (auto& x : term.x)
                in >> x;
        }
        REQUIRE(in.good());
        const auto tick = Clock::now();
        apply(grid.tiles[i], grid.bindings[i].layers, terms, metrics);
        seconds += std::chrono::duration<double>(Clock::now() - tick).count();
        for (const auto& term : terms) {
            out << term.key;
            for (const auto y : term.y)
                out << ' ' << y;
            out << '\n';
        }
    }
    out.close();
    REQUIRE(out.good());
    REQUIRE(metrics.count == 1966080);
    std::ofstream file("measure.txt");
    file << std::setprecision(17) << metrics.area << ' ' << metrics.mass << ' ' << metrics.count;
    for (double x : metrics.kg)
        file << ' ' << x;
    file << '\n';
    REQUIRE(file.good());
    std::cout << "Case seconds " << std::chrono::duration<double>(ready - start).count()
              << " integration seconds " << seconds << '\n';
}
} // namespace inertia
