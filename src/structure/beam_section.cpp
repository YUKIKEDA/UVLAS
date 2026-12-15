#include "beam_section.hpp"

namespace uvlas::structure::detail {
namespace {
using R = ExactRational;
constexpr auto invalid = core::FailureCode::InvalidInput;

template <std::size_t N>
bool positive(const std::array<R, N * N>& input, bool semidefinite, const R& diagonal_factor,
              ReferenceArithmetic& m) {
    std::array<R, N * N> cell;
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = 0; j < i; ++j)
            cell[i * N + j] = m.copy(input[i * N + j]);
        cell[i * N + i] = m.mul(input[i * N + i], diagonal_factor);
    }
    for (std::size_t k = 0; k < N; ++k) {
        const auto& pivot = cell[k * N + k];
        if (pivot.sign() < 0 || (!semidefinite && pivot.sign() == 0))
            return false;
        if (pivot.sign() == 0) {
            for (std::size_t i = k + 1; i < N; ++i)
                if (cell[i * N + k].sign() != 0)
                    return false;
            continue;
        }
        for (std::size_t i = k + 1; i < N; ++i) {
            const auto factor = m.div(cell[i * N + k], pivot);
            for (std::size_t j = k + 1; j <= i; ++j) {
                auto& element = cell[i * N + j];
                element = m.sub(element, m.mul(factor, cell[j * N + k]));
            }
        }
    }
    return true;
}

template <std::size_t N>
R symmetry(std::array<R, N * N>& input, const std::array<const R*, 3>& squared_scale,
           BeamSectionSymmetry policy, ReferenceArithmetic& m) {
    if (policy == BeamSectionSymmetry::Exact) {
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t j = i + 1; j < N; ++j) {
                m.charge();
                if (input[i * N + j] != input[j * N + i])
                    partition_fail(core::FailureCode::PrecisionUnresolved);
            }
        return {};
    }
    R square_norm, square_skew;
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j < N; ++j) {
            const auto count = static_cast<std::size_t>(i >= 3) + static_cast<std::size_t>(j >= 3);
            const auto& scale = *squared_scale[count];
            const auto& a = input[i * N + j];
            square_norm = m.add(square_norm, m.mul(m.square(a), scale));
            const auto skew = m.sub(a, input[j * N + i]);
            square_skew = m.add(square_skew, m.mul(m.square(skew), scale));
        }
    const auto eps = m.div(m.constant("1"), m.constant("1000000000000"));
    if (square_norm.sign() <= 0 || m.compare(square_skew, m.mul(m.square(eps), square_norm)) > 0)
        partition_fail(invalid);
    const auto two = m.constant("2");
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = i + 1; j < N; ++j) {
            auto value = m.div(m.add(input[i * N + j], input[j * N + i]), two);
            input[j * N + i] = m.copy(value);
            input[i * N + j] = std::move(value);
        }
    return m.div(square_skew, m.mul(m.constant("4"), square_norm));
}

} // namespace

void check_beam_central_inertia(const BeamMatrix3& inertia, ReferenceArithmetic& m) {
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < i; ++j)
            if (inertia[3 * i + j] != inertia[3 * j + i])
                partition_fail(invalid);
    const auto one = m.constant("1");
    if (!positive<3>(inertia, false, one, m))
        partition_fail(invalid);
    const auto trace = m.add(m.add(inertia[0], inertia[4]), inertia[8]);
    const auto two = m.constant("2");
    BeamMatrix3 triangle;
    for (std::size_t i = 0; i < triangle.size(); ++i) {
        const auto x = m.mul(two, inertia[i]);
        triangle[i] = i % 4 == 0 ? m.sub(trace, x) : m.neg(x);
    }
    // Every eigenvalue of trace(Jc) I - 2 Jc is nonnegative exactly
    // when the corresponding principal moments satisfy the triangle bounds.
    if (!positive<3>(triangle, true, one, m))
        partition_fail(invalid);
}

namespace {
void spatial(BeamSectionData& data, ReferenceArithmetic& m) {
    const auto xi = data.line_density.times_pi;
    const auto& mass = data.line_density.rational;
    const auto& c = data.center;
    std::array<R, 9> spin;
    spin[1] = m.neg(c[2]);
    spin[2] = m.copy(c[1]);
    spin[3] = m.copy(c[2]);
    spin[5] = m.neg(c[0]);
    spin[6] = m.neg(c[1]);
    spin[7] = m.copy(c[0]);
    const auto radius2 = m.add(m.add(m.square(c[0]), m.square(c[1])), m.square(c[2]));
    for (std::size_t i = 0; i < 3; ++i) {
        data.spatial_inertia[i * 6 + i] = {m.copy(mass), xi};
        for (std::size_t j = 0; j < 3; ++j) {
            const auto skew_mass = m.mul(mass, spin[i * 3 + j]);
            data.spatial_inertia[i * 6 + j + 3] = {m.neg(skew_mass), xi};
            data.spatial_inertia[(i + 3) * 6 + j] = {m.copy(skew_mass), xi};
            const auto cc = m.mul(c[i], c[j]);
            const auto arm = i == j ? m.sub(radius2, cc) : m.neg(cc);
            const auto moment = m.mul(mass, arm);
            const auto& jc = data.centroid_inertia[i * 3 + j];
            data.spatial_inertia[(i + 3) * 6 + j + 3] = {m.add(jc.rational, moment), xi};
        }
    }
}

R shear(const BeamIsotropicSection& q, ReferenceArithmetic& m) {
    const auto one = m.constant("1");
    const auto factor = m.add(one, q.poisson);
    const auto two = m.constant("2");
    if (q.young.sign() <= 0 || q.density.sign() <= 0 || factor.sign() <= 0 ||
        m.compare(m.mul(two, q.poisson), one) >= 0 || q.shear_area[0].sign() <= 0 ||
        q.shear_area[1].sign() <= 0)
        partition_fail(invalid);
    return m.div(q.young, m.mul(two, factor));
}

BeamSectionData isotropic(const BeamIsotropicSection& q, const R& area, const R& y, const R& z,
                          const R& torsion, bool times_pi, ReferenceArithmetic& m) {
    const auto g = shear(q, m);
    BeamSectionData out;
    out.stiffness[0] = {m.mul(q.young, area), times_pi};
    out.stiffness[7] = {m.mul(g, q.shear_area[0]), false};
    out.stiffness[14] = {m.mul(g, q.shear_area[1]), false};
    out.stiffness[21] = {m.mul(g, torsion), times_pi};
    out.stiffness[28] = {m.mul(q.young, y), times_pi};
    out.stiffness[35] = {m.mul(q.young, z), times_pi};
    out.line_density = {m.mul(q.density, area), times_pi};
    out.centroid_inertia[0] = {m.mul(q.density, m.add(y, z)), times_pi};
    out.centroid_inertia[4] = {m.mul(q.density, y), times_pi};
    out.centroid_inertia[8] = {m.mul(q.density, z), times_pi};
    return out;
}
} // namespace

BeamSectionData beam_matrix_section(BeamMatrix k, R mass, BeamVector center, BeamMatrix3 inertia,
                                    std::array<R, 2> envelope, const R& arc_length,
                                    BeamSectionSymmetry policy, ReferenceArithmetic& m) {
    if (mass.sign() <= 0 || envelope[0].sign() <= 0 || envelope[1].sign() <= 0)
        partition_fail(invalid);
    const auto one = m.constant("1");
    const auto inv2 = m.div(one, m.square(arc_length));
    const auto inv4 = m.square(inv2);
    BeamSectionData result;
    result.stiffness_correction_squared = symmetry<6>(k, {&one, &inv2, &inv4}, policy, m);
    result.inertia_correction_squared = symmetry<3>(inertia, {&one, &one, &one}, policy, m);
    if (!positive<6>(k, false, one, m))
        partition_fail(invalid);
    const auto bound = m.div(m.constant("999999999999"), m.constant("1000000000000"));
    // K - tau diag(K) is positive iff the normalized eigenvalue is > tau,
    // including when the same positive arc scale is introduced in K.
    if (!positive<6>(k, false, bound, m))
        partition_fail(core::FailureCode::PrecisionUnresolved);
    check_beam_central_inertia(inertia, m);
    result.line_density = {std::move(mass), false};
    result.center = std::move(center);
    result.envelope = std::move(envelope);
    for (std::size_t i = 0; i < k.size(); ++i)
        result.stiffness[i] = {std::move(k[i]), false};
    for (std::size_t i = 0; i < inertia.size(); ++i)
        result.centroid_inertia[i] = {std::move(inertia[i]), false};
    return result;
}

BeamSectionData beam_circle_section(const BeamIsotropicSection& q, const R& radius,
                                    ReferenceArithmetic& m) {
    if (radius.sign() <= 0)
        partition_fail(invalid);
    const auto area = m.square(radius);
    const auto r4 = m.square(area);
    const auto moment = m.div(r4, m.constant("4"));
    auto out = isotropic(q, area, moment, moment, m.div(r4, m.constant("2")), true, m);
    out.envelope = {m.copy(radius), m.copy(radius)};
    return out;
}

BeamSectionData beam_rectangle_section(const BeamIsotropicSection& q, const std::array<R, 2>& sides,
                                       const R& torsion, ReferenceArithmetic& m) {
    if (sides[0].sign() <= 0 || sides[1].sign() <= 0 || torsion.sign() <= 0)
        partition_fail(invalid);
    const auto area = m.mul(sides[0], sides[1]);
    const auto twelfth_area = m.div(area, m.constant("12"));
    const auto y = m.mul(twelfth_area, m.square(sides[1]));
    const auto z = m.mul(twelfth_area, m.square(sides[0]));
    auto out = isotropic(q, area, y, z, torsion, false, m);
    const auto two = m.constant("2");
    out.envelope = {m.div(sides[0], two), m.div(sides[1], two)};
    return out;
}

void beam_scale_section(BeamSectionData& data, const R& arc_scale, ReferenceArithmetic& m) {
    for (auto& k : data.stiffness)
        k.rational = m.div(k.rational, arc_scale);
    data.line_density.rational = m.mul(data.line_density.rational, arc_scale);
    for (auto& j : data.centroid_inertia)
        j.rational = m.mul(j.rational, arc_scale);
    spatial(data, m);
}

void check_beam_viscosity(const BeamMatrix& c, ReferenceArithmetic& m) {
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < i; ++j) {
            m.charge();
            if (!(c[i * 6 + j] == c[j * 6 + i]))
                partition_fail(invalid);
        }
    if (!positive<6>(c, true, m.constant("1"), m))
        partition_fail(invalid);
}
} // namespace uvlas::structure::detail
