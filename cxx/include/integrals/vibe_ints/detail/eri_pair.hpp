/*
 * Copyright 2026 NWChemEx-Project
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 * http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#pragma once
#include "../nuclear.hpp"
#include <array>
#include <utility>
#include <vector>

/** @file eri_pair.hpp
 *
 *  The data of a pair of shells which the algorithms for electron repulsion
 *  integrals share, and the screening bounds of its pairs of primitives (see
 *  eri.hpp).
 */

namespace integrals::vibe_ints::detail {

/// The data of an ordered pair of shells which does not depend on the other
/// pair. Only the pairs of primitives which can survive screening are kept.
struct EriPair {
    // What the kernels read for every quartet first, in the first cache
    // lines.
    unsigned la = 0, lb = 0, nab = 0, nh = 0; // Cartesian pairs, Hermites
    double Smax = 0.0, Vmax = 0.0;
    double Smin = 0.0, Vmin = 0.0; // over the kept pairs of primitives
    double nprim = 0.0;            // primitives of a times primitives of b
    std::array<double, 3> AB{};
    std::vector<double> p;    // exponents of the pairs of primitives
    std::vector<double> aos;  // see below
    std::vector<double> S, V; // the bounds of the file comment
    std::array<double, 3> A{}, B{};
    std::vector<unsigned char> near_b; // whether P is closer to B than to A
    std::vector<double> shift;         // P = near + shift * AB
    std::vector<double> fb;            // beta / p: P - A = -fb * AB
    std::vector<double> K;             // c_a c_b exp(-mu R^2)
    // For the recurrence kernels: P - A = PA, P = near + off, 1 / (2p), and
    // sqrt(2 pi^(5/2)) K / p. aos has eight doubles for each pair of
    // primitives, what the recurrence kernels' SIMD lanes read of it: P, -fb,
    // p, sqrt(2 pi^(5/2)) K / p, 1 / (2p) and 0 (see aos_record). PA is -fb
    // times AB.
    std::vector<std::array<double, 3>> PA, off;
    std::vector<double> i2p, Kp;
    std::vector<double> Eu, Es; // [prim pair][nonzero], see EPattern
    unsigned size() const { return static_cast<unsigned>(p.size()); }
    /// Pair of primitives i in aos: P_x, P_y, P_z, -fb, p, Kp, i2p, 0.
    const double* aos_record(unsigned i) const {
        return aos.data() + std::size_t(i) * 8;
    }
    /// The center P of primitive pair i is closer to.
    const double* near(unsigned i) const {
        return near_b[i] ? B.data() : A.data();
    }
};

/// The bounds S and V, without |c_a c_b|, of a pair of primitives.
inline std::pair<double, double> eri_pair_bounds(unsigned n, double a, double b,
                                                 double R2) {
    constexpr double pi    = 3.14159265358979323846;
    constexpr double oo_2e = 0.18393972058572116080; // 1 / (2 e)
    const double p = a + b, R = std::sqrt(R2), isp = 1.0 / std::sqrt(p);
    const double e = std::exp(-a * b / p * R2) * gfac[n];
    const double S = pi32 / (p * std::sqrt(p)) * std::pow(R + isp, n) * e;
    const double V =
      2.0 * pi / p * std::pow(R + (1.0 + std::sqrt(n * oo_2e)) * isp, n) * e;
    return {S, V};
}

/** Where the Hermite expansion of a pair of shells can be nonzero: for each
 *  Cartesian pair ab, the Hermite indices h[start[ab]] to h[start[ab + 1] - 1]
 *  of Hermite<l_a + l_b>, (t, u, v) with t <= a_x + b_x, and so on.
 */
struct EPattern {
    std::vector<unsigned> start;
    std::vector<unsigned short> h;
};

template<int LA, int LB>
inline EPattern make_e_pattern() {
    EPattern P;
    P.start.push_back(0);
    for(int ia = 0; ia < Cart<LA>::n; ++ia)
        for(int ib = 0; ib < Cart<LB>::n; ++ib) {
            const auto& pa = Cart<LA>::pw[ia];
            const auto& pb = Cart<LB>::pw[ib];
            for(int t = 0; t <= pa[0] + pb[0]; ++t)
                for(int u = 0; u <= pa[1] + pb[1]; ++u)
                    for(int v = 0; v <= pa[2] + pb[2]; ++v)
                        P.h.push_back(static_cast<unsigned short>(
                          Hermite<LA + LB>::index(t, u, v)));
            P.start.push_back(static_cast<unsigned>(P.h.size()));
        }
    return P;
}

/// The EPattern of every pair of angular momenta, built on first use.
inline const EPattern& e_pattern(unsigned la, unsigned lb) {
    static const std::array<EPattern, 16> t = {
      make_e_pattern<0, 0>(), make_e_pattern<0, 1>(), make_e_pattern<0, 2>(),
      make_e_pattern<0, 3>(), make_e_pattern<1, 0>(), make_e_pattern<1, 1>(),
      make_e_pattern<1, 2>(), make_e_pattern<1, 3>(), make_e_pattern<2, 0>(),
      make_e_pattern<2, 1>(), make_e_pattern<2, 2>(), make_e_pattern<2, 3>(),
      make_e_pattern<3, 0>(), make_e_pattern<3, 1>(), make_e_pattern<3, 2>(),
      make_e_pattern<3, 3>()};
    return t[la * 4 + lb];
}

/** Fills the Hermite expansion of every pair of primitives of @p P which
 *  @p keep accepts. @p ca and @p cb are the normalized coefficients.
 */
template<int LA, int LB, typename Keep>
inline void eri_pair_fill(EriPair& P, const Shell& a, const Shell& b,
                          const std::vector<double>& ca,
                          const std::vector<double>& cb, Keep&& keep) {
    constexpr int L  = LA + LB;
    constexpr int NA = Cart<LA>::n, NB = Cart<LB>::n;
    using H   = Hermite<L>;
    P.la      = LA;
    P.lb      = LB;
    P.nab     = NA * NB;
    P.nh      = H::n;
    P.nprim   = double(a.exponents.size()) * b.exponents.size();
    double R2 = 0.0;
    for(int d = 0; d < 3; ++d) {
        P.A[d]  = a.center[d];
        P.B[d]  = b.center[d];
        P.AB[d] = a.center[d] - b.center[d];
        R2 += P.AB[d] * P.AB[d];
    }
    for(std::size_t i = 0; i < ca.size(); ++i)
        for(std::size_t j = 0; j < cb.size(); ++j) {
            const double x = a.exponents[i], y = b.exponents[j], p = x + y;
            const double c = std::abs(ca[i] * cb[j]);
            auto [S, V]    = eri_pair_bounds(L, x, y, R2);
            S *= c;
            V *= c;
            if(!keep(S, V)) continue;
            const double fa = x / p, fb = y / p;
            P.p.push_back(p);
            P.near_b.push_back(fa >= fb ? 0 : 1);
            P.shift.push_back(fa >= fb ? -fb : fa);
            P.fb.push_back(fb);
            P.K.push_back(ca[i] * cb[j] * std::exp(-x * y / p * R2));
            {
                constexpr double sqrt_c = 5.914967172795613; // sqrt(2 pi^(5/2))
                const double sh         = fa >= fb ? -fb : fa;
                P.PA.push_back({-fb * P.AB[0], -fb * P.AB[1], -fb * P.AB[2]});
                P.off.push_back({sh * P.AB[0], sh * P.AB[1], sh * P.AB[2]});
                P.i2p.push_back(0.5 / p);
                P.Kp.push_back(sqrt_c * P.K.back() / p);
            }
            P.S.push_back(S);
            P.V.push_back(V);
            P.Smin = P.p.size() == 1 ? S : std::min(P.Smin, S);
            P.Vmin = P.p.size() == 1 ? V : std::min(P.Vmin, V);
            P.Smax = std::max(P.Smax, S);
            P.Vmax = std::max(P.Vmax, V);
            double e[3][LA + 1][LB + 1][L + 1];
            for(int d = 0; d < 3; ++d)
                hermite_table<LA, LB>(-fb * P.AB[d], fa * P.AB[d], 0.5 / p,
                                      e[d]);
            // In the order of make_e_pattern; Es with the ket's sign.
            for(int ia = 0; ia < NA; ++ia)
                for(int ib = 0; ib < NB; ++ib) {
                    const auto& pa = Cart<LA>::pw[ia];
                    const auto& pb = Cart<LB>::pw[ib];
                    for(int t = 0; t <= pa[0] + pb[0]; ++t)
                        for(int u = 0; u <= pa[1] + pb[1]; ++u)
                            for(int v = 0; v <= pa[2] + pb[2]; ++v) {
                                const double x = e[0][pa[0]][pb[0]][t] *
                                                 e[1][pa[1]][pb[1]][u] *
                                                 e[2][pa[2]][pb[2]][v];
                                P.Eu.push_back(x);
                                P.Es.push_back((t + u + v) % 2 ? -x : x);
                            }
                }
        }
    const std::size_t n = P.p.size();
    P.aos.assign(8 * n, 0.0);
    for(std::size_t i = 0; i < n; ++i) {
        const double* c = P.near(static_cast<unsigned>(i));
        double* r       = P.aos.data() + 8 * i;
        for(int d = 0; d < 3; ++d) r[d] = c[d] + P.off[i][d];
        r[3] = -P.fb[i];
        r[4] = P.p[i];
        r[5] = P.Kp[i];
        r[6] = P.i2p[i];
    }
}

/** A kernel: adds the block (ab|cd) of the pairs bra and ket to out, a
 *  row-major nab x ncd matrix, dropping the quartets of primitives whose
 *  bound is below thr.
 */
using eri_kernel_t = void (*)(const EriPair& bra, const EriPair& ket,
                              double thr, const double* boys_data, double* out);

/// The number of (t, u, v) with t + u + v <= L.
constexpr int n_hermite(int L) { return (L + 1) * (L + 2) * (L + 3) / 6; }

} // namespace integrals::vibe_ints::detail
