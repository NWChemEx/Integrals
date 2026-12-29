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
#include "eri_pair.hpp"

/** @file eri_md.hpp
 *
 *  McMurchie-Davidson's algorithm for electron repulsion integrals. Each pair
 *  of primitives is expanded in Hermite Gaussians on its center (nuclear.hpp),
 *  and
 *
 *      (ab|cd) = 2 pi^(5/2) / (p q sqrt(p + q))
 *                sum_tuv E^ab_tuv sum_t'u'v' (-1)^(t'+u'+v') E^cd_t'u'v'
 *                R_(t+t')(u+u')(v+v')(rho, P - Q),  rho = p q / (p + q).
 *
 *  For each pair of bra primitives, the ket's expansion is contracted first,
 *  summed over the ket primitives, and then the bra's.
 */

namespace integrals::vibe_ints::detail {

/** For a bra of Hermite order up to L1 and a ket of angular momenta lc, ld:
 *  the index in Hermite<L1 + lc + ld> of the sum of bra Hermite index h1 and
 *  the j-th entry of the ket's EPattern, at [h1 * nnz + j].
 */
inline const std::vector<unsigned short>& ket_index(int L1, unsigned lc,
                                                    unsigned ld) {
    static const auto tables = [] {
        std::array<std::vector<unsigned short>, 7 * 16> r;
        std::vector<std::array<int, 3>> tuv(n_hermite(12));
        for(int t = 0; t <= 12; ++t)
            for(int u = 0; t + u <= 12; ++u)
                for(int w = 0; t + u + w <= 12; ++w)
                    tuv[Hermite<12>::index(t, u, w)] = {t, u, w};
        for(int L1 = 0; L1 <= 6; ++L1)
            for(unsigned cd = 0; cd < 16; ++cd) {
                const auto& P = e_pattern(cd / 4, cd % 4);
                auto& v       = r[L1 * 16 + cd];
                for(int h1 = 0; h1 < n_hermite(L1); ++h1)
                    for(auto h2 : P.h) {
                        const auto& x = tuv[h1];
                        const auto& y = tuv[h2];
                        v.push_back(
                          static_cast<unsigned short>(Hermite<12>::index(
                            x[0] + y[0], x[1] + y[1], x[2] + y[2])));
                    }
            }
        return r;
    }();
    return tables[L1 * 16 + lc * 4 + ld];
}

/** R_tuv(alpha, X) for t + u + v <= L: R^m_000 = (-2 alpha)^m F_m(alpha X^2),
 *  and R^m_{t+1} = t R^{m+1}_{t-1} + X_t R^{m+1}_t (see add_hermite_coulomb).
 */
template<int L>
inline void hermite_coulomb(const double* boys_data, double alpha,
                            const double (&X)[3], double (&r)[Hermite<L>::n]) {
    using H        = Hermite<L>;
    const double T = alpha * (X[0] * X[0] + X[1] * X[1] + X[2] * X[2]);
    double f[L + 1][1];
    const double Tv[1] = {T};
    boys<L, 1>(boys_data, Tv, f);
    double scale = 1.0;
    double sc[L + 1];
    for(int m = 0; m <= L; ++m) {
        sc[m] = scale;
        scale *= -2.0 * alpha;
    }
    for(int m = L; m >= 0; --m) {
        for(int k = H::below(L - m + 1) - 1; k > 0; --k) {
            const auto& s = H::step[k];
            r[k] = X[s.dir] * r[s.one] + (s.c == 0.0 ? 0.0 : s.c * r[s.two]);
        }
        r[0] = sc[m] * f[m][0];
    }
}

/// The largest number of Cartesian pairs of two shells.
inline constexpr int eri_max_ncd = 100;

/** Adds the block (ab|cd) of the pairs @p bra and @p ket to @p out, a
 *  row-major nab x ncd matrix. Quartets of primitives whose bound is below
 *  @p thr are dropped. L is the sum of the four angular momenta.
 */
template<int L>
inline void md_kernel(const EriPair& bra, const EriPair& ket, double thr,
                      const double* boys_data, double* out) {
    constexpr double c       = 34.986836655249725693; // 2 pi^(5/2)
    const int L1             = static_cast<int>(bra.la + bra.lb);
    const int n1             = n_hermite(L1);
    const auto& pb           = e_pattern(bra.la, bra.lb);
    const auto& pk           = e_pattern(ket.la, ket.lb);
    const unsigned short* FT = ket_index(L1, ket.la, ket.lb).data();
    const int nb             = static_cast<int>(pb.h.size());
    const int nk             = static_cast<int>(pk.h.size());
    const int nab = static_cast<int>(bra.nab), ncd = static_cast<int>(ket.nab);
    double Y[n_hermite(6) * eri_max_ncd];
    double R[Hermite<L>::n];
    for(unsigned i = 0; i < bra.size(); ++i) {
        bool any = false;
        for(unsigned k = 0; k < ket.size(); ++k) {
            if(std::min(bra.S[i] * ket.V[k], bra.V[i] * ket.S[k]) < thr)
                continue;
            if(!any) std::fill(Y, Y + n1 * ncd, 0.0);
            any            = true;
            const double p = bra.p[i], q = ket.p[k];
            double X[3];
            for(int d = 0; d < 3; ++d)
                X[d] = (bra.near(i)[d] - ket.near(k)[d]) +
                       bra.shift[i] * bra.AB[d] - ket.shift[k] * ket.AB[d];
            hermite_coulomb<L>(boys_data, p * q / (p + q), X, R);
            const double pre =
              c / (p * q * std::sqrt(p + q)) * bra.K[i] * ket.K[k];
            const double* es = &ket.Es[std::size_t(k) * nk];
            for(int h1 = 0; h1 < n1; ++h1) {
                const unsigned short* ft = FT + h1 * nk;
                double* y                = Y + h1 * ncd;
                for(int cd = 0; cd < ncd; ++cd) {
                    double s = 0.0;
                    for(unsigned j = pk.start[cd]; j < pk.start[cd + 1]; ++j)
                        s += R[ft[j]] * es[j];
                    y[cd] += pre * s;
                }
            }
        }
        if(!any) continue;
        const double* eu = &bra.Eu[std::size_t(i) * nb];
        for(int ab = 0; ab < nab; ++ab) {
            double* o = out + ab * ncd;
            for(unsigned j = pb.start[ab]; j < pb.start[ab + 1]; ++j) {
                const double e  = eu[j];
                const double* y = Y + pb.h[j] * ncd;
                for(int cd = 0; cd < ncd; ++cd) o[cd] += e * y[cd];
            }
        }
    }
}

template<int... L>
constexpr std::array<eri_kernel_t, sizeof...(L)> eri_kernel_table(
  std::integer_sequence<int, L...>) {
    return {&md_kernel<L>...};
}

/// The kernel for the sum of the four angular momenta, up to 12.
inline constexpr auto md_kernels =
  eri_kernel_table(std::make_integer_sequence<int, 13>{});

} // namespace integrals::vibe_ints::detail
