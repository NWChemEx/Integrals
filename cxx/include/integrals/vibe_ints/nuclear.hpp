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
#include "boys.hpp"
#include "overlap.hpp"

/** @file nuclear.hpp
 *
 *  Nuclear attraction integrals, -sum_C Z_C <a| 1 / |r - C| |b>, over
 *  contracted Cartesian Gaussians, L <= 3.
 *
 *  Accuracy contract: every element of the result, summed over the nuclei, is
 *  within `tau`, in hartree, of the exact integral of the libint-normalized
 *  basis functions (see shell.hpp).
 *
 *  The error has two sources:
 *
 *  - Screening. For primitives with total angular momentum n, wherever the
 *    nucleus C is (LeanEST `LeanEST/Approx/NuclearScreening.lean`),
 *
 *        |<a| 1 / |r - C| |b>| <= (2 pi / p) g_n (R + s_n)^n exp(-mu R^2),
 *        s_n = (1 + sqrt(n / (2 e))) p^(-1/2).
 *
 *    This is the overlap's bound with other constants, so overlap.hpp turns
 *    it, times the sum of |Z_C|, into a cutoff distance for each pair of
 *    primitives. The dropped terms of any element sum to less than tau / 4.
 *    A pair is kept or dropped for all nuclei at once, since the attraction
 *    decays only as 1 / |r - C|.
 *  - Rounding, and the approximate Boys functions (see boys.hpp). For charges
 *    which sum to 42 it was measured to be about 1e-14 hartree for exponents
 *    near 1, and 2e-12 for exponents of 1e5. As for the overlap, the contract
 *    does not cover contractions whose primitives nearly cancel.
 *
 *  For each pair of primitives, the McMurchie-Davidson algorithm expands the
 *  product of the two in Hermite Gaussians on its center P,
 *
 *      <a| 1 / |r - C| |b> = (2 pi / p) sum_tuv E_t E_u E_v R_tuv(P - C),
 *
 *  where only R depends on the nucleus. Hence the sum over nuclei is over the
 *  few R_tuv, several nuclei at once, and the rest of the work is done once.
 *
 *  There is only the planned path. A path without setup would help only for a
 *  few atoms: for one water molecule, setup is about half of the run time.
 */

namespace integrals::vibe_ints {

/// A point charge: its position, in bohr, and its charge.
struct PointCharge {
    std::array<double, 3> center;
    double charge;
};

/// Options for nuclear_matrix.
struct NuclearOptions {
    /// Absolute tolerance on every element, in hartree.
    double tau = 1.0e-7;
};

namespace detail {

/// (t, u, v) with t + u + v <= L, by increasing t + u + v.
template<int L>
struct Hermite {
    static constexpr int n = (L + 1) * (L + 2) * (L + 3) / 6;
    /// Number of (t, u, v) with t + u + v < N.
    static constexpr int below(int N) { return N * (N + 1) * (N + 2) / 6; }
    static constexpr int index(int t, int u, int v) {
        const int N = t + u + v, r = u + v;
        return below(N) + r * (r + 1) / 2 + v;
    }
    /** How R_tuv follows from lower orders: lowering direction dir once gives
     *  entry one, and twice entry two, with coefficient c (zero if absent).
     */
    struct Step {
        int dir, one, two;
        double c;
    };
    static constexpr auto make() {
        std::array<Step, n> r{};
        for(int N = 1; N <= L; ++N)
            for(int t = N; t >= 0; --t)
                for(int u = N - t; u >= 0; --u) {
                    int k[3] = {t, u, N - t - u}, d = -1;
                    // The smallest nonzero order: when it is 1, c = 0.
                    for(int i = 0; i < 3; ++i)
                        if(k[i] > 0 && (d < 0 || k[i] < k[d])) d = i;
                    Step& s = r[index(k[0], k[1], k[2])];
                    s.dir   = d;
                    s.c     = --k[d];
                    s.one   = index(k[0], k[1], k[2]);
                    if(k[d] > 0) {
                        --k[d];
                        s.two = index(k[0], k[1], k[2]);
                    }
                }
        return r;
    }
    static constexpr auto step = make();
};

/// Nuclei processed at once.
inline constexpr int nuclei_width = 8;

/** Adds sum_C Z_C R_tuv(P - C), over a chunk of nuclei, to @p sum. @p x, @p y,
 *  and @p z hold P - C, and @p Z the charges.
 *
 *  With R^m_000 = (-2p)^m F_m(p |P - C|^2), and X the component of P - C
 *  along the lowered direction, R^m_{t+1} = t R^{m+1}_{t-1} + X R^{m+1}_t.
 *  Only R^0 is needed, so each m overwrites the last, highest orders first.
 */
template<int L>
inline void add_hermite_coulomb(const double* boys_data, double p,
                                const double (&X)[3][nuclei_width],
                                const double* Z, double (&sum)[Hermite<L>::n]) {
    constexpr int W = nuclei_width;
    using H         = Hermite<L>;
    double T[W], f[L + 1][W], r[H::n][W];
#pragma omp simd
    for(int i = 0; i < W; ++i)
        T[i] = p * (X[0][i] * X[0][i] + X[1][i] * X[1][i] + X[2][i] * X[2][i]);
    boys<L, W>(boys_data, T, f);
    double scale[L + 1];
    scale[0] = 1.0;
    for(int m = 0; m < L; ++m) scale[m + 1] = -2.0 * p * scale[m];
    for(int m = L; m >= 0; --m) {
        for(int k = H::below(L - m + 1) - 1; k > 0; --k) {
            const auto& s   = H::step[k];
            const double* x = X[s.dir];
            if(s.c == 0.0) {
#pragma omp simd
                for(int i = 0; i < W; ++i) r[k][i] = x[i] * r[s.one][i];
            } else {
#pragma omp simd
                for(int i = 0; i < W; ++i)
                    r[k][i] = x[i] * r[s.one][i] + s.c * r[s.two][i];
            }
        }
#pragma omp simd
        for(int i = 0; i < W; ++i) r[0][i] = scale[m] * f[m][i];
    }
    for(int k = 0; k < H::n; ++k) {
        double t = 0.0;
#pragma omp simd reduction(+ : t)
        for(int i = 0; i < W; ++i) t += Z[i] * r[k][i];
        sum[k] += t;
    }
}

/** The coefficients which expand (x - A)^i (x - B)^j exp(-p (x - P)^2) in the
 *  Hermite Gaussians (d/dP)^t exp(-p (x - P)^2), as e[i][j][t]. @p pa is
 *  P - A, @p pb is P - B, and @p o is 1 / (2 p).
 */
template<int LA, int LB>
inline void hermite_table(double pa, double pb, double o,
                          double (&e)[LA + 1][LB + 1][LA + LB + 1]) {
    // The coefficients of (x - A) or (x - B) times an expansion in t < n.
    auto raise = [o](double c, const double* from, int n, double* to) {
        for(int t = 0; t <= n; ++t)
            to[t] = (t > 0 ? o * from[t - 1] : 0.0) +
                    (t < n ? c * from[t] : 0.0) +
                    (t + 1 < n ? (t + 1) * from[t + 1] : 0.0);
    };
    e[0][0][0] = 1.0;
    for(int i = 0; i < LA; ++i) raise(pa, e[i][0], i + 1, e[i + 1][0]);
    for(int i = 0; i <= LA; ++i)
        for(int j = 0; j < LB; ++j) raise(pb, e[i][j], i + j + 1, e[i][j + 1]);
}

/// What makes the planned path compute nuclear attractions (see OverlapOp).
class NuclearOp {
public:
    explicit NuclearOp(const std::vector<PointCharge>& charges) :
      m_boys_(boys_table()) {
        constexpr std::size_t W = nuclei_width;
        m_n_                    = (charges.size() + W - 1) / W * W;
        for(auto& x : m_x_) x.assign(m_n_, 0.0);
        m_Z_.assign(m_n_, 0.0); // padded with zero charges
        for(std::size_t c = 0; c < charges.size(); ++c) {
            for(int d = 0; d < 3; ++d) m_x_[d][c] = charges[c].center[d];
            m_Z_[c] = charges[c].charge;
            m_total_ += std::abs(charges[c].charge);
        }
    }

    double cutoff(unsigned la, unsigned lb, double a, double b, double M,
                  double thr) const {
        constexpr double pi    = 3.14159265358979323846;
        constexpr double oo_2e = 0.18393972058572116080; // 1 / (2 e)
        const unsigned n       = la + lb;
        const double p         = a + b;
        // (2 pi / p) = 2 sqrt(p / pi) (pi / p)^(3/2)
        return cutoff_r2(M * 2.0 * std::sqrt(p / pi) * m_total_, n,
                         (1.0 + std::sqrt(n * oo_2e)) / std::sqrt(p), a * b / p,
                         thr);
    }

    template<int LA, int LB, typename VT>
    void values(const TypePair& T, unsigned q, double eq, const double* A,
                const double* B, const double* AB, VT* v) const {
        constexpr int L        = LA + LB;
        constexpr int W        = nuclei_width;
        constexpr int NB       = Cart<LB>::n;
        constexpr double oo_pi = 0.31830988618379067154;
        using H                = Hermite<L>;
        const double o = T.oo2p[q], fa = T.fa[q], fb = T.fb[q], p = 0.5 / o;
        // P - C is computed as (A - C) + (P - A) if P is closer to A than to
        // B, and from B otherwise. Rounding P itself would lose digits: with
        // exponents of 1e5, the integrals vary quickly with P - C.
        const double* near = fa >= fb ? A : B;
        const double shift = fa >= fb ? -fb : fa;
        double R[H::n]     = {};
        for(std::size_t c = 0; c < m_n_; c += W) {
            double X[3][W];
            for(int d = 0; d < 3; ++d)
                for(int i = 0; i < W; ++i)
                    X[d][i] = (near[d] - m_x_[d][c + i]) + shift * AB[d];
            add_hermite_coulomb<L>(m_boys_, p, X, &m_Z_[c], R);
        }
        // eq is multiplied by (pi / p)^(3/2) later, but -2 pi / p is wanted.
        const double w = -2.0 * std::sqrt(p * oo_pi) * eq;
        if constexpr(L == 0) {
            v[0] = static_cast<VT>(w * R[0]);
            return;
        }
        double e[3][LA + 1][LB + 1][L + 1];
        for(int d = 0; d < 3; ++d)
            hermite_table<LA, LB>(-fb * AB[d], fa * AB[d], o, e[d]);
        // One direction at a time: z, then y, then x.
        for(int az = 0; az <= LA; ++az)
            for(int bz = 0; bz <= LB; ++bz) {
                const int Lz = L - az - bz;
                double hz[L + 1][L + 1]; // [t][u], for t + u <= Lz
                for(int t = 0; t <= Lz; ++t)
                    for(int u = 0; t + u <= Lz; ++u) {
                        double s = 0.0;
                        for(int k = 0; k <= az + bz; ++k)
                            s += e[2][az][bz][k] * R[H::index(t, u, k)];
                        hz[t][u] = w * s;
                    }
                for(int ay = 0; ay <= LA - az; ++ay)
                    for(int by = 0; by <= LB - bz; ++by) {
                        const int ax = LA - az - ay, bx = LB - bz - by;
                        double s = 0.0;
                        for(int t = 0; t <= ax + bx; ++t) {
                            double hy = 0.0;
                            for(int k = 0; k <= ay + by; ++k)
                                hy += e[1][ay][by][k] * hz[t][k];
                            s += e[0][ax][bx][t] * hy;
                        }
                        const int x   = (ay + az) * (ay + az + 1) / 2 + az;
                        const int y   = (by + bz) * (by + bz + 1) / 2 + bz;
                        v[x * NB + y] = static_cast<VT>(s);
                    }
            }
    }

private:
    const double* m_boys_;
    std::size_t m_n_ = 0;                    // nuclei, padded
    std::array<std::vector<double>, 3> m_x_; // [direction][nucleus]
    std::vector<double> m_Z_;
    double m_total_ = 0.0; // sum of |Z|
};

} // namespace detail

/** @brief Computes the nuclear attraction matrix.
 *
 *  @param[in] shells The basis, as raw basis-set data.
 *  @param[in] charges The nuclei. An electron is attracted to positive ones.
 *  @param[out] V Row-major storage for the nbf x nbf matrix, with leading
 *              dimension @p ld. It must be zero on entry: blocks which are
 *              screened out are not written.
 *  @param[in] ld Leading dimension of @p V.
 *  @param[in] opts Options, including the tolerance.
 *
 *  @throw std::invalid_argument if a shell is malformed.
 */
inline void nuclear_matrix(const std::vector<Shell>& shells,
                           const std::vector<PointCharge>& charges, double* V,
                           std::size_t ld, const NuclearOptions& opts = {}) {
#ifdef _OPENMP
    const int max_threads = omp_get_max_threads();
#else
    const int max_threads = 1;
#endif
    // At least 5 ns per pair of primitives and nucleus.
    double np = 0.0;
    for(const auto& s : shells) np += s.exponents.size();
    const double work_us = 5e-3 * 0.5 * np * np * charges.size();
    detail::planned_matrix<detail::NuclearOp>(
      shells, V, ld, 0.5 * opts.tau, 0.0,
      detail::best_threads(work_us, max_threads).second,
      detail::NuclearOp(charges));
}

} // namespace integrals::vibe_ints
