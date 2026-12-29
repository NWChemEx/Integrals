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
#include "overlap.hpp"

/** @file kinetic.hpp
 *
 *  Kinetic energy integrals, -1/2 <a| nabla^2 |b>, over contracted Cartesian
 *  Gaussians, L <= 3.
 *
 *  Accuracy contract: every element of the result is within `tau`, in
 *  hartree, of the exact integral of the libint-normalized basis functions
 *  (see shell.hpp).
 *
 *  For a pair of primitives, with b the powers of the second one, beta its
 *  exponent, and S the overlap,
 *
 *      T(a, b) = beta (2 l_b + 3) S(a, b)
 *                - sum_k [b_k (b_k - 1) / 2 S(a, b - 2_k)
 *                         + 2 beta^2 S(a, b + 2_k)],
 *
 *  which factorizes into three terms, each a product of one one-dimensional
 *  kinetic energy and two one-dimensional overlaps (LeanEST
 *  `LeanEST/Proofs/Kinetic.lean`).
 *
 *  The error has two sources:
 *
 *  - Screening. Let B_m be overlap.hpp's bound on an overlap with total
 *    angular momentum m. With n = l_a + l_b, the formula above gives
 *
 *        |T| <= beta (2 l_b + 3) B_n + l_b (l_b - 1) / 2 B_{n-2}
 *               + 6 beta^2 B_{n+2}.
 *
 *    A pair of primitives is dropped only when this is below
 *    tau / (4 n_k n_l), so the dropped terms of any element sum to less than
 *    tau / 4 (LeanEST `LeanEST/Approx/KineticScreened.lean`).
 *  - Rounding, which is proportional to the exponents. It is about 1e-10
 *    hartree for exponents of 1e5, so tolerances below about 1e-9 are not
 *    supported for such functions. As for the overlap, the contract does not
 *    cover contractions whose primitives nearly cancel.
 *
 *  The two algorithms are those of overlap.hpp, which this file supplies with
 *  the kinetic energy's cutoffs and primitive integrals.
 */

namespace integrals::vibe_ints {

/// Options for kinetic_matrix.
struct KineticOptions {
    /// Absolute tolerance on every element, in hartree.
    double tau = 1.0e-7;
    /// The algorithm.
    Path path = Path::automatic;
};

namespace detail {

/** An upper bound on the magnitude of every kinetic energy integral of a pair
 *  of primitives, without the factor |c_k c_l| (pi/p)^(3/2) exp(-mu R^2).
 *
 *  @param[in] la, lb The angular momenta.
 *  @param[in] beta The second primitive's exponent.
 *  @param[in] r R + p^(-1/2).
 */
inline double kinetic_bound(unsigned la, unsigned lb, double beta, double r) {
    const unsigned n = la + lb;
    double rn        = 1.0; // r^n, or r^(n - 2) if l_b >= 2
    for(unsigned i = lb < 2 ? 0 : 2; i < n; ++i) rn *= r;
    double low = 0.0;
    if(lb >= 2) {
        low = 0.5 * lb * (lb - 1) * gfac[n - 2] * rn;
        rn *= r * r;
    }
    return low + beta * rn *
                   ((2 * lb + 3) * gfac[n] + 6.0 * beta * gfac[n + 2] * r * r);
}

/** The one-dimensional kinetic energies which follow from the overlaps @p s
 *  of the same direction. @p s is two powers larger for the second function.
 */
template<int LA, int LB>
inline void kinetic_table(double beta, const double (&s)[LA + 1][LB + 3],
                          double (&t)[LA + 1][LB + 1]) {
    for(int i = 0; i <= LA; ++i)
        for(int j = 0; j <= LB; ++j)
            t[i][j] =
              beta * ((2 * j + 1) * s[i][j] - 2.0 * beta * s[i][j + 2]) -
              (j > 1 ? 0.5 * j * (j - 1) * s[i][j - 2] : 0.0);
}

/** The kinetic energy integrals of a pair of primitives, times @p w, added to
 *  @p v. @p b is the second exponent, and with p the sum of both, @p fa and
 *  @p fb are each exponent over p, and @p oo2p is 1 / (2 p).
 */
template<int LA, int LB, typename VT>
inline void add_kinetic(double w, double b, double fa, double fb, double oo2p,
                        const double* AB, VT* v) {
    constexpr int NB   = Cart<LB>::n;
    constexpr auto pa_ = Cart<LA>::pw;
    constexpr auto pb_ = Cart<LB>::pw;
    double s[3][LA + 1][LB + 3], t[3][LA + 1][LB + 1];
    for(int d = 0; d < 3; ++d) {
        os_table<LA, LB + 2>(-fb * AB[d], fa * AB[d], oo2p, s[d]);
        kinetic_table<LA, LB>(b, s[d], t[d]);
    }
    for(int x = 0; x < Cart<LA>::n; ++x)
        for(int y = 0; y < NB; ++y) {
            const auto& i   = pa_[x];
            const auto& j   = pb_[y];
            const double sx = s[0][i[0]][j[0]];
            const double sy = s[1][i[1]][j[1]];
            const double sz = s[2][i[2]][j[2]];
            v[x * NB + y] += static_cast<VT>(
              w * (t[0][i[0]][j[0]] * sy * sz +
                   sx * (t[1][i[1]][j[1]] * sz + sy * t[2][i[2]][j[2]])));
        }
}

/// What makes the planned path compute kinetic energies (see OverlapOp).
struct KineticOp {
    /** The bound is a sum of three terms, in r^(n-2), r^n, and r^(n+2), with
     *  r = R + p^(-1/2). Since r^2 p >= 1, the first is at most p times the
     *  same in r^n. What is left are two bounds of the overlap's form, each
     *  of which gets half of the threshold.
     */
    static double cutoff(unsigned la, unsigned lb, double a, double b, double M,
                         double thr) {
        const unsigned n = la + lb;
        const double p = a + b, s = 1.0 / std::sqrt(p), mu = a * b / p;
        double m = b * (2 * lb + 3);
        if(lb >= 2) m += 0.5 * lb * (lb - 1) * p * gfac[n - 2] / gfac[n];
        return std::max(cutoff_r2(M * m, n, s, mu, 0.5 * thr),
                        cutoff_r2(M * 6.0 * b * b, n + 2, s, mu, 0.5 * thr));
    }

    template<int LA, int LB, typename VT>
    void values(const TypePair& T, unsigned q, double eq, const double*,
                const double*, const double* AB, VT* v) const {
        std::fill(v, v + Cart<LA>::n * Cart<LB>::n, VT(0));
        const double b = T.fb[q] / (2.0 * T.oo2p[q]);
        add_kinetic<LA, LB>(eq, b, T.fa[q], T.fb[q], T.oo2p[q], AB, v);
    }
};

/** The kinetic energy block of shells A and B. The arguments are those of
 *  direct_pair().
 */
template<int LA, int LB>
void kinetic_pair(const Shell& A, const double* ca, const Shell& B,
                  const double* cb, std::size_t ia, std::size_t ib,
                  bool transpose, double tau_drop, double* T, std::size_t ld) {
    constexpr int NA   = Cart<LA>::n;
    constexpr int NB   = Cart<LB>::n;
    const double AB[3] = {A.center[0] - B.center[0], A.center[1] - B.center[1],
                          A.center[2] - B.center[2]};
    const double R2    = AB[0] * AB[0] + AB[1] * AB[1] + AB[2] * AB[2];
    const double R     = std::sqrt(R2);
    const std::size_t npa = A.exponents.size(), npb = B.exponents.size();
    const double thr    = 0.5 * tau_drop / static_cast<double>(npa * npb);
    double acc[NA * NB] = {};
    for(std::size_t k = 0; k < npa; ++k)
        for(std::size_t l = 0; l < npb; ++l) {
            const double a = A.exponents[k], b = B.exponents[l];
            const double op = 1.0 / (a + b);
            const double sp = std::sqrt(op);
            const double w =
              ca[k] * cb[l] * pi32 * sp * sp * sp * fast_exp(-a * b * op * R2);
            if(std::abs(w) * kinetic_bound(LA, LB, b, R + sp) < thr) continue;
            add_kinetic<LA, LB>(w, b, a * op, b * op, 0.5 * op, AB, acc);
        }
    for(int x = 0; x < NA; ++x)
        for(int y = 0; y < NB; ++y) T[(ia + x) * ld + ib + y] = acc[x * NB + y];
    if(transpose)
        for(int y = 0; y < NB; ++y)
            for(int x = 0; x < NA; ++x)
                T[(ib + y) * ld + ia + x] = acc[x * NB + y];
}

inline constexpr direct_t kinetic_kernels[4][4] = {
  {&kinetic_pair<0, 0>, &kinetic_pair<0, 1>, &kinetic_pair<0, 2>,
   &kinetic_pair<0, 3>},
  {&kinetic_pair<1, 0>, &kinetic_pair<1, 1>, &kinetic_pair<1, 2>,
   &kinetic_pair<1, 3>},
  {&kinetic_pair<2, 0>, &kinetic_pair<2, 1>, &kinetic_pair<2, 2>,
   &kinetic_pair<2, 3>},
  {&kinetic_pair<3, 0>, &kinetic_pair<3, 1>, &kinetic_pair<3, 2>,
   &kinetic_pair<3, 3>}};

} // namespace detail

/** @brief Computes the kinetic energy matrix.
 *
 *  @param[in] shells The basis, as raw basis-set data.
 *  @param[out] T Row-major storage for the nbf x nbf matrix, with leading
 *              dimension @p ld. It must be zero on entry: blocks which are
 *              screened out are not written.
 *  @param[in] ld Leading dimension of @p T.
 *  @param[in] opts Options, including the tolerance and the path.
 *
 *  With Path::automatic (the default), the overlap's performance model picks
 *  the path and the number of threads (see detail::choose_path).
 *
 *  @throw std::invalid_argument if a shell is malformed.
 */
inline void kinetic_matrix(const std::vector<Shell>& shells, double* T,
                           std::size_t ld, const KineticOptions& opts = {}) {
#ifdef _OPENMP
    const int max_threads = omp_get_max_threads();
#else
    const int max_threads = 1;
#endif
    detail::PathChoice c{opts.path == Path::direct, max_threads};
    if(opts.path == Path::automatic)
        c = detail::choose_path(shells, max_threads);
    if(c.direct)
        detail::direct_matrix(detail::kinetic_kernels, shells, T, ld,
                              0.5 * opts.tau, c.nthreads);
    else
        detail::planned_matrix<detail::KineticOp>(shells, T, ld, 0.5 * opts.tau,
                                                  0.0, c.nthreads);
}

} // namespace integrals::vibe_ints
