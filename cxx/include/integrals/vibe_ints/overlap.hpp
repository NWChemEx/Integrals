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
#include "detail/fast_exp.hpp"
#include "shell.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

/** @file overlap.hpp
 *
 *  Overlap integrals over contracted Cartesian Gaussians, L <= 3.
 *
 *  Accuracy contract: every element of the result is within `tau` of the
 *  exact overlap of the libint-normalized basis functions (see shell.hpp).
 *  The error budget is split in two:
 *
 *  - `tau / 2` for terms dropped by screening. For primitives k, l of two
 *    shells a, b with total angular momentum n = l_a + l_b, every element of
 *    their block is bounded by (LeanEST `LeanEST/Approx/Screening.lean`)
 *
 *        |c_k c_l| (pi/p)^(3/2) g_n (R + p^(-1/2))^n exp(-mu R^2),
 *
 *    with g_n = 2 Gamma((n+3)/2)/sqrt(pi). A primitive pair is dropped only
 *    when this is below tau / (2 n_k n_l), so the dropped terms of any
 *    element sum to less than tau / 2. For each primitive pair the bound is
 *    turned, ahead of time, into a cutoff distance: beyond it the bound is
 *    decreasing and below the threshold, so screening at run time is a
 *    comparison of squared distances.
 *  - the rest for floating-point rounding. In double precision it is many
 *    orders of magnitude smaller for ordinary basis sets, but it is not
 *    bounded for every input: if the primitives of a contraction nearly
 *    cancel, normalizing it magnifies the rounding error. For example, an s
 *    shell with exponents 1 and 1 + 1e-5 and coefficients 1 and -1 has an
 *    error of about 1e-5. The contract does not cover such shells.
 *
 *  Optionally (OverlapOptions::mixed_precision), `tau / 4` of the rest pays
 *  for summing small terms in single precision. Each term of a contraction
 *  is bounded by B_q, the bound above times the largest contraction weight.
 *  A prim pair goes to the single-precision sum while the B_q sent there
 *  satisfy sum B_q <= (tau / 4) / gamma_{n+2}, gamma_k = k u / (1 - k u),
 *  u = 2^-24, n the number of surviving prim pairs (LeanEST
 *  `LeanEST/Approx/MixedPrecision.lean`). At tau = 1e-7 about half of
 *  ANO-RCC's prim pairs qualify, but the result is no faster: a call sums
 *  only about six of them per element, so zeroing, combining, and storing
 *  the sums costs as much as the multiply-adds, whatever their width.
 *
 *  Speed comes from:
 *  - screening centers, shells, and primitive pairs by distance alone;
 *  - computing, once per pair of shell *types* (same angular momentum,
 *    exponents, and coefficients), everything that does not depend on the
 *    distance between the shells;
 *  - computing the primitive integrals of shells that share a center, an
 *    angular momentum, and exponents (general contractions split into
 *    segmented shells) once, for every member's coefficients;
 *  - one kernel per (l_a, l_b); for general contractions, the contraction
 *    is a small matrix product over prim pairs, register blocked; and
 *  - OpenMP threads over centers, so each thread writes its own rows.
 */

namespace integrals::vibe_ints {

/// Which algorithm computes a matrix.
enum class Path {
    automatic, ///< chosen by a performance model (see choose_path)
    planned,   ///< setup (prepare()) first, then grouped kernels
    direct     ///< no setup: every shell pair on its own
};

/// Options for overlap_matrix.
struct OverlapOptions {
    /// Absolute tolerance on every element.
    double tau = 1.0e-7;
    /** Whether contractions may accumulate provably small terms in single
     *  precision. Off by default: it is correct, but measured no faster
     *  (see the file comment).
     */
    bool mixed_precision = false;
    /// The algorithm; mixed_precision applies to the planned one only.
    Path path = Path::automatic;
};

namespace detail {

inline constexpr double pi32 = 5.56832799683170784528481798212;

/// g_n = 2 Gamma((n + 3) / 2) / sqrt(pi), for n = 0..8.
inline constexpr double gfac[9] = {1.0,
                                   1.1283791670955126, // 2/sqrt(pi)
                                   1.5,
                                   2.2567583341910252, // 4/sqrt(pi)
                                   3.75,
                                   6.7702750025730757, // 12/sqrt(pi)
                                   13.125,
                                   27.081100010292303, // 48/sqrt(pi)
                                   59.0625};

/// Shells of one center which share an angular momentum and exponents.
struct Group {
    unsigned type;
    std::size_t bf_offset; // into Prepared::bfs, one entry per member
};

/// A distinct (l, exponents, normalized coefficients of every member).
struct Type {
    unsigned l, nprim, ncontr;
    std::vector<double> exps;
    std::vector<double> coefs; // [member][prim]
    std::vector<double> maxc;  // per prim, max over members of |c|
};

/// Distance-independent data of a pair of types, prim pairs sorted by
/// decreasing cutoff.
struct TypePair {
    unsigned npp = 0;        // prim pairs that can ever survive
    double r2cut = 0.0;      // max cutoff: beyond it the pair is skipped
    std::vector<double> r2c; // cutoff of each prim pair
    std::vector<double> mu, fa, fb, oo2p;
    std::vector<double> W; // [member pair][prim pair]: c_k c_l (pi/p)^(3/2)
    // Only for general contractions (more than one member pair):
    unsigned nxyp = 0;        // member pairs, padded to a multiple of xy_pad
    std::vector<double> Wq;   // [prim pair][member pair], padded with zeros
    std::vector<float> Wf;    // Wq rounded to single precision
    std::vector<double> M, s; // per prim pair: g_n max|W|, and p^(-1/2)
};

/// Prim pairs (summed over type pairs) above which prepare() is threaded.
inline constexpr std::size_t parallel_min_pp = 1000;

/// Member pairs are padded to a multiple of this.
inline constexpr unsigned xy_pad = 4;

struct Center {
    std::array<double, 3> xyz;
    std::size_t first_group, n_groups;
    unsigned ctype; // index into center types
};

struct Prepared {
    std::vector<Type> types;
    std::vector<TypePair> tpairs; // [ta * ntypes + tb]
    std::vector<Group> groups;
    std::vector<Center> centers;
    std::vector<std::size_t> bfs;
    std::vector<double> ct_r2cut; // [cta * nctypes + ctb]
    std::size_t nctypes = 0;
    std::size_t nbf     = 0;
    unsigned max_npp = 0, max_m2 = 0, max_nxyp = 0;
    double tau_float = 0.0; // rounding budget of single-precision terms
};

/** An R^2 beyond which M g_n (R + s)^n exp(-mu R^2) < thr for every larger
 *  R as well. It need not be the smallest such R^2, only a safe one.
 *
 *  With L = ln(M g_n / (thr / 2)) (half the threshold, so rounding cannot
 *  matter), the bound is below thr / 2 where
 *  excess(R) = mu R^2 - n ln(R + s) - L >= 0. Since ln x <= ln c + x/c - 1
 *  for any c > 0 (the tangent at c), excess(R) >= mu R^2 - (n/c) R - K with
 *  K = L + n (ln c + s/c - 1), a quadratic whose larger root R+ is a safe
 *  cutoff, provided it is also past R0 = sqrt(n / (2 mu)), beyond which the
 *  bound decreases. c = sqrt(L / mu) + s, the root without the logarithm,
 *  keeps the tangent close to the root, so R+ is close to the smallest
 *  cutoff.
 */
inline double cutoff_r2(double M, unsigned n, double s, double mu, double thr) {
    const double L = std::log(M * gfac[n] / (0.5 * thr));
    if(n == 0) return L > 0 ? L / mu : 0.0;
    const double R0 = std::sqrt(n / (2.0 * mu));
    const double c  = std::sqrt(std::max(L, 0.0) / mu) + s;
    const double b  = n / c;
    const double K  = L + n * (std::log(c) + s / c - 1.0);
    const double d  = b * b + 4.0 * mu * K;
    const double Rp = d > 0.0 ? (b + std::sqrt(d)) / (2.0 * mu) : 0.0;
    const double R  = std::max(R0, Rp) * (1.0 + 1e-12);
    return R * R;
}

/** What makes the planned path compute overlaps. An integral provides:
 *
 *  - cutoff(la, lb, a, b, M, thr): an R^2 beyond which every integral of
 *    primitives with exponents a and b, multiplied by any weight of at most
 *    M / (pi/p)^(3/2), stays below thr; and
 *  - values<LA, LB>(T, q, eq, A, B, AB, v): the integrals of prim pair q,
 *    without contraction weights, given eq = exp(-mu R^2), the centers, and
 *    their separation, A - B.
 *
 *  M includes the factor (pi/p)^(3/2). Both are called on an object, which
 *  holds what the integral depends on besides the basis.
 */
struct OverlapOp {
    static double cutoff(unsigned la, unsigned lb, double a, double b, double M,
                         double thr) {
        const double p = a + b;
        return cutoff_r2(M, la + lb, 1.0 / std::sqrt(p), a * b / p, thr);
    }

    template<int LA, int LB, typename VT>
    void values(const TypePair& T, unsigned q, double eq, const double* A,
                const double* B, const double* AB, VT* v) const;
};

/// Normalized coefficients of each distinct raw shell, and each shell's.
struct Normalized {
    std::vector<std::vector<double>> coefs; // per distinct shell
    std::vector<unsigned> uid;              // per shell: its distinct shell
};

inline Normalized normalize_unique(const std::vector<Shell>& shells) {
    Normalized N;
    std::vector<const Shell*> rep;
    N.uid.resize(shells.size());
    for(std::size_t i = 0; i < shells.size(); ++i) {
        const auto& s = shells[i];
        unsigned u    = 0;
        for(; u < rep.size(); ++u)
            if(rep[u]->l == s.l && rep[u]->exponents == s.exponents &&
               rep[u]->coefficients == s.coefficients)
                break;
        if(u == rep.size()) {
            rep.push_back(&s);
            N.coefs.push_back(libint_normalized_coefficients(s));
        }
        N.uid[i] = u;
    }
    return N;
}

template<typename Op = OverlapOp>
Prepared prepare(const std::vector<Shell>& shells, double tau_drop,
                 double tau_float = 0.0, const Op& op = {}) {
    Prepared P;
    P.tau_float = tau_float;
    // Distinct raw shells (l, exponents, coefficients), normalized once each.
    const Normalized nz = normalize_unique(shells);
    const auto& uid     = nz.uid;
    // Groups: shells of one center with equal l and exponents. A group's
    // type is the list of its members' distinct raw shells.
    const std::size_t nsh = shells.size();
    std::vector<std::size_t> first(nsh), gid(nsh), group_rep;
    for(std::size_t i = 0; i < nsh; ++i) {
        first[i] = P.nbf;
        P.nbf += n_cartesian(shells[i].l);
    }
    for(std::size_t i = 0; i < nsh; ++i) {
        const auto& s = shells[i];
        if(P.centers.empty() || P.centers.back().xyz != s.center)
            P.centers.push_back(Center{s.center, group_rep.size(), 0, 0});
        std::size_t g = group_rep.size();
        for(std::size_t h = P.centers.back().first_group; h < group_rep.size();
            ++h) {
            const auto r = group_rep[h];
            if(shells[r].l == s.l &&
               (uid[r] == uid[i] || shells[r].exponents == s.exponents)) {
                g = h;
                break;
            }
        }
        if(g == group_rep.size()) group_rep.push_back(i);
        gid[i] = g;
    }
    const std::size_t ng = group_rep.size();
    std::vector<std::size_t> gstart(ng + 1, 0), mem(nsh);
    for(std::size_t i = 0; i < nsh; ++i) ++gstart[gid[i] + 1];
    for(std::size_t g = 0; g < ng; ++g) gstart[g + 1] += gstart[g];
    {
        std::vector<std::size_t> fill(gstart.begin(), gstart.end() - 1);
        for(std::size_t i = 0; i < nsh; ++i) mem[fill[gid[i]]++] = i;
    }
    P.bfs.resize(nsh);
    for(std::size_t m = 0; m < nsh; ++m) P.bfs[m] = first[mem[m]];
    std::vector<std::size_t> type_rep; // a group of each type
    P.groups.reserve(ng);
    for(std::size_t g = 0; g < ng; ++g) {
        const std::size_t b = gstart[g], e = gstart[g + 1];
        unsigned id = 0;
        for(; id < type_rep.size(); ++id) {
            const std::size_t g2 = type_rep[id];
            const std::size_t b2 = gstart[g2], e2 = gstart[g2 + 1];
            if(e2 - b2 != e - b) continue;
            bool same = true;
            for(std::size_t k = 0; k < e - b && same; ++k)
                same = uid[mem[b + k]] == uid[mem[b2 + k]];
            if(same) break;
        }
        if(id == type_rep.size()) {
            type_rep.push_back(g);
            const auto& r = shells[group_rep[g]];
            Type t{r.l,
                   static_cast<unsigned>(r.exponents.size()),
                   static_cast<unsigned>(e - b),
                   r.exponents,
                   {},
                   std::vector<double>(r.exponents.size(), 0.0)};
            for(std::size_t m = b; m < e; ++m) {
                const auto& c = nz.coefs[uid[mem[m]]];
                for(unsigned k = 0; k < t.nprim; ++k) {
                    t.coefs.push_back(c[k]);
                    t.maxc[k] = std::max(t.maxc[k], std::abs(c[k]));
                }
            }
            P.types.push_back(std::move(t));
        }
        P.groups.push_back(Group{id, b});
    }
    for(std::size_t c = 0; c < P.centers.size(); ++c) {
        auto& C = P.centers[c];
        const auto end =
          c + 1 < P.centers.size() ? P.centers[c + 1].first_group : ng;
        C.n_groups = end - C.first_group;
    }
    // Type pairs. Each prim pair costs about 50 ns; waking a team of
    // threads costs about 25 us, so the loop is threaded only when it has
    // more than about a thousand prim pairs (Prepared::parallel_min_pp).
    const auto nt = P.types.size();
    P.tpairs.resize(nt * nt);
    std::size_t total_pp = 0;
    for(const auto& t : P.types) total_pp += t.nprim;
    total_pp *= total_pp;
#pragma omp parallel for schedule(dynamic, 1) if(total_pp > parallel_min_pp)
    for(std::size_t ab = 0; ab < nt * nt; ++ab) {
        const auto& A      = P.types[ab / nt];
        const auto& B      = P.types[ab % nt];
        auto& T            = P.tpairs[ab];
        const unsigned n   = A.l + B.l;
        const unsigned npp = A.nprim * B.nprim;
        const double thr   = tau_drop / npp;
        thread_local std::vector<unsigned> order;
        thread_local std::vector<double> r2c;
        order.resize(npp);
        r2c.resize(npp);
        for(unsigned k = 0; k < A.nprim; ++k)
            for(unsigned l = 0; l < B.nprim; ++l) {
                const double p = A.exps[k] + B.exps[l];
                const double s = 1.0 / std::sqrt(p);
                const double M = A.maxc[k] * B.maxc[l] * pi32 * s * s * s;
                r2c[k * B.nprim + l] =
                  op.cutoff(A.l, B.l, A.exps[k], B.exps[l], M, thr);
            }
        std::iota(order.begin(), order.end(), 0u);
        std::sort(order.begin(), order.end(),
                  [&](unsigned x, unsigned y) { return r2c[x] > r2c[y]; });
        unsigned keep = 0;
        while(keep < npp && r2c[order[keep]] > 0.0) ++keep;
        T.npp             = keep;
        T.r2cut           = keep ? r2c[order[0]] : 0.0;
        const unsigned m2 = A.ncontr * B.ncontr;
        T.W.assign(static_cast<std::size_t>(m2) * keep, 0.0);
        for(auto* v : {&T.r2c, &T.mu, &T.fa, &T.fb, &T.oo2p}) v->reserve(keep);
        for(unsigned q = 0; q < keep; ++q) {
            const unsigned k = order[q] / B.nprim, l = order[q] % B.nprim;
            const double p = A.exps[k] + B.exps[l];
            const double s = 1.0 / std::sqrt(p);
            T.r2c.push_back(r2c[order[q]]);
            T.mu.push_back(A.exps[k] * B.exps[l] / p);
            T.fa.push_back(A.exps[k] / p);
            T.fb.push_back(B.exps[l] / p);
            T.oo2p.push_back(0.5 / p);
            for(unsigned x = 0; x < A.ncontr; ++x)
                for(unsigned y = 0; y < B.ncontr; ++y)
                    T.W[(static_cast<std::size_t>(x) * B.ncontr + y) * keep +
                        q] = A.coefs[x * A.nprim + k] *
                             B.coefs[y * B.nprim + l] * pi32 * s * s * s;
        }
        if(m2 > 1) {
            T.nxyp = (m2 + xy_pad - 1) / xy_pad * xy_pad;
            T.Wq.assign(static_cast<std::size_t>(keep) * T.nxyp, 0.0);
            T.Wf.assign(T.Wq.size(), 0.0f);
            T.M.assign(keep, 0.0);
            T.s.assign(keep, 0.0);
            for(unsigned q = 0; q < keep; ++q) {
                double mx = 0.0;
                for(unsigned xy = 0; xy < m2; ++xy) {
                    const double w =
                      T.W[static_cast<std::size_t>(xy) * keep + q];
                    T.Wq[static_cast<std::size_t>(q) * T.nxyp + xy] = w;
                    T.Wf[static_cast<std::size_t>(q) * T.nxyp + xy] =
                      static_cast<float>(w);
                    mx = std::max(mx, std::abs(w));
                }
                T.M[q] = gfac[n] * mx;
                T.s[q] = std::sqrt(2.0 * T.oo2p[q]);
            }
        }
    }
    for(const auto& T : P.tpairs) P.max_npp = std::max(P.max_npp, T.npp);
    for(const auto& t : P.types) P.max_m2 = std::max(P.max_m2, t.ncontr);
    P.max_m2 *= P.max_m2;
    for(const auto& T : P.tpairs) P.max_nxyp = std::max(P.max_nxyp, T.nxyp);
    // Center types (the list of group types on a center) and their cutoffs.
    std::vector<std::size_t> ctypes; // a center of each center type
    for(auto& C : P.centers) {
        unsigned id = 0;
        for(; id < ctypes.size(); ++id) {
            const auto& D = P.centers[ctypes[id]];
            if(D.n_groups != C.n_groups) continue;
            bool same = true;
            for(std::size_t g = 0; g < C.n_groups && same; ++g)
                same = P.groups[C.first_group + g].type ==
                       P.groups[D.first_group + g].type;
            if(same) break;
        }
        if(id == ctypes.size()) ctypes.push_back(&C - P.centers.data());
        C.ctype = id;
    }
    P.nctypes = ctypes.size();
    P.ct_r2cut.assign(P.nctypes * P.nctypes, 0.0);
    for(std::size_t a = 0; a < P.nctypes; ++a)
        for(std::size_t b = 0; b < P.nctypes; ++b) {
            double r      = 0.0;
            const auto& A = P.centers[ctypes[a]];
            const auto& B = P.centers[ctypes[b]];
            for(std::size_t i = 0; i < A.n_groups; ++i)
                for(std::size_t j = 0; j < B.n_groups; ++j)
                    r = std::max(
                      r, P.tpairs[P.groups[A.first_group + i].type * nt +
                                  P.groups[B.first_group + j].type]
                           .r2cut);
            P.ct_r2cut[a * P.nctypes + b] = r;
        }
    return P;
}

/// Powers of the Cartesian components of a shell, in libint's order.
template<int L>
struct Cart {
    static constexpr int n = (L + 1) * (L + 2) / 2;
    static constexpr auto make() {
        std::array<std::array<int, 3>, n> r{};
        int c = 0;
        for(int i = L; i >= 0; --i)
            for(int j = L - i; j >= 0; --j) r[c++] = {i, j, L - i - j};
        return r;
    }
    static constexpr auto pw = make();
};

inline constexpr int max_nab = 100; // 10 x 10

/// Per-thread scratch space.
struct Scratch {
    std::vector<double> acc;      // [component][member pair]
    std::vector<double> vd;       // [component][i], double-precision terms
    std::vector<float> vf;        // [component][i], single-precision terms
    std::vector<double> e, bound; // per prim pair
    std::vector<unsigned> qd, qf; // prim pairs of the two
    void reserve(const Prepared& P) {
        const std::size_t n = std::max(P.max_npp, 1u);
        acc.assign(std::size_t(max_nab) * std::max(P.max_nxyp, 1u), 0.0);
        vd.assign(n * max_nab, 0.0);
        vf.assign(n * max_nab, 0.0f);
        e.assign(n, 0.0);
        bound.assign(n, 0.0);
        qd.assign(n, 0);
        qf.assign(n, 0);
    }
};

/** acc[ab][xy] += sum_i W[q_i][xy] V[i][ab], for ab < nab and xy < nxyp,
 *  multiples of AW and XW. Sums are formed in T, in U independent partial
 *  sums (to hide the latency of fused multiply-adds), and added to acc in
 *  double.
 */
template<typename T, int XW, int AW, int U>
inline void contract(const T* W, unsigned nxyp, const unsigned* qs, int nq,
                     const T* V, int nab, double* acc) {
    for(int ab0 = 0; ab0 < nab; ab0 += AW)
        for(unsigned xy0 = 0; xy0 < nxyp; xy0 += XW) {
            T r[U][AW][XW] = {};
            int i          = 0;
            for(; i + U <= nq; i += U)
                for(int u = 0; u < U; ++u) {
                    const T* w = W + std::size_t(qs[i + u]) * nxyp + xy0;
                    const T* v = V + std::size_t(i + u) * nab + ab0;
                    for(int a = 0; a < AW; ++a)
                        for(int x = 0; x < XW; ++x) r[u][a][x] += v[a] * w[x];
                }
            for(; i < nq; ++i) {
                const T* w = W + std::size_t(qs[i]) * nxyp + xy0;
                const T* v = V + std::size_t(i) * nab + ab0;
                for(int a = 0; a < AW; ++a)
                    for(int x = 0; x < XW; ++x) r[0][a][x] += v[a] * w[x];
            }
            for(int a = 0; a < AW; ++a)
                for(int x = 0; x < XW; ++x) {
                    T sum = r[0][a][x];
                    for(int u = 1; u < U; ++u) sum += r[u][a][x];
                    acc[std::size_t(ab0 + a) * nxyp + xy0 + x] += sum;
                }
        }
}

/// gamma_k = k u / (1 - k u) for single precision, u = 2^-24.
inline double gamma_float(unsigned k) {
    const double ku = k * 0x1p-24;
    return ku / (1.0 - ku);
}

/// The 1D Obara-Saika table for one direction, with S_00 = 1.
template<int LA, int LB>
inline void os_table(double pa, double pb, double o,
                     double (&t)[LA + 1][LB + 1]) {
    t[0][0] = 1.0;
    for(int i = 0; i < LA; ++i)
        t[i + 1][0] = pa * t[i][0] + (i > 0 ? i * o * t[i - 1][0] : 0.0);
    for(int j = 0; j < LB; ++j)
        for(int i = 0; i <= LA; ++i)
            t[i][j + 1] = pb * t[i][j] + o * ((i > 0 ? i * t[i - 1][j] : 0.0) +
                                              (j > 0 ? j * t[i][j - 1] : 0.0));
}

template<int LA, int LB, typename VT>
inline void OverlapOp::values(const TypePair& T, unsigned q, double eq,
                              const double*, const double*, const double* AB,
                              VT* v) const {
    constexpr int NB   = Cart<LB>::n;
    constexpr auto pa_ = Cart<LA>::pw;
    constexpr auto pb_ = Cart<LB>::pw;
    if constexpr(LA == 0 && LB == 0) {
        v[0] = static_cast<VT>(eq);
    } else {
        const double o = T.oo2p[q], fa = T.fa[q], fb = T.fb[q];
        double tx[LA + 1][LB + 1], ty[LA + 1][LB + 1], tz[LA + 1][LB + 1];
        os_table<LA, LB>(-fb * AB[0], fa * AB[0], o, tx);
        os_table<LA, LB>(-fb * AB[1], fa * AB[1], o, ty);
        os_table<LA, LB>(-fb * AB[2], fa * AB[2], o, tz);
        for(int a = 0; a < Cart<LA>::n; ++a)
            for(int b = 0; b < NB; ++b)
                v[a * NB + b] = static_cast<VT>(eq * tx[pa_[a][0]][pb_[b][0]] *
                                                ty[pa_[a][1]][pb_[b][1]] *
                                                tz[pa_[a][2]][pb_[b][2]]);
    }
}

/** The primitive integrals of the prim pairs qs[i], for i < nq, given each
 *  one's exponential.
 */
template<typename Op, int LA, int LB, typename VT>
inline void prim_batch(const Op& op, const TypePair& T, const unsigned* qs,
                       int nq, const double* e, const double* A,
                       const double* B, const double* AB, VT* V) {
    for(int i = 0; i < nq; ++i)
        op.template values<LA, LB>(T, qs[i], e[qs[i]], A, B, AB,
                                   V + std::size_t(i) * Cart<LA>::n *
                                         Cart<LB>::n);
}

/** Computes the blocks of every member pair of groups GA and GB, on centers A
 *  and B, with AB = A - B and R2 = |AB|^2, and writes them, and their
 * transposes when @p transpose is true, into S.
 */
template<typename Op, int LA, int LB>
void group_pair(const Op& op, const Prepared& P, const Group& GA,
                const Group& GB, bool transpose, const double* A,
                const double* B, const double* AB, double R2, double* S,
                std::size_t ld, Scratch& sc) {
    constexpr int NA  = Cart<LA>::n;
    constexpr int NB  = Cart<LB>::n;
    constexpr int NAB = NA * NB;
    const auto nt     = P.types.size();
    const TypePair& T = P.tpairs[GA.type * nt + GB.type];
    // Survivors are a prefix, because prim pairs are sorted by cutoff.
    int npp = 0;
    while(npp < static_cast<int>(T.npp) && T.r2c[npp] > R2) ++npp;
    if(npp == 0) return;

    const unsigned nma     = P.types[GA.type].ncontr;
    const unsigned nmb     = P.types[GB.type].ncontr;
    const unsigned nm2     = nma * nmb;
    const std::size_t* bfa = P.bfs.data() + GA.bf_offset;
    const std::size_t* bfb = P.bfs.data() + GB.bf_offset;

    // Segmented shells: one member pair, accumulated per prim pair.
    if(nm2 == 1) {
        double acc1[NAB] = {};
        for(int q = 0; q < npp; ++q) {
            double v[NAB];
            op.template values<LA, LB>(T, q, fast_exp(-T.mu[q] * R2), A, B, AB,
                                       v);
            const double w = T.W[q];
            for(int ab = 0; ab < NAB; ++ab) acc1[ab] += w * v[ab];
        }
        for(int a = 0; a < NA; ++a)
            for(int b = 0; b < NB; ++b)
                S[(bfa[0] + a) * ld + bfb[0] + b] = acc1[a * NB + b];
        if(transpose)
            for(int b = 0; b < NB; ++b)
                for(int a = 0; a < NA; ++a)
                    S[(bfb[0] + b) * ld + bfa[0] + a] = acc1[a * NB + b];
        return;
    }

    // General contractions: a small matrix product over prim pairs,
    // acc[ab][xy] = sum_q W[q][xy] v_q[ab]. Prim pairs whose terms are
    // provably small go to a single-precision product (see the file
    // comment); the rest to a double-precision one.
    constexpr int AW     = NAB % 4 == 0 ? 4 :
                           NAB % 3 == 0 ? 3 :
                           NAB % 5 == 0 ? 5 :
                                          1;
    constexpr unsigned n = LA + LB;
    const unsigned nxyp  = T.nxyp;
    double* acc          = sc.acc.data();
    std::fill(acc, acc + std::size_t(NAB) * nxyp, 0.0);
    // Exponentials and bounds on |W[q][xy] v_q[ab]| for every xy and ab.
    const double R = std::sqrt(R2);
    double* ex     = sc.e.data();
    double* bd     = sc.bound.data();
    int nd = 0, nf = 0;
    if(P.tau_float > 0.0) {
#pragma omp simd
        for(int q = 0; q < npp; ++q) {
            ex[q]     = fast_exp(-T.mu[q] * R2);
            double rs = 1.0;
            for(unsigned i = 0; i < n; ++i) rs *= R + T.s[q];
            bd[q] = T.M[q] * rs * ex[q];
        }
        const double cap = P.tau_float / gamma_float(npp + 2);
        double sumf      = 0.0;
        for(int q = 0; q < npp; ++q) {
            if(sumf + bd[q] <= cap) {
                sumf += bd[q];
                sc.qf[nf++] = q;
            } else {
                sc.qd[nd++] = q;
            }
        }
    } else {
#pragma omp simd
        for(int q = 0; q < npp; ++q) ex[q] = fast_exp(-T.mu[q] * R2);
        for(int q = 0; q < npp; ++q) sc.qd[q] = q;
        nd = npp;
    }
    if(nd) {
        prim_batch<Op, LA, LB>(op, T, sc.qd.data(), nd, ex, A, B, AB,
                               sc.vd.data());
        contract<double, 4, AW, 1>(T.Wq.data(), nxyp, sc.qd.data(), nd,
                                   sc.vd.data(), NAB, acc);
    }
    if(nf) {
        prim_batch<Op, LA, LB>(op, T, sc.qf.data(), nf, ex, A, B, AB,
                               sc.vf.data());
        contract<float, 4, AW, 2>(T.Wf.data(), nxyp, sc.qf.data(), nf,
                                  sc.vf.data(), NAB, acc);
    }

    for(unsigned x = 0; x < nma; ++x)
        for(unsigned y = 0; y < nmb; ++y) {
            const double* ac     = acc + x * nmb + y;
            const std::size_t i0 = bfa[x], j0 = bfb[y];
            for(int a = 0; a < NA; ++a)
                for(int b = 0; b < NB; ++b)
                    S[(i0 + a) * ld + j0 + b] = ac[(a * NB + b) * nxyp];
            if(transpose)
                for(int b = 0; b < NB; ++b)
                    for(int a = 0; a < NA; ++a)
                        S[(j0 + b) * ld + i0 + a] = ac[(a * NB + b) * nxyp];
        }
}

template<typename Op>
using kernel_t = void (*)(const Op&, const Prepared&, const Group&,
                          const Group&, bool, const double*, const double*,
                          const double*, double, double*, std::size_t,
                          Scratch&);

/// The kernels of an integral, by the angular momenta of the two groups.
template<typename Op>
inline constexpr kernel_t<Op> kernels[4][4] = {
  {&group_pair<Op, 0, 0>, &group_pair<Op, 0, 1>, &group_pair<Op, 0, 2>,
   &group_pair<Op, 0, 3>},
  {&group_pair<Op, 1, 0>, &group_pair<Op, 1, 1>, &group_pair<Op, 1, 2>,
   &group_pair<Op, 1, 3>},
  {&group_pair<Op, 2, 0>, &group_pair<Op, 2, 1>, &group_pair<Op, 2, 2>,
   &group_pair<Op, 2, 3>},
  {&group_pair<Op, 3, 0>, &group_pair<Op, 3, 1>, &group_pair<Op, 3, 2>,
   &group_pair<Op, 3, 3>}};

/** The block of shells A and B (normalized coefficients ca, cb), first
 *  basis functions ia and ib, computed with no setup, and written into S,
 *  with its transpose when @p transpose is true. Prim pairs are screened by
 *  the same bound as in the planned path, evaluated on the fly.
 */
template<int LA, int LB>
void direct_pair(const Shell& A, const double* ca, const Shell& B,
                 const double* cb, std::size_t ia, std::size_t ib,
                 bool transpose, double tau_drop, double* S, std::size_t ld) {
    constexpr int NA     = Cart<LA>::n;
    constexpr int NB     = Cart<LB>::n;
    constexpr auto pa_   = Cart<LA>::pw;
    constexpr auto pb_   = Cart<LB>::pw;
    constexpr unsigned n = LA + LB;
    const double AB[3] = {A.center[0] - B.center[0], A.center[1] - B.center[1],
                          A.center[2] - B.center[2]};
    const double R2    = AB[0] * AB[0] + AB[1] * AB[1] + AB[2] * AB[2];
    const double R     = std::sqrt(R2);
    const std::size_t npa = A.exponents.size(), npb = B.exponents.size();
    // Half of tau_drop / (npa npb), as the planned path's cutoffs use.
    const double thr    = 0.5 * tau_drop / static_cast<double>(npa * npb);
    double acc[NA * NB] = {};
    for(std::size_t k = 0; k < npa; ++k)
        for(std::size_t l = 0; l < npb; ++l) {
            const double a = A.exponents[k], b = B.exponents[l];
            const double op = 1.0 / (a + b);
            const double e  = fast_exp(-a * b * op * R2);
            const double sp = std::sqrt(op);
            const double w  = ca[k] * cb[l] * pi32 * sp * sp * sp;
            double rs       = 1.0;
            for(unsigned i = 0; i < n; ++i) rs *= R + sp;
            if(std::abs(w) * gfac[n] * rs * e < thr) continue;
            if constexpr(LA == 0 && LB == 0) {
                acc[0] += w * e;
            } else {
                double tx[LA + 1][LB + 1], ty[LA + 1][LB + 1];
                double tz[LA + 1][LB + 1];
                os_table<LA, LB>(-b * op * AB[0], a * op * AB[0], 0.5 * op, tx);
                os_table<LA, LB>(-b * op * AB[1], a * op * AB[1], 0.5 * op, ty);
                os_table<LA, LB>(-b * op * AB[2], a * op * AB[2], 0.5 * op, tz);
                const double we = w * e;
                for(int x = 0; x < NA; ++x)
                    for(int y = 0; y < NB; ++y)
                        acc[x * NB + y] += we * tx[pa_[x][0]][pb_[y][0]] *
                                           ty[pa_[x][1]][pb_[y][1]] *
                                           tz[pa_[x][2]][pb_[y][2]];
            }
        }
    for(int x = 0; x < NA; ++x)
        for(int y = 0; y < NB; ++y) S[(ia + x) * ld + ib + y] = acc[x * NB + y];
    if(transpose)
        for(int y = 0; y < NB; ++y)
            for(int x = 0; x < NA; ++x)
                S[(ib + y) * ld + ia + x] = acc[x * NB + y];
}

using direct_t = void (*)(const Shell&, const double*, const Shell&,
                          const double*, std::size_t, std::size_t, bool, double,
                          double*, std::size_t);

template<int LA, int LB>
constexpr direct_t direct_entry() {
    return &direct_pair<LA, LB>;
}

inline constexpr direct_t direct_kernels[4][4] = {
  {direct_entry<0, 0>(), direct_entry<0, 1>(), direct_entry<0, 2>(),
   direct_entry<0, 3>()},
  {direct_entry<1, 0>(), direct_entry<1, 1>(), direct_entry<1, 2>(),
   direct_entry<1, 3>()},
  {direct_entry<2, 0>(), direct_entry<2, 1>(), direct_entry<2, 2>(),
   direct_entry<2, 3>()},
  {direct_entry<3, 0>(), direct_entry<3, 1>(), direct_entry<3, 2>(),
   direct_entry<3, 3>()}};

/** Fills the symmetric matrix @p S with @p kernels, indexed by the angular
 *  momenta of the two shells: no setup beyond normalization; @p nthreads
 *  threads.
 */
inline void direct_matrix(const direct_t (&kernels)[4][4],
                          const std::vector<Shell>& shells, double* S,
                          std::size_t ld, double tau_drop, int nthreads) {
    const Normalized nz = normalize_unique(shells);
    const auto ns       = static_cast<long>(shells.size());
    std::vector<std::size_t> first(shells.size() + 1, 0);
    for(std::size_t i = 0; i < shells.size(); ++i)
        first[i + 1] = first[i] + n_cartesian(shells[i].l);
#pragma omp parallel for schedule(dynamic, 1) \
  num_threads(nthreads) if(nthreads > 1)
    for(long r = 0; r < ns; ++r) {
        const long i     = ns - 1 - r; // longest rows first
        const Shell& A   = shells[i];
        const double* ca = nz.coefs[nz.uid[i]].data();
        for(long j = 0; j <= i; ++j) {
            const Shell& B = shells[j];
            kernels[A.l][B.l](A, ca, B, nz.coefs[nz.uid[j]].data(), first[i],
                              first[j], i != j, tau_drop, S, ld);
        }
    }
}

/// The direct path of overlap_matrix.
inline void overlap_direct(const std::vector<Shell>& shells, double* S,
                           std::size_t ld, double tau_drop, int nthreads) {
    direct_matrix(direct_kernels, shells, S, ld, tau_drop, nthreads);
}

/** The planned path: prepare(), then grouped kernels, on @p nthreads.
 *  Screening may drop @p tau_drop from an element, and single precision may
 *  round off @p tau_float.
 */
template<typename Op>
void planned_matrix(const std::vector<Shell>& shells, double* S, std::size_t ld,
                    double tau_drop, double tau_float, int nthreads,
                    const Op& op = {}) {
    const Prepared P = prepare<Op>(shells, tau_drop, tau_float, op);
    const auto nc    = P.centers.size();
    const auto nt    = P.types.size();
#pragma omp parallel num_threads(nthreads) if(nthreads > 1)
    {
        Scratch sc;
        sc.reserve(P);
        // Each thread takes whole rows of centers; transposed blocks go to
        // the other centers' rows.
#pragma omp for schedule(dynamic, 1)
        for(std::size_t r = 0; r < nc; ++r) {
            const std::size_t ca = nc - 1 - r; // longest rows first
            const Center& A      = P.centers[ca];
            for(std::size_t cb = 0; cb <= ca; ++cb) {
                const Center& B    = P.centers[cb];
                const double AB[3] = {A.xyz[0] - B.xyz[0], A.xyz[1] - B.xyz[1],
                                      A.xyz[2] - B.xyz[2]};
                const double R2 = AB[0] * AB[0] + AB[1] * AB[1] + AB[2] * AB[2];
                if(R2 >= P.ct_r2cut[A.ctype * P.nctypes + B.ctype]) continue;
                for(std::size_t i = 0; i < A.n_groups; ++i) {
                    const Group& GA        = P.groups[A.first_group + i];
                    const auto la          = P.types[GA.type].l;
                    const std::size_t jend = (ca == cb) ? i + 1 : B.n_groups;
                    for(std::size_t j = 0; j < jend; ++j) {
                        const Group& GB = P.groups[B.first_group + j];
                        if(R2 >= P.tpairs[GA.type * nt + GB.type].r2cut)
                            continue;
                        const bool tr = !((ca == cb) && (i == j));
                        kernels<Op>[la][P.types[GB.type].l](
                          op, P, GA, GB, tr, A.xyz.data(), B.xyz.data(), AB, R2,
                          S, ld, sc);
                    }
                }
            }
        }
    }
}

/// The planned path of overlap_matrix.
inline void overlap_planned(const std::vector<Shell>& shells, double* S,
                            std::size_t ld, const OverlapOptions& opts,
                            int nthreads) {
    planned_matrix<OverlapOp>(shells, S, ld, 0.5 * opts.tau,
                              opts.mixed_precision ? 0.25 * opts.tau : 0.0,
                              nthreads);
}

/** The fastest number of threads, of at most @p max_threads, for work which
 *  takes one thread @p work_us microseconds, and the time it then takes.
 *  Starting t > 1 threads costs about 5 + 3 t.
 */
inline std::pair<double, int> best_threads(double work_us, int max_threads) {
    std::pair<double, int> best{work_us, 1};
    auto consider = [&](int t) {
        const double v = work_us / t + 5.0 + 3.0 * t;
        if(v < best.first) best = {v, t};
    };
    for(int t = 2; t < max_threads; t *= 2) consider(t);
    if(max_threads > 1) consider(max_threads);
    return best;
}

/** The performance model: predicted run times, in microseconds, of the two
 *  paths on t threads, with constants measured on an Apple M3 Max (P-cores);
 *  only their ratios matter, and those carry over roughly to other CPUs.
 *
 *  - Threads cost what best_threads() assumes.
 *  - The direct path evaluates all P^2 / 2 prim pairs (P = total number of
 *    primitives) at about 6 ns each.
 *  - The planned path first runs prepare(): about 10, plus 50 ns per prim
 *    pair of every pair of distinct shells (D^2 for D the total number of
 *    primitives of the distinct (l, exponents) shells), plus 0.1 per shell.
 *    Its kernels then cost about 1.8 ns per prim pair of the direct path:
 *    the grouping and screening save the rest, at the sizes where the
 *    choice matters.
 */
struct PathChoice {
    bool direct;
    int nthreads;
};

inline PathChoice choose_path(const std::vector<Shell>& shells,
                              int max_threads) {
    double P = 0.0;
    for(const auto& s : shells) P += s.exponents.size();
    const double pp                 = 0.5 * P * P;
    const auto [t_direct, n_direct] = best_threads(6e-3 * pp, max_threads);
    // Large systems: the planned path, on every thread, without further ado.
    if(t_direct > 2000.0) return {false, max_threads};
    std::vector<const Shell*> distinct;
    double D = 0.0;
    for(const auto& s : shells) {
        bool seen = false;
        for(const auto* r : distinct)
            if(r->l == s.l && r->exponents == s.exponents) {
                seen = true;
                break;
            }
        if(!seen) {
            distinct.push_back(&s);
            D += s.exponents.size();
        }
    }
    const double setup = 10.0 + 5e-2 * D * D + 0.1 * shells.size();
    const auto [t_kernels, n_planned] = best_threads(1.8e-3 * pp, max_threads);
    if(t_direct <= setup + t_kernels) return {true, n_direct};
    return {false, n_planned};
}

} // namespace detail

/** @brief Computes the overlap matrix.
 *
 *  @param[in] shells The basis, as raw basis-set data.
 *  @param[out] S Row-major storage for the nbf x nbf matrix, with leading
 *              dimension @p ld. It must be zero on entry: blocks which are
 *              screened out are not written.
 *  @param[in] ld Leading dimension of @p S.
 *  @param[in] opts Options, including the tolerance and the path.
 *
 *  With Path::automatic (the default), detail::choose_path, a
 *  performance model, picks the path and the number of threads: small
 *  systems take the direct path, which has no setup, often on fewer threads
 *  than are available, since starting threads costs more than they save.
 */
inline void overlap_matrix(const std::vector<Shell>& shells, double* S,
                           std::size_t ld, const OverlapOptions& opts = {}) {
#ifdef _OPENMP
    const int max_threads = omp_get_max_threads();
#else
    const int max_threads = 1;
#endif
    if(opts.path == Path::direct)
        detail::overlap_direct(shells, S, ld, 0.5 * opts.tau, max_threads);
    else if(opts.path == Path::planned)
        detail::overlap_planned(shells, S, ld, opts, max_threads);
    else {
        const auto c = detail::choose_path(shells, max_threads);
        if(c.direct)
            detail::overlap_direct(shells, S, ld, 0.5 * opts.tau, c.nthreads);
        else
            detail::overlap_planned(shells, S, ld, opts, c.nthreads);
    }
}

/// Number of basis functions of @p shells.
inline std::size_t nbf(const std::vector<Shell>& shells) {
    std::size_t n = 0;
    for(const auto& s : shells) n += n_cartesian(s.l);
    return n;
}

} // namespace integrals::vibe_ints
