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
#include "../rys_roots.hpp"
#include "eri_pair.hpp"
#include <algorithm>
#include <cstdint>
#include <vector>

/** @file eri_hrr.hpp
 *
 *  Two algorithms for electron repulsion integrals which compute the
 *  integrals [e0|f0], l_a <= |e| <= l_a + l_b and l_c <= |f| <= l_c + l_d,
 *  of every quartet of primitives, contract them, and then apply the
 *  horizontal recurrence of Head-Gordon and Pople to the contracted values:
 *
 *      (a, b + 1_k | = (a + 1_k, b | + (A_k - B_k) (a b |,
 *
 *  and likewise in the ket with C - D. Its coefficients depend only on the
 *  centers, so it may follow contraction (LeanEST `pairEri_hrr_bra` and
 *  `pairEri_hrr_ket` in `LeanEST/Approx/EriHgp.lean`). Screening drops whole
 *  quartets of primitives, as for McMurchie-Davidson, so the error it causes
 *  is the same.
 *
 *  - hgp_kernel computes [e0|f0] by the vertical recurrences of Obara and
 *    Saika, with the auxiliary index m of [e0|f0]^(m) = ... F_{m+n}:
 *
 *        [e + 1_k | 0]^(m) = PA_k [e]^(m) - (q / (p + q)) PQ_k [e]^(m+1)
 *            + e_k / (2p) ([e - 1_k]^(m) - (q / (p + q)) [e - 1_k]^(m+1)),
 *        [e | f + 1_k]^(m) = QC_k [e|f]^(m) + (p / (p + q)) PQ_k [e|f]^(m+1)
 *            + f_k / (2q) ([e|f - 1_k]^(m) - (p / (p + q)) [e|f - 1_k]^(m+1))
 *            + e_k / (2 (p + q)) [e - 1_k | f]^(m+1).
 *
 *    These are LeanEST's Rys recurrences (`IsRys` in
 *    `LeanEST/Proofs/EriRys.lean`) in each direction, with the polynomial
 *    variable raising m.
 *  - rys_kernel computes [e0|f0] by Rys quadrature: the same recurrences in
 *    each direction separately, with numbers for coefficients, at each node
 *    of rys_roots.hpp, multiplied over the three directions and summed with
 *    the weights (LeanEST `pairEri_rys` in
 *    `LeanEST/Approx/EriRysQuadrature.lean`).
 *
 *  LeanEST models both kernels and hrr_to_blocks() in
 *  `LeanEST/Approx/EriHrrAlgorithm.lean`, and proves the elements within
 *  tau / 4 of the exact integrals (`hgp_error` and `rys_error` in
 *  `LeanEST/Approx/EriHrrScreened.lean`). For Rys this assumes nodes and
 *  weights with the right moments, which is tested, not proven.
 *
 *  For speed, Head-Gordon-Pople over many quartets of shells (hgp_batch())
 *  runs in SIMD lanes: hgp_group() puts quartets of primitives in the lanes
 *  (hrr_survivors(), LaneGeom), hgp_lanes() runs the vertical recurrences
 *  from a plan made once per class (HgpPlan; unrolled for small classes by
 *  hgp_vrr_fixed()) and adds the lanes' results into the contracted values,
 *  and hrr_to_blocks() applies the horizontal recurrences. These change the
 *  order of the floating-point operations of the model, not the operations;
 *  the tests bound the difference.
 */

namespace integrals::vibe_ints::detail {

/// The largest l_a + l_b.
inline constexpr int hrr_max_l = 6;

/** Cartesian powers e with |e| <= hrr_max_l + 1, numbered level by level and
 *  within a level in the order of Cart, as Hermite<>::index numbers them.
 */
struct CartTable {
    static constexpr int L = hrr_max_l + 1;
    static constexpr int n = Hermite<L>::n;
    std::array<std::array<int, 3>, n> pw{};
    std::array<int, n> level{};
    std::array<std::array<int, 3>, n> lower{}; // e - 1_k, or -1
    std::array<std::array<int, 3>, n> raise{}; // e + 1_k, or -1 past L
    std::array<int, n> dir{}; // the direction a recurrence lowers
    constexpr CartTable() {
        for(int N = 0; N <= L; ++N)
            for(int t = N; t >= 0; --t)
                for(int u = N - t; u >= 0; --u) {
                    const int i = Hermite<L>::index(t, u, N - t - u);
                    pw[i]       = {t, u, N - t - u};
                    level[i]    = N;
                }
        for(int i = 0; i < n; ++i) {
            dir[i] = -1;
            for(int k = 0; k < 3; ++k) {
                auto e = pw[i];
                --e[k];
                lower[i][k] =
                  e[k] < 0 ? -1 : Hermite<L>::index(e[0], e[1], e[2]);
                e[k] += 2;
                raise[i][k] =
                  level[i] + 1 > L ? -1 : Hermite<L>::index(e[0], e[1], e[2]);
                if(dir[i] < 0 && pw[i][k] > 0) dir[i] = k;
            }
        }
    }
};

inline constexpr CartTable cart_table_v{};

constexpr const CartTable& cart_table() { return cart_table_v; }

/// Per-thread scratch space of the two kernels. ik holds quartets of
/// primitives, bra pair i and ket pair k, as i * 2^16 + k.
struct HrrScratch {
    std::vector<double> v, g, hb, hk, c;
    std::vector<std::uint32_t> ik; // capacity; the first nik are in use
    std::size_t nik = 0;
};

/// At least n elements of @p v, growing it if needed but never shrinking
/// it, so that alternating sizes do not refill it.
inline double* grow(std::vector<double>& v, std::size_t n) {
    if(v.size() < n) v.resize(n);
    return v.data();
}

inline HrrScratch& hrr_scratch() {
    thread_local HrrScratch s;
    return s;
}

/** Where element (x, y | z, w) of a kernel's block goes in the output: at
 *  x * a + y * b + z * c + w * d. A pair used in reverse swaps its strides.
 */
struct BlockStrides {
    std::size_t a, b, c, d;
};

/// A quartet of shells for hrr_to_blocks(): its pairs and where it goes.
struct HrrQuartet {
    const EriPair* bra;
    const EriPair* ket;
    double* out;
    BlockStrides st;
};

/** h = x + c y for nt groups of WQ consecutive values, c repeating with
 *  period WQ (one value if WQ = 1); group f of h is at h + f * hs. For
 *  WQ > 1 each group is one vector, so that c stays in registers.
 */
template<int WQ>
inline void hrr_axpy(double* __restrict h, const double* __restrict x,
                     const double* __restrict y, const double* c, int nt,
                     std::size_t hs = WQ) {
    if constexpr(WQ == 1) {
        const double c0 = c[0];
        if(hs == 1)
            for(int i = 0; i < nt; ++i) h[i] = x[i] + c0 * y[i];
        else
            for(int i = 0; i < nt; ++i) h[i * hs] = x[i] + c0 * y[i];
    } else {
        using V = double __attribute__((vector_size(WQ * sizeof(double))));
        V cv;
        __builtin_memcpy(&cv, c, sizeof(V));
        for(int f = 0; f < nt; ++f) {
            V a, b;
            __builtin_memcpy(&a, x + f * WQ, sizeof(V));
            __builtin_memcpy(&b, y + f * WQ, sizeof(V));
            a = a + cv * b;
            __builtin_memcpy(h + f * hs, &a, sizeof(V));
        }
    }
}

/** For each lane q of WQ (even): v0[q] to o[q][off] and v1[q] to
 *  o[q][off + 1], two lanes at a time, so that each quartet gets one store
 *  of two values.
 */
template<int WQ>
[[gnu::always_inline]] inline void scatter2(double* const* o, std::size_t off,
                                            const double* v0,
                                            const double* v1) {
    using V2 = double __attribute__((vector_size(2 * sizeof(double))));
    for(int q = 0; q < WQ; q += 2) {
        V2 a, b;
        __builtin_memcpy(&a, v0 + q, sizeof(V2));
        __builtin_memcpy(&b, v1 + q, sizeof(V2));
        const V2 lo = __builtin_shufflevector(a, b, 0, 2);
        const V2 hi = __builtin_shufflevector(a, b, 1, 3);
        __builtin_memcpy(o[q] + off, &lo, sizeof(V2));
        __builtin_memcpy(o[q + 1] + off, &hi, sizeof(V2));
    }
}

/** Applies the horizontal recurrences to the contracted [e0|f0] of up to WQ
 *  quartets of one class, one per lane, and writes their blocks (ab|cd).
 *
 *  @p G holds [e0|f0] of quartet q at G[(e * nf + f) * WQ + q], with e and
 *  f numbered by CartTable; only rows l_a <= |e| and columns l_c <= |f| are
 *  read. The bra recurrence runs on rows over (f, q), the ket recurrence on
 *  rows over (a, b, q), so every inner loop is over consecutive memory.
 */
template<int WQ, int LA = -1, int LB = -1, int LC = -1, int LD = -1>
inline void hrr_to_blocks(const HrrQuartet* qs, int nq, const double* G,
                          int nf_, HrrScratch& S) {
    // With LA, ..., LD given, the momenta are constants, and the compiler
    // unrolls the loops (see hrr_fixed_table).
    constexpr bool fixed = LA >= 0;
    const auto& T        = cart_table();
    const EriPair& B0    = *qs[0].bra;
    const EriPair& K0    = *qs[0].ket;
    const int la = fixed ? LA : B0.la, lb = fixed ? LB : B0.lb;
    const int lc = fixed ? LC : K0.la, ld = fixed ? LD : K0.lb;
    const int nf  = fixed ? n_hermite(LC + LD) : nf_;
    const int Lab = la + lb, Lcd = lc + ld;
    const int na = n_cartesian(la), nb = n_cartesian(lb);
    const int nc = n_cartesian(lc), nd = n_cartesian(ld);
    const int nbl = n_hermite(lb), ndl = n_hermite(ld);
    const int e0 = n_hermite(la - 1), f0 = n_hermite(lc - 1);
    const int nF = nf - f0, nab = na * nb;
    // Whether every lane is a quartet and all blocks have the same strides:
    // then the lanes of a row go to the same place of each block.
    bool same = WQ > 1 && nq == WQ;
    for(int q = 1; q < nq; ++q) {
        const BlockStrides &s0 = qs[0].st, &s1 = qs[q].st;
        same =
          same && s0.a == s1.a && s0.b == s1.b && s0.c == s1.c && s0.d == s1.d;
    }
    double* o[WQ];
    if(same)
        for(int q = 0; q < WQ; ++q) o[q] = qs[q].out;
    const BlockStrides& st0 = qs[0].st;
    if(lb == 0 && ld == 0) { // no recurrences: G is the blocks
        if(same) {
            for(int ia = 0; ia < na; ++ia) {
                const double* v = G + (std::size_t(e0 + ia) * nf + f0) * WQ;
                int ic          = 0;
                if constexpr(WQ % 2 == 0)
                    if(st0.c == 1)
                        for(; ic + 1 < nc; ic += 2)
                            scatter2<WQ>(o, ia * st0.a + ic, v + ic * WQ,
                                         v + (ic + 1) * WQ);
                for(; ic < nc; ++ic) {
                    const std::size_t off = ia * st0.a + ic * st0.c;
                    for(int q = 0; q < WQ; ++q) o[q][off] = v[ic * WQ + q];
                }
            }
            return;
        }
        for(int q = 0; q < nq; ++q) {
            const BlockStrides& st = qs[q].st;
            for(int ia = 0; ia < na; ++ia)
                for(int ic = 0; ic < nc; ++ic)
                    qs[q].out[ia * st.a + ic * st.c] =
                      G[(std::size_t(e0 + ia) * nf + f0 + ic) * WQ + q];
        }
        return;
    }
    // Both recurrences run in tiles of their rows, so that the parts of the
    // rows in use fit in about 64 KiB of the L1 cache. A row of a tile is
    // contiguous, and its coefficients are repeated for each of its columns,
    // so each step is one loop over consecutive memory.
    constexpr int tile = 8192;                // doubles
    auto n_rows        = [](int l1, int l2) { // rows computed, see below
        int n = 0;
        for(int j = 1; j <= l2; ++j)
            n += n_cartesian(j) * (n_hermite(l1 + l2 - j) - n_hermite(l1 - 1));
        return n;
    };
    // Bra: rows h(e, b') over (f >= f0, q), for la <= |e| <= Lab - |b'|;
    // b' = 0 is G itself. Tiles of FT values of f.
    const int ne = n_hermite(Lab), bl = n_hermite(lb - 1);
    const int FT =
      std::max(1, std::min(nF, tile / ((n_rows(la, lb) + ne - e0) * WQ)));
    double* hb = lb > 0 ? grow(S.hb, std::size_t(ne) * nbl * FT * WQ) : nullptr;
    const int AT =
      ld > 0 ? std::max(1, std::min(nab, tile / ((n_rows(lc, ld) + nF) * WQ))) :
               1;
    // [k][q]: AB_k and CD_k of quartet q.
    alignas(64) double cb[3 * WQ], ck[3 * WQ];
    for(int k = 0; k < 3; ++k)
        for(int q = 0; q < WQ; ++q) {
            cb[k * WQ + q] = q < nq ? qs[q].bra->AB[k] : 0.0;
            ck[k * WQ + q] = q < nq ? qs[q].ket->AB[k] : 0.0;
        }
    // Ket: rows k(f, d') over (a, b, q), for lc <= |f| <= Lcd - |d'|.
    double* hk =
      ld > 0 ? grow(S.hk, std::size_t(nF) * ndl * nab * WQ) : nullptr;
    auto krow = [&](int f, int d) {
        return hk + (std::size_t(f - f0) * ndl + d) * nab * WQ;
    };
    for(int ft = 0; ft < nF; ft += FT) {
        const int nt = std::min(FT, nF - ft);
        auto row     = [&](int e, int b) -> const double* {
            return b == 0 ? G + (std::size_t(e) * nf + f0 + ft) * WQ :
                                hb + (std::size_t(e) * nbl + b) * FT * WQ;
        };
        for(int b = 1; b < nbl; ++b) {
            const int k = T.dir[b], b1 = T.lower[b][k], j = T.level[b];
            for(int e = e0; e < n_hermite(Lab - j); ++e) {
                // The rows h(a, b) go straight to k(f, 0) if ld > 0.
                if(j == lb && ld > 0) {
                    const int x = (e - e0) * nb + (b - bl);
                    hrr_axpy<WQ>(hk + (std::size_t(ft) * ndl * nab + x) * WQ,
                                 row(T.raise[e][k], b1), row(e, b1),
                                 cb + k * WQ, nt, std::size_t(ndl) * nab * WQ);
                    continue;
                }
                hrr_axpy<WQ>(hb + (std::size_t(e) * nbl + b) * FT * WQ,
                             row(T.raise[e][k], b1), row(e, b1), cb + k * WQ,
                             nt);
            }
        }
        if(ld > 0) {
            if(lb == 0) // no bra recurrence: k(f, 0) is G
                for(int ia = 0; ia < na; ++ia)
                    for(int f = 0; f < nt; ++f)
                        std::copy_n(
                          row(e0 + ia, 0) + f * WQ, WQ,
                          hk + (std::size_t(ft + f) * ndl * nab + ia) * WQ);
            continue;
        }
        // The rows h(a, b) of the tile are the blocks.
        for(int ia = 0; ia < na; ++ia)
            for(int ib = 0; ib < nb; ++ib) {
                const double* h = row(e0 + ia, bl + ib);
                if(same) {
                    int f = 0;
                    if constexpr(WQ % 2 == 0)
                        if(st0.c == 1)
                            for(; f + 1 < nt; f += 2)
                                scatter2<WQ>(o,
                                             ia * st0.a + ib * st0.b + ft + f,
                                             h + f * WQ, h + (f + 1) * WQ);
                    for(; f < nt; ++f) {
                        const std::size_t off =
                          ia * st0.a + ib * st0.b + (ft + f) * st0.c;
                        for(int q = 0; q < WQ; ++q) o[q][off] = h[f * WQ + q];
                    }
                    continue;
                }
                for(int q = 0; q < nq; ++q) {
                    const BlockStrides& st = qs[q].st;
                    double* o = qs[q].out + ia * st.a + ib * st.b + ft * st.c;
                    for(int f = 0; f < nt; ++f) o[f * st.c] = h[f * WQ + q];
                }
            }
    }
    if(ld == 0) return;
    // Tiles of AT values of (a, b).
    for(int xt = 0; xt < nab; xt += AT) {
        const int nt = std::min(AT, nab - xt);
        for(int d = 1; d < ndl; ++d) {
            const int k = T.dir[d], d1 = T.lower[d][k], j = T.level[d];
            for(int f = f0; f < n_hermite(Lcd - j); ++f) {
                hrr_axpy<WQ>(krow(f, d) + xt * WQ,
                             krow(T.raise[f][k], d1) + xt * WQ,
                             krow(f, d1) + xt * WQ, ck + k * WQ, nt);
            }
        }
    }
    const int d0 = n_hermite(ld - 1);
    if(same && st0.d < st0.b) { // (c, d) inner: stores close together
        for(int x = 0; x < nab; ++x) {
            const std::size_t ox = (x / nb) * st0.a + (x % nb) * st0.b;
            for(int ic = 0; ic < nc; ++ic) {
                int id = 0;
                if constexpr(WQ % 2 == 0)
                    if(st0.d == 1)
                        for(; id + 1 < nd; id += 2)
                            scatter2<WQ>(o, ox + ic * st0.c + id,
                                         krow(f0 + ic, d0 + id) + x * WQ,
                                         krow(f0 + ic, d0 + id + 1) + x * WQ);
                for(; id < nd; ++id) {
                    const std::size_t off = ox + ic * st0.c + id * st0.d;
                    const double* v       = krow(f0 + ic, d0 + id) + x * WQ;
                    for(int q = 0; q < WQ; ++q) o[q][off] = v[q];
                }
            }
        }
        return;
    }
    if(same) {
        for(int ic = 0; ic < nc; ++ic)
            for(int id = 0; id < nd; ++id) {
                const double* h = krow(f0 + ic, d0 + id);
                for(int ia = 0; ia < na; ++ia) {
                    const std::size_t oa = ia * st0.a + ic * st0.c + id * st0.d;
                    const double* v      = h + ia * nb * WQ;
                    int ib               = 0;
                    if constexpr(WQ % 2 == 0)
                        if(st0.b == 1)
                            for(; ib + 1 < nb; ib += 2)
                                scatter2<WQ>(o, oa + ib, v + ib * WQ,
                                             v + (ib + 1) * WQ);
                    for(; ib < nb; ++ib) {
                        const std::size_t off = oa + ib * st0.b;
                        for(int q = 0; q < WQ; ++q) o[q][off] = v[ib * WQ + q];
                    }
                }
            }
        return;
    }
    for(int ic = 0; ic < nc; ++ic)
        for(int id = 0; id < nd; ++id) {
            const double* h = krow(f0 + ic, d0 + id);
            for(int q = 0; q < nq; ++q) {
                const BlockStrides& st = qs[q].st;
                double* o              = qs[q].out + ic * st.c + id * st.d;
                for(int ia = 0; ia < na; ++ia)
                    for(int ib = 0; ib < nb; ++ib)
                        o[ia * st.a + ib * st.b] = h[(ia * nb + ib) * WQ + q];
            }
        }
}

/// The largest l_a + l_b + l_c + l_d with hrr_to_blocks() unrolled.
inline constexpr int hrr_fixed_max = 5;

template<int WQ>
using HrrToBlocks = void (*)(const HrrQuartet*, int, const double*, int,
                             HrrScratch&);

/// hrr_to_blocks() for class X = ((l_a * 4 + l_b) * 4 + l_c) * 4 + l_d,
/// unrolled if small enough.
template<int WQ, int X>
constexpr HrrToBlocks<WQ> hrr_fixed_entry() {
    constexpr int la = X / 64, lb = X / 16 % 4, lc = X / 4 % 4, ld = X % 4;
    if constexpr(la + lb + lc + ld <= hrr_fixed_max)
        return &hrr_to_blocks<WQ, la, lb, lc, ld>;
    else
        return &hrr_to_blocks<WQ>;
}

template<int WQ>
inline constexpr std::array<HrrToBlocks<WQ>, 256> hrr_fixed_table =
  []<int... X>(std::integer_sequence<int, X...>) {
      return std::array<HrrToBlocks<WQ>, 256>{hrr_fixed_entry<WQ, X>()...};
  }(std::make_integer_sequence<int, 256>{});

/// The geometry of a quartet of primitives.
struct QuartetGeometry {
    double p, q, X[3], PA[3], QC[3], T, pre;
};

inline QuartetGeometry quartet_geometry(const EriPair& bra, unsigned i,
                                        const EriPair& ket, unsigned k) {
    constexpr double c = 34.986836655249725693; // 2 pi^(5/2)
    QuartetGeometry g;
    g.p       = bra.p[i];
    g.q       = ket.p[k];
    double r2 = 0.0;
    for(int d = 0; d < 3; ++d) {
        g.X[d] = (bra.near(i)[d] - ket.near(k)[d]) + bra.shift[i] * bra.AB[d] -
                 ket.shift[k] * ket.AB[d];
        g.PA[d] = -bra.fb[i] * bra.AB[d];
        g.QC[d] = -ket.fb[k] * ket.AB[d];
        r2 += g.X[d] * g.X[d];
    }
    g.T   = g.p * g.q / (g.p + g.q) * r2;
    g.pre = c / (g.p * g.q * std::sqrt(g.p + g.q)) * bra.K[i] * ket.K[k];
    return g;
}

/** One step of the vertical recurrences: the entries [e0|f0]^(m) for m below
 *  `m`, in consecutive slots from `t`, from the entries in slots x, y and z
 *  (see HgpPlan). d is the direction lowered, ny and nz the multiplicities
 *  of the y and z terms.
 */
struct HgpStep {
    unsigned t, x, y, z;
    unsigned char m, d, ny, nz;
    /// (d, ny, nz) as one number.
    constexpr unsigned coef() const { return (d * 8u + ny) * 8u + nz; }
};

/// A run of steps of one kind (see make_hgp_plan), in plan order, sorted
/// by (d, ny, nz) so that their coefficients seldom change.
struct HgpSegment {
    unsigned char kind;
    unsigned begin, end;
};

/** The vertical recurrences of Head-Gordon-Pople for one (l_a, l_a + l_b,
 *  l_c, l_c + l_d): only the entries [e0|f0]^(m) the result needs, each
 *  (e, f) with its auxiliary indices m = 0, 1, ... in consecutive slots.
 *  Slots 0 to nbase - 1 hold [00|00]^(m).
 */
struct HgpPlan {
    int la = 0, Lab = 0, lc = 0, Lcd = 0;
    unsigned nslots = 0, nbase = 0;
    std::vector<HgpStep> steps;
    std::vector<HgpSegment> segs;
    /// (slot of [e0|f0]^(0), e * n_hermite(l_c + l_d) + f) of the outputs.
    std::vector<std::pair<unsigned, unsigned>> out;
    /// For each step, the output index above of its [e0|f0]^(0) if no step
    /// reads that entry, else -1: such outputs can go straight to the result
    /// instead of through their slot.
    std::vector<int> gout;
    /// The outputs other than those.
    std::vector<std::pair<unsigned, unsigned>> out_v;
};

/** Kinds of steps. Bra (f = 0, d = cartDir e, e1 = e - 1_d, e2 = e1 - 1_d):
 *      [e]^(m) = PA_d [e1]^(m) - (q/s) PQ_d [e1]^(m+1)
 *              + ny/(2p) ([e2]^(m) - (q/s) [e2]^(m+1)),  ny = (e1)_d;
 *  ket (d = cartDir f, f1 = f - 1_d, f2 = f1 - 1_d, e1 = e - 1_d):
 *      [e|f]^(m) = QC_d [e|f1]^(m) + (p/s) PQ_d [e|f1]^(m+1)
 *              + ny/(2q) ([e|f2]^(m) - (p/s) [e|f2]^(m+1))
 *              + nz/(2s) [e1|f1]^(m+1),  ny = (f1)_d, nz = e_d,
 *  with s = p + q. Kind 0 and 1: bra without and with the y term; kinds 2
 *  to 5: ket, plus 1 with the y term, plus 2 with the z term.
 */
constexpr HgpPlan make_hgp_plan(int la, int Lab, int lc, int Lcd) {
    const auto& T = cart_table();
    const int ne = n_hermite(Lab), nf = n_hermite(Lcd);
    std::vector<int> need(std::size_t(ne) * nf, -1);
    auto raise = [&](int e, int f, int m) {
        int& x = need[std::size_t(e) * nf + f];
        x      = std::max(x, m);
    };
    for(int e = n_hermite(la - 1); e < ne; ++e)
        for(int f = n_hermite(lc - 1); f < nf; ++f) raise(e, f, 0);
    // The direction each entry lowers: one without the y term (and, for the
    // ket, the z term) where possible, which drops those terms.
    std::vector<int> bdir(ne, -1), kdir(std::size_t(ne) * nf, -1);
    for(int e = 1; e < ne; ++e)
        for(int d = 0, best = 99; d < 3; ++d) {
            const int c = T.pw[e][d] >= 2;
            if(T.pw[e][d] > 0 && c < best) best = c, bdir[e] = d;
        }
    for(int e = 0; e < ne; ++e)
        for(int f = 1; f < nf; ++f)
            for(int d = 0, best = 99; d < 3; ++d) {
                const int c = 2 * (T.pw[f][d] >= 2) + (T.pw[e][d] > 0);
                if(T.pw[f][d] > 0 && c < best)
                    best = c, kdir[std::size_t(e) * nf + f] = d;
            }
    // Dependencies have lower f, or f = 0 and lower e: visit downwards.
    for(int f = nf - 1; f >= 0; --f)
        for(int e = ne - 1; e >= 0; --e) {
            const int m = need[std::size_t(e) * nf + f];
            if(m < 0) continue;
            if(f > 0) {
                const int d  = kdir[std::size_t(e) * nf + f];
                const int f1 = T.lower[f][d];
                raise(e, f1, m + 1);
                if(T.pw[f1][d] > 0) raise(e, T.lower[f1][d], m + 1);
                if(T.pw[e][d] > 0) raise(T.lower[e][d], f1, m + 1);
            } else if(e > 0) {
                const int d = bdir[e], e1 = T.lower[e][d];
                raise(e1, 0, m + 1);
                if(T.pw[e1][d] > 0) raise(T.lower[e1][d], 0, m + 1);
            }
        }
    HgpPlan P;
    P.la  = la;
    P.Lab = Lab;
    P.lc  = lc;
    P.Lcd = Lcd;
    std::vector<int> slot(need.size(), -1);
    for(int f = 0; f < nf; ++f)
        for(int e = 0; e < ne; ++e) {
            const int m = need[std::size_t(e) * nf + f];
            if(m < 0) continue;
            slot[std::size_t(e) * nf + f] = static_cast<int>(P.nslots);
            P.nslots += m + 1;
        }
    P.nbase = need[0] + 1;
    auto at = [&](int e, int f) { return slot[std::size_t(e) * nf + f]; };
    // Steps level by level (of e for the bra, of f for the ket), grouped by
    // kind within a level: steps of one level do not depend on each other.
    using Buckets = std::array<std::vector<HgpStep>, 6>;
    auto flush    = [&](Buckets& b) {
        for(unsigned char k = 0; k < 6; ++k) {
            if(b[k].empty()) continue;
            // Stable insertion sort (std::stable_sort is not constexpr).
            for(std::size_t i = 1; i < b[k].size(); ++i)
                for(std::size_t j = i;
                    j > 0 && b[k][j].coef() < b[k][j - 1].coef(); --j)
                    std::swap(b[k][j], b[k][j - 1]);
            const auto begin = static_cast<unsigned>(P.steps.size());
            P.steps.insert(P.steps.end(), b[k].begin(), b[k].end());
            P.segs.push_back({k, begin, static_cast<unsigned>(P.steps.size())});
            b[k].clear();
        }
    };
    Buckets bucket;
    for(int lev = 1; lev <= Lab; ++lev) {
        for(int e = n_hermite(lev - 1); e < n_hermite(lev); ++e) {
            const int m = need[std::size_t(e) * nf];
            if(m < 0) continue;
            const int d = bdir[e], e1 = T.lower[e][d], ny = T.pw[e1][d];
            HgpStep s{};
            s.t  = at(e, 0);
            s.x  = at(e1, 0);
            s.y  = ny > 0 ? at(T.lower[e1][d], 0) : 0;
            s.m  = m + 1;
            s.d  = d;
            s.ny = ny;
            bucket[ny > 0 ? 1 : 0].push_back(s);
        }
        flush(bucket);
    }
    for(int lev = 1; lev <= Lcd; ++lev) {
        for(int f = n_hermite(lev - 1); f < n_hermite(lev); ++f)
            for(int e = 0; e < ne; ++e) {
                const int m = need[std::size_t(e) * nf + f];
                if(m < 0) continue;
                const int d  = kdir[std::size_t(e) * nf + f];
                const int f1 = T.lower[f][d];
                const int ny = T.pw[f1][d], nz = T.pw[e][d];
                HgpStep s{};
                s.t  = at(e, f);
                s.x  = at(e, f1);
                s.y  = ny > 0 ? at(e, T.lower[f1][d]) : 0;
                s.z  = nz > 0 ? at(T.lower[e][d], f1) : 0;
                s.m  = m + 1;
                s.d  = d;
                s.ny = ny;
                s.nz = nz;
                bucket[2 + (ny > 0 ? 1 : 0) + (nz > 0 ? 2 : 0)].push_back(s);
            }
        flush(bucket);
    }
    for(int e = n_hermite(la - 1); e < ne; ++e)
        for(int f = n_hermite(lc - 1); f < nf; ++f)
            P.out.emplace_back(at(e, f), e * nf + f);
    // Entries m = 0 that must stay in their slots: those steps read (x, and
    // y if there is a y term; z is read from m = 1 on), and those no step
    // writes ([00|00]^(0)).
    std::vector<bool> read0(P.nslots, true);
    for(const auto& st : P.steps) read0[st.t] = false;
    for(const auto& sg : P.segs)
        for(unsigned i = sg.begin; i < sg.end; ++i) {
            read0[P.steps[i].x] = true;
            if(sg.kind % 2 == 1) read0[P.steps[i].y] = true;
        }
    std::vector<int> pure(P.nslots, -1);
    for(const auto& [sl, g] : P.out)
        if(read0[sl])
            P.out_v.emplace_back(sl, g);
        else
            pure[sl] = static_cast<int>(g);
    for(const auto& st : P.steps) P.gout.push_back(pure[st.t]);
    return P;
}

/// The plan for (l_a, l_a + l_b, l_c, l_c + l_d), all built on first use.
inline const HgpPlan& hgp_plan(int la, int Lab, int lc, int Lcd) {
    static const std::vector<HgpPlan> plans = [] {
        std::vector<HgpPlan> r(7 * 7 * 4 * 4);
        for(int Lab = 0; Lab <= 6; ++Lab)
            for(int Lcd = 0; Lcd <= 6; ++Lcd)
                for(int la = std::max(0, Lab - 3); la <= std::min(3, Lab); ++la)
                    for(int lc = std::max(0, Lcd - 3); lc <= std::min(3, Lcd);
                        ++lc)
                        r[((Lab * 7 + Lcd) * 4 + la) * 4 + lc] =
                          make_hgp_plan(la, Lab, lc, Lcd);
        return r;
    }();
    return plans[((Lab * 7 + Lcd) * 4 + la) * 4 + lc];
}

/** Whether Head-Gordon-Pople is cheaper for the class (l_a l_b|l_c l_d)
 *  with bra and ket swapped: by a count of
 *  operations of the vertical recurrences and, weighed by 3 for their memory
 *  traffic, of the horizontal ones.
 */
inline bool hgp_swap(int la, int lb, int lc, int ld) {
    static const std::array<bool, 256> table = [] {
        auto hrr = [](int l1, int l2) { // rows h(e, b') of hrr_to_blocks
            int n = 0;
            for(int j = 1; j <= l2; ++j)
                n +=
                  n_cartesian(j) * (n_hermite(l1 + l2 - j) - n_hermite(l1 - 1));
            return n;
        };
        auto cost = [&](int a, int b, int c, int d) {
            const HgpPlan& P = hgp_plan(a, a + b, c, c + d);
            double n         = 0.0;
            for(const auto& sg : P.segs)
                for(unsigned j = sg.begin; j < sg.end; ++j)
                    n += P.steps[j].m * (3.0 + (sg.kind % 2 == 1 ? 3.0 : 0.0) +
                                         (sg.kind >= 4 ? 2.0 : 0.0));
            const int nF = n_hermite(c + d) - n_hermite(c - 1);
            n += 3.0 *
                 (hrr(a, b) * nF + hrr(c, d) * n_cartesian(a) * n_cartesian(b));
            return n;
        };
        std::array<bool, 256> t{};
        for(int a = 0; a < 4; ++a)
            for(int b = 0; b < 4; ++b)
                for(int c = 0; c < 4; ++c)
                    for(int d = 0; d < 4; ++d)
                        t[((a * 4 + b) * 4 + c) * 4 + d] =
                          cost(c, d, a, b) < cost(a, b, c, d);
        return t;
    }();
    return table[((la * 4 + lb) * 4 + lc) * 4 + ld];
}

/** The vertical recurrences of @p P for W quartets of primitives at once,
 *  one per lane; lanes whose bra is null are padding, with a zero
 *  prefactor. If Aligned, lane w belongs to quartet of shells w and its
 *  outputs are written (if @p first) or added to G[g * W + w]; otherwise the
 *  sum over the lanes of each output is added to G[g]. V is scratch space
 *  of P.nslots * W doubles.
 */
/// The quartets of primitives of the W lanes of hgp_lanes().
template<int W>
struct LaneGeom {
    alignas(64) double X[3][W], PA[3][W], QC[3][W];
    alignas(64) double p[W], q[W], K[W], i2p[W], i2q[W];

    using V2 = double __attribute__((vector_size(2 * sizeof(double))));
    [[gnu::always_inline]] static V2 load2(const double* p) {
        V2 v;
        __builtin_memcpy(&v, p, sizeof(v));
        return v;
    }
    [[gnu::always_inline]] static void store2(double* p, V2 v) {
        __builtin_memcpy(p, &v, sizeof(v));
    }
    /** Lanes w and w + 1: the quartets of primitives with records (see
     *  EriPair::aos_record) b0 and c0, and b1 and c1, of pairs with AB
     *  ab[d] and CD cd[d] (lane w, then w + 1). Without Rec, only what the
     *  recurrences do not need: X, p, q and K.
     */
    template<bool Rec>
    [[gnu::always_inline]] void put2(int w, const double* b0, const double* b1,
                                     const double* c0, const double* c1,
                                     const V2* ab, const V2* cd) {
        auto lo = [](V2 x, V2 y) {
            return __builtin_shufflevector(x, y, 0, 2);
        };
        auto hi = [](V2 x, V2 y) {
            return __builtin_shufflevector(x, y, 1, 3);
        };
        V2 x0 = load2(b0), x1 = load2(b1), y0 = load2(c0), y1 = load2(c1);
        store2(X[0] + w, lo(x0, x1) - lo(y0, y1));
        store2(X[1] + w, hi(x0, x1) - hi(y0, y1));
        x0 = load2(b0 + 2), x1 = load2(b1 + 2);
        y0 = load2(c0 + 2), y1 = load2(c1 + 2);
        store2(X[2] + w, lo(x0, x1) - lo(y0, y1));
        if constexpr(Rec) {
            const V2 mb = hi(x0, x1), mk = hi(y0, y1);
            for(int d = 0; d < 3; ++d) {
                store2(PA[d] + w, mb * ab[d]);
                store2(QC[d] + w, mk * cd[d]);
            }
        }
        x0 = load2(b0 + 4), x1 = load2(b1 + 4);
        y0 = load2(c0 + 4), y1 = load2(c1 + 4);
        store2(p + w, lo(x0, x1));
        store2(q + w, lo(y0, y1));
        store2(K + w, hi(x0, x1) * hi(y0, y1));
        if constexpr(Rec) {
            x0 = load2(b0 + 6), x1 = load2(b1 + 6);
            y0 = load2(c0 + 6), y1 = load2(c1 + 6);
            store2(i2p + w, lo(x0, x1));
            store2(i2q + w, lo(y0, y1));
        }
    }
    /// Lane w alone, as put2().
    void put1(int w, const double* b, const double* c, const double* AB,
              const double* CD) {
        for(int d = 0; d < 3; ++d) {
            X[d][w]  = b[d] - c[d];
            PA[d][w] = b[3] * AB[d];
            QC[d][w] = c[3] * CD[d];
        }
        p[w]   = b[4];
        q[w]   = c[4];
        K[w]   = b[5] * c[5];
        i2p[w] = b[6];
        i2q[w] = c[6];
    }
    /** Lanes 0 to n - 1: the quartets of primitives ik[0..n) (see
     *  HrrScratch) of @p bra and @p ket; the rest padding. Without Rec,
     *  only what the recurrences do not need: X, p, q and K.
     */
    template<bool Rec>
    void fill(const EriPair& bra, const EriPair& ket, const std::uint32_t* ik,
              int n) {
        const double *ba = bra.aos.data(), *ka = ket.aos.data();
        V2 ab[3], cd[3];
        for(int d = 0; d < 3; ++d) {
            ab[d] = V2{bra.AB[d], bra.AB[d]};
            cd[d] = V2{ket.AB[d], ket.AB[d]};
        }
        int w = 0;
        for(; w + 1 < n; w += 2)
            put2<Rec>(w, ba + 8 * (ik[w] >> 16), ba + 8 * (ik[w + 1] >> 16),
                      ka + 8 * (ik[w] & 0xffff), ka + 8 * (ik[w + 1] & 0xffff),
                      ab, cd);
        if(w < n)
            put1(w, ba + 8 * (ik[w] >> 16), ka + 8 * (ik[w] & 0xffff),
                 bra.AB.data(), ket.AB.data());
        for(int v = n; v < W; ++v) pad(v);
    }
    /// Lane w: padding, with no weight.
    void pad(int w) {
        for(int d = 0; d < 3; ++d) X[d][w] = PA[d][w] = QC[d][w] = 0.0;
        p[w] = q[w] = 1.0;
        K[w]        = 0.0;
        i2p[w] = i2q[w] = 0.5;
    }
};

/// The plan of one class as constants, for hgp_vrr_fixed().
template<int la, int Lab, int lc, int Lcd>
struct FixedHgpPlan {
    static constexpr std::size_t n =
      make_hgp_plan(la, Lab, lc, Lcd).steps.size();
    static constexpr auto steps = [] {
        const HgpPlan P = make_hgp_plan(la, Lab, lc, Lcd);
        std::array<HgpStep, n> r{};
        for(std::size_t i = 0; i < n; ++i) r[i] = P.steps[i];
        return r;
    }();
    static constexpr auto kinds = [] {
        const HgpPlan P = make_hgp_plan(la, Lab, lc, Lcd);
        std::array<unsigned char, n> r{};
        for(const auto& sg : P.segs)
            for(unsigned i = sg.begin; i < sg.end; ++i) r[i] = sg.kind;
        return r;
    }();
    static constexpr auto gout = [] {
        const HgpPlan P = make_hgp_plan(la, Lab, lc, Lcd);
        std::array<int, n> r{};
        for(std::size_t i = 0; i < n; ++i) r[i] = P.gout[i];
        return r;
    }();
};

/// The lanes of W doubles as one vector.
template<int W>
using LaneVec = double __attribute__((vector_size(W * sizeof(double))));

template<int W>
[[gnu::always_inline]] inline LaneVec<W> lane_load(const double* p) {
    LaneVec<W> v;
    __builtin_memcpy(&v, p, sizeof(v));
    return v;
}

template<int W>
[[gnu::always_inline]] inline void lane_store(double* p, LaneVec<W> v) {
    __builtin_memcpy(p, &v, sizeof(v));
}

/// The coefficients of hgp_vrr_fixed() common to all steps.
template<int W>
struct HgpLaneCoefs {
    alignas(64) double wp[W], wq[W], i2s[W];
    /// -(q/s) PQ_d and (p/s) PQ_d (bra and ket), made once rather than by each
    /// step.
    alignas(64) double bx[2][3][W];
};

/** Step I of plan F (see hgp_lanes()) for lanes h to h + H - 1. If Direct,
 *  an output no step reads goes to G (lane w of output k at G[k * W + w]),
 *  written if @p first or else added, instead of to its slot.
 */
template<class F, std::size_t I, int W, int H, bool Direct>
[[gnu::always_inline]] inline void hgp_fixed_step(const LaneGeom<W>& g,
                                                  const HgpLaneCoefs<W>& c,
                                                  double* __restrict V,
                                                  double* __restrict G,
                                                  bool first, int h) {
    using Vec           = LaneVec<H>;
    constexpr HgpStep s = F::steps[I];
    constexpr int kind  = F::kinds[I];
    constexpr bool br   = kind < 2;
    auto ld             = [h](const double* p) { return lane_load<H>(p + h); };
    const Vec a         = ld(br ? g.PA[s.d] : g.QC[s.d]);
    const Vec b         = ld(c.bx[br ? 0 : 1][s.d]);
    double* v           = V + std::size_t(s.t) * W;
    const double* x     = V + std::size_t(s.x) * W;
    const double* y     = V + std::size_t(s.y) * W;
    const double* z     = V + std::size_t(s.z + 1) * W;
    for(int m = 0; m < s.m; ++m) {
        Vec r = a * ld(x + m * W) + b * ld(x + (m + 1) * W);
        if constexpr(kind == 1 || kind == 3 || kind == 5)
            r += double(s.ny) * ld(br ? g.i2p : g.i2q) *
                 (ld(y + m * W) +
                  (br ? ld(c.wp) : -ld(c.wq)) * ld(y + (m + 1) * W));
        if constexpr(kind >= 4) r += double(s.nz) * ld(c.i2s) * ld(z + m * W);
        if constexpr(Direct && F::gout[I] >= 0) {
            if(m == 0) {
                double* o = G + std::size_t(F::gout[I]) * W + h;
                lane_store<H>(o, first ? r : r + lane_load<H>(o));
                continue;
            }
        }
        lane_store<H>(v + m * W + h, r);
    }
}

template<class F, int W, int H, bool Direct, std::size_t... I>
[[gnu::always_inline]] inline void hgp_fixed_steps(
  const LaneGeom<W>& g, const HgpLaneCoefs<W>& c, double* __restrict V,
  double* __restrict G, bool first, int h, std::index_sequence<I...>) {
    (hgp_fixed_step<F, I, W, H, Direct>(g, c, V, G, first, h), ...);
}

/** The steps of hgp_lanes() for one class, unrolled: for small classes,
 *  where interpreting the plan costs more than its arithmetic.
 */
template<int la, int Lab, int lc, int Lcd, int W, bool Direct>
inline void hgp_vrr_fixed(const LaneGeom<W>& g, const double* wp,
                          const double* wq, const double* i2s,
                          double* __restrict V, double* __restrict G,
                          bool first) {
    using F = FixedHgpPlan<la, Lab, lc, Lcd>;
    HgpLaneCoefs<W> c;
    lane_store<W>(c.wp, lane_load<W>(wp));
    lane_store<W>(c.wq, lane_load<W>(wq));
    lane_store<W>(c.i2s, lane_load<W>(i2s));
    for(int d = 0; d < 3; ++d) {
        lane_store<W>(c.bx[0][d], lane_load<W>(wp) * lane_load<W>(g.X[d]));
        lane_store<W>(c.bx[1][d], lane_load<W>(wq) * lane_load<W>(g.X[d]));
    }
    // Lanes h to h + H - 1 at a time. In pairs for small classes of
    // quartets of primitives (not Direct), whose entries then mostly stay in
    // registers (measured on an M3 Max: up to 24% faster); else all at once.
    constexpr int H = Direct ? W : F::n <= 70 ? std::min(W, 2) : std::min(W, 8);
    for(int h = 0; h < W; h += H)
        hgp_fixed_steps<F, W, H, Direct>(g, c, V, G, first, h,
                                         std::make_index_sequence<F::n>{});
}

/// The largest l_a + l_b + l_c + l_d with unrolled steps.
inline constexpr int hgp_fixed_max = 5;

template<int W>
using HgpVrrFixed = void (*)(const LaneGeom<W>&, const double*, const double*,
                             const double*, double*, double*, bool);

/// hgp_vrr_fixed() for entry X = (l_a * 8 + L_ab) * 4 + l_c of
/// hgp_fixed_table, if a class of total L.
template<int L, int W, bool Direct, int X>
constexpr HgpVrrFixed<W> hgp_fixed_entry() {
    constexpr int la = X / 32, Lab = X / 4 % 8, lc = X % 4, Lcd = L - Lab;
    if constexpr(Lab <= L && la <= Lab && Lab - la <= 3 && lc <= Lcd &&
                 Lcd - lc <= 3)
        return &hgp_vrr_fixed<la, Lab, lc, Lcd, W, Direct>;
    else
        return nullptr;
}

/// hgp_vrr_fixed() of each class of total L, by (l_a * 8 + L_ab) * 4 + l_c.
template<int L, int W, bool Direct>
inline constexpr std::array<HgpVrrFixed<W>, 128> hgp_fixed_table =
  []<int... X>(std::integer_sequence<int, X...>) {
      return std::array<HgpVrrFixed<W>, 128>{
        hgp_fixed_entry<L, W, Direct, X>()...};
  }(std::make_integer_sequence<int, 128>{});

/** The vertical recurrences of @p P for the W quartets of primitives of
 *  @p g, one per lane. If Aligned, lane w belongs to quartet of shells w
 *  and its outputs are written (if @p first) or added to G[g * W + w];
 *  otherwise the sum over the lanes of each output is. V is scratch space
 *  of P.nslots * W doubles.
 */
template<int L, int W, bool Aligned>
inline void hgp_lanes(const HgpPlan& P, const LaneGeom<W>& g,
                      const double* boys_data, double* __restrict V, double* G,
                      bool first) {
    alignas(64) double Tv[W], pre[W], wp[W], wq[W], i2s[W];
#pragma omp simd
    for(int w = 0; w < W; ++w) {
        const double p = g.p[w], q = g.q[w], s = p + q;
        const double r = 1.0 / std::sqrt(s), is = r * r;
        const double X0 = g.X[0][w], X1 = g.X[1][w], X2 = g.X[2][w];
        pre[w] = g.K[w] * r;
        Tv[w]  = p * q * is * (X0 * X0 + X1 * X1 + X2 * X2);
        wp[w]  = -q * is;
        wq[w]  = p * is;
        i2s[w] = 0.5 * is;
    }
    double f[L + 1][W];
    boys<L, W>(boys_data, Tv, f);
    for(unsigned m = 0; m < P.nbase; ++m)
        for(int w = 0; w < W; ++w) V[m * W + w] = pre[w] * f[m][w];
    const HgpStep* steps = P.steps.data();
    // Each kind keeps the coefficients of a run of steps in locals, which
    // stay in registers over it, and reloads them when they change. Each
    // slot is one vector of the lanes, and [.]^(m+1) of one level is
    // [.]^(m) of the next.
    using Vec = double __attribute__((vector_size(W * sizeof(double))));
    auto load = [](const double* p) {
        Vec v;
        __builtin_memcpy(&v, p, sizeof(Vec));
        return v;
    };
    auto store = [](double* p, const Vec& v) {
        __builtin_memcpy(p, &v, sizeof(Vec));
    };
    auto lanes = [&](const double* p) { return load(p); };
    // Whether the outputs no step reads go straight to G (see
    // hgp_fixed_step): for quartets of shells in lanes, unrolled only for
    // eight lanes.
    constexpr bool direct = Aligned && (L > hgp_fixed_max || W == 8);
    bool fixed            = false;
    if constexpr(L <= hgp_fixed_max) {
        fixed = true;
        hgp_fixed_table<L, W, direct>[(P.la * 8 + P.Lab) * 4 + P.lc](
          g, wp, wq, i2s, V, G, first);
    }
    // Entry m of step s, to its slot v or (see direct) to G.
    auto put = [&](const HgpStep* s, double* v, int m, const Vec& r) {
        if constexpr(direct) {
            const int k = P.gout[std::size_t(s - steps)];
            if(m == 0 && k >= 0) {
                double* o = G + std::size_t(k) * W;
                store(o, first ? r : r + load(o));
                return;
            }
        }
        store(v + m * W, r);
    };
    for(const auto& sg : P.segs) {
        if(fixed) break;
        const HgpStep* const s0 = steps + sg.begin;
        const HgpStep* const s1 = steps + sg.end;
        unsigned cur            = ~0u;
        Vec a, b, c, e, f;
        switch(sg.kind) {
            case 0:
            case 2:
                for(const HgpStep* s = s0; s != s1; ++s) {
                    if(s->coef() != cur) {
                        cur           = s->coef();
                        const bool br = sg.kind == 0;
                        a             = lanes(br ? g.PA[s->d] : g.QC[s->d]);
                        b             = lanes(br ? wp : wq) * lanes(g.X[s->d]);
                    }
                    double* v       = V + std::size_t(s->t) * W;
                    const double* x = V + std::size_t(s->x) * W;
                    Vec x0          = load(x);
                    for(int m = 0, M = s->m; m < M; ++m) {
                        const Vec x1 = load(x + (m + 1) * W);
                        put(s, v, m, a * x0 + b * x1);
                        x0 = x1;
                    }
                }
                break;
            case 1:
            case 3:
                for(const HgpStep* s = s0; s != s1; ++s) {
                    if(s->coef() != cur) {
                        cur           = s->coef();
                        const bool br = sg.kind == 1;
                        a             = lanes(br ? g.PA[s->d] : g.QC[s->d]);
                        b             = lanes(br ? wp : wq) * lanes(g.X[s->d]);
                        c = double(s->ny) * lanes(br ? g.i2p : g.i2q);
                        e = br ? lanes(wp) : -lanes(wq);
                    }
                    double* v       = V + std::size_t(s->t) * W;
                    const double* x = V + std::size_t(s->x) * W;
                    const double* y = V + std::size_t(s->y) * W;
                    Vec x0 = load(x), y0 = load(y);
                    for(int m = 0, M = s->m; m < M; ++m) {
                        const Vec x1 = load(x + (m + 1) * W);
                        const Vec y1 = load(y + (m + 1) * W);
                        put(s, v, m, a * x0 + b * x1 + c * (y0 + e * y1));
                        x0 = x1;
                        y0 = y1;
                    }
                }
                break;
            case 4:
                for(const HgpStep* s = s0; s != s1; ++s) {
                    if(s->coef() != cur) {
                        cur = s->coef();
                        a   = lanes(g.QC[s->d]);
                        b   = lanes(wq) * lanes(g.X[s->d]);
                        f   = double(s->nz) * lanes(i2s);
                    }
                    double* v       = V + std::size_t(s->t) * W;
                    const double* x = V + std::size_t(s->x) * W;
                    const double* z = V + std::size_t(s->z + 1) * W;
                    Vec x0          = load(x);
                    for(int m = 0, M = s->m; m < M; ++m) {
                        const Vec x1 = load(x + (m + 1) * W);
                        put(s, v, m, a * x0 + b * x1 + f * load(z + m * W));
                        x0 = x1;
                    }
                }
                break;
            default:
                for(const HgpStep* s = s0; s != s1; ++s) {
                    if(s->coef() != cur) {
                        cur = s->coef();
                        a   = lanes(g.QC[s->d]);
                        b   = lanes(wq) * lanes(g.X[s->d]);
                        c   = double(s->ny) * lanes(g.i2q);
                        e   = -lanes(wq);
                        f   = double(s->nz) * lanes(i2s);
                    }
                    double* v       = V + std::size_t(s->t) * W;
                    const double* x = V + std::size_t(s->x) * W;
                    const double* y = V + std::size_t(s->y) * W;
                    const double* z = V + std::size_t(s->z + 1) * W;
                    Vec x0 = load(x), y0 = load(y);
                    for(int m = 0, M = s->m; m < M; ++m) {
                        const Vec x1 = load(x + (m + 1) * W);
                        const Vec y1 = load(y + (m + 1) * W);
                        put(s, v, m,
                            a * x0 + b * x1 + c * (y0 + e * y1) +
                              f * load(z + m * W));
                        x0 = x1;
                        y0 = y1;
                    }
                }
                break;
        }
    }
    if constexpr(Aligned) {
        // As vectors: G may alias V as far as the compiler knows.
        using Vec = double __attribute__((vector_size(W * sizeof(double))));
        for(const auto& [sl, g] : direct ? P.out_v : P.out) {
            Vec v, x;
            __builtin_memcpy(&v, V + std::size_t(sl) * W, sizeof(Vec));
            if(!first) {
                __builtin_memcpy(&x, G + std::size_t(g) * W, sizeof(Vec));
                v = v + x;
            }
            __builtin_memcpy(G + std::size_t(g) * W, &v, sizeof(Vec));
        }
    } else {
        for(const auto& [sl, g] : P.out) {
            const double* v = V + std::size_t(sl) * W;
            double sum      = 0.0;
            for(int w = 0; w < W; ++w) sum += v[w];
            G[g] = first ? sum : G[g] + sum;
        }
    }
}

/** Appends to S.ik the quartets of primitives of bra and ket which survive
 *  screening.
 */
inline void hrr_survivors(const EriPair& bra, const EriPair& ket, double thr,
                          HrrScratch& S) {
    const unsigned nb = bra.size(), nk = ket.size();
    std::size_t n = S.nik;
    // Room for every quartet, and for the stores below to run 3 past it.
    const std::size_t need = n + std::size_t(nb) * nk + 4;
    if(S.ik.size() < need) S.ik.resize(2 * need);
    std::uint32_t* l = S.ik.data();
    const bool all =
      !(std::min(bra.Smin * ket.Vmin, bra.Vmin * ket.Smin) < thr);
    if(all) {
        // Row a, four at a time; the stores past its end are overwritten
        // by the next row.
        using U4      = std::uint32_t __attribute__((vector_size(16)));
        const U4 iota = {0, 1, 2, 3};
        for(unsigned a = 0; a < nb; ++a) {
            std::uint32_t* r = l + n + std::size_t(a) * nk;
            const U4 base    = iota + (a << 16);
            for(unsigned b = 0; b < nk; b += 4) {
                const U4 v = base + b;
                __builtin_memcpy(r + b, &v, sizeof(v));
            }
        }
        n += std::size_t(nb) * nk;
    } else {
        const double *Sb = bra.S.data(), *Vb = bra.V.data();
        const double *Sk = ket.S.data(), *Vk = ket.V.data();
        for(unsigned a = 0; a < nb; ++a) {
            // No quartet of row a survives if its bound with the ket's
            // largest S and V does not: the products are monotone.
            if(std::min(Sb[a] * ket.Vmax, Vb[a] * ket.Smax) < thr) continue;
            // Two at a time: the tests as vectors, then the conditional
            // appends.
            using V2    = double __attribute__((vector_size(16)));
            using M2    = long long __attribute__((vector_size(16)));
            const V2 sa = {Sb[a], Sb[a]}, va = {Vb[a], Vb[a]};
            const V2 t2 = {thr, thr};
            unsigned b  = 0;
            for(; b + 1 < nk; b += 2) {
                V2 vk, sk;
                __builtin_memcpy(&vk, Vk + b, sizeof(V2));
                __builtin_memcpy(&sk, Sk + b, sizeof(V2));
                const V2 x = sa * vk, y = va * sk;
                const M2 keep = !((x < y ? x : y) < t2);
                l[n]          = a << 16 | b;
                n -= keep[0];
                l[n] = a << 16 | (b + 1);
                n -= keep[1];
            }
            if(b < nk) {
                l[n] = a << 16 | b;
                n += !(std::min(Sb[a] * Vk[b], Vb[a] * Sk[b]) < thr);
            }
        }
    }
    S.nik = n;
}

/// A quartet of shells for the Head-Gordon-Pople kernels.
struct HgpQuartet {
    HrrQuartet h;
    double thr;
};

/** Head-Gordon-Pople for up to WQ quartets of shells of one class: the
 *  vertical recurrences of Obara and Saika for all their quartets of
 *  primitives in SIMD lanes, contraction, then hrr_to_blocks() with one
 *  quartet of shells per lane. With WQ = 1, the lanes are the quartets of
 *  primitives of the one quartet of shells, sixteen at a time if L <= 3,
 *  else eight. With WQ = 8,
 *  lane w is quartet of shells w, and pass j computes its j-th quartet of
 *  primitives.
 */
template<int L, int WQ>
inline void hgp_group(const HgpQuartet* qs, int nq, const double* boys_data) {
    const EriPair& B0 = *qs[0].h.bra;
    const EriPair& K0 = *qs[0].h.ket;
    const int Lab = B0.la + B0.lb, Lcd = K0.la + K0.lb;
    const int ne = n_hermite(Lab), nf = n_hermite(Lcd);
    auto& S = hrr_scratch();
    S.nik   = 0;
    HrrQuartet hq[WQ];
    unsigned start[WQ + 1];
    int kept = 0;
    start[0] = 0;
    for(int x = 0; x < nq; ++x) {
        hrr_survivors(*qs[x].h.bra, *qs[x].h.ket, qs[x].thr, S);
        if(S.nik > start[kept]) {
            hq[kept++]  = qs[x].h;
            start[kept] = static_cast<unsigned>(S.nik);
        } else // its block, in any order
            std::fill(qs[x].h.out,
                      qs[x].h.out +
                        std::size_t(qs[x].h.bra->nab) * qs[x].h.ket->nab,
                      0.0);
    }
    if(kept == 0) return;
    const HgpPlan& P        = hgp_plan(B0.la, Lab, K0.la, Lcd);
    double* V               = grow(S.v, std::size_t(P.nslots) * 16);
    double* G               = grow(S.g, std::size_t(ne) * nf * WQ);
    const std::uint32_t* ik = S.ik.data();
    if constexpr(WQ == 1) {
        const int n = static_cast<int>(S.nik);
        auto run    = [&](int c, auto w_tag) {
            constexpr int W = decltype(w_tag)::value;
            LaneGeom<W> g;
            g.template fill<(L > 0)>(B0, K0, ik + c, std::min(W, n - c));
            hgp_lanes<L, W, false>(P, g, boys_data, V, G, c == 0);
        };
        int c = 0;
        // Sixteen lanes a call where the call's latency, not its arithmetic,
        // is the cost (measured on an M3 Max: 12% to 29% less per lane for
        // L <= 3).
        if constexpr(L <= 3) {
            for(; n - c >= 16; c += 16)
                run(c, std::integral_constant<int, 16>{});
            if(n - c > 12) {
                run(c, std::integral_constant<int, 16>{});
                c = n;
            }
        }
        for(; n - c >= 8; c += 8) run(c, std::integral_constant<int, 8>{});
        const int r = n - c;
        if(r == 1)
            run(c, std::integral_constant<int, 1>{});
        else if(r == 2)
            run(c, std::integral_constant<int, 2>{});
        else if(r > 2 && r <= 4)
            run(c, std::integral_constant<int, 4>{});
        else if(r > 4)
            run(c, std::integral_constant<int, 8>{});
    } else {
        unsigned jmax = 0;
        for(int q = kept + 1; q <= WQ; ++q) start[q] = start[kept];
        for(int q = 0; q < kept; ++q)
            jmax = std::max(jmax, start[q + 1] - start[q]);
        LaneGeom<WQ> g;
        using V2 = typename LaneGeom<WQ>::V2;
        V2 ab[WQ / 2 + 1][3], cd[WQ / 2 + 1][3];
        for(int q = 0; q + 1 < kept; q += 2)
            for(int d = 0; d < 3; ++d) {
                ab[q / 2][d] = V2{hq[q].bra->AB[d], hq[q + 1].bra->AB[d]};
                cd[q / 2][d] = V2{hq[q].ket->AB[d], hq[q + 1].ket->AB[d]};
            }
        auto rec = [&](int q, unsigned x, bool bra) {
            const EriPair& E = bra ? *hq[q].bra : *hq[q].ket;
            return E.aos.data() + 8 * (bra ? ik[x] >> 16 : ik[x] & 0xffff);
        };
        for(unsigned j = 0; j < jmax; ++j) {
            for(int q = 0; q < WQ; q += 2) {
                const unsigned x0 = start[q] + j, x1 = start[q + 1] + j;
                if(q + 1 < kept && x0 < start[q + 1] && x1 < start[q + 2]) {
                    g.template put2<true>(
                      q, rec(q, x0, true), rec(q + 1, x1, true),
                      rec(q, x0, false), rec(q + 1, x1, false), ab[q / 2],
                      cd[q / 2]);
                    continue;
                }
                for(int v = q; v < q + 2; ++v) {
                    const unsigned x = start[v] + j;
                    if(v < kept && x < start[v + 1])
                        g.put1(v, rec(v, x, true), rec(v, x, false),
                               hq[v].bra->AB.data(), hq[v].ket->AB.data());
                    else
                        g.pad(v);
                }
            }
            hgp_lanes<L, WQ, true>(P, g, boys_data, V, G, j == 0);
        }
    }
    hrr_fixed_table<WQ>[((B0.la * 4 + B0.lb) * 4 + K0.la) * 4 + K0.lb](
      hq, kept, G, nf, S);
}

/** Head-Gordon-Pople for any number of quartets of shells of one class,
 *  sorted by their number of quartets of primitives, most first. Those
 *  with at least eight fill the SIMD lanes alone; the rest go in groups of
 *  eight, one per lane, and those left over in a group of 1, 2, 4 or 8.
 */
template<int L>
inline void hgp_batch(const HgpQuartet* qs, std::size_t n,
                      const double* boys_data) {
    std::size_t x = 0;
    // Quartets with enough quartets of primitives to fill the lanes alone
    // (qs is sorted by their number, most first).
    for(; x < n && qs[x].h.bra->size() * qs[x].h.ket->size() >= 8; ++x)
        hgp_group<L, 1>(qs + x, 1, boys_data);
    n -= x;
    qs += x;
    x = 0;
    for(; n - x >= 8; x += 8) hgp_group<L, 8>(qs + x, 8, boys_data);
    const int r = static_cast<int>(n - x);
    if(r == 1)
        hgp_group<L, 1>(qs + x, 1, boys_data);
    else if(r == 2)
        hgp_group<L, 2>(qs + x, 2, boys_data);
    else if(r <= 4 && r > 2)
        hgp_group<L, 4>(qs + x, r, boys_data);
    else if(r > 4)
        hgp_group<L, 8>(qs + x, r, boys_data);
}

/// Head-Gordon-Pople for one quartet of shells (see hgp_group).
template<int L>
inline void hgp_kernel(const EriPair& bra, const EriPair& ket, double thr,
                       const double* boys_data, double* out,
                       const BlockStrides& st) {
    const HgpQuartet q{{&bra, &ket, out, st}, thr};
    hgp_group<L, 1>(&q, 1, boys_data);
}

/** @brief The Rys nodes and weights for n <= 2, from the Boys functions.
 *
 *  The moments sum_r w_r u_r^m equal F_m(T). For one node, w = F_0 and
 *  u = F_1 / F_0. For two, the nodes are the roots of u^2 + c_1 u + c_0,
 *  where [F_0 F_1; F_1 F_2] [c_0; c_1] = -[F_2; F_3], and the weights
 *  match F_0 and F_1. The 2x2 system is well conditioned: its determinant
 *  is 4/9 of F_0 F_2 at T = 0 and tends to 2/3 of it as T grows.
 */
template<int N>
inline void rys_roots_from_moments(const double* boys_data, double T, double* u,
                                   double* w) {
    static_assert(N == 1 || N == 2);
    double f[2 * N][1];
    const double Tv[1] = {T};
    boys<2 * N - 1, 1>(boys_data, Tv, f);
    if constexpr(N == 1) {
        w[0] = f[0][0];
        u[0] = f[1][0] / f[0][0];
    } else {
        const double F0 = f[0][0], F1 = f[1][0], F2 = f[2][0], F3 = f[3][0];
        const double det = F0 * F2 - F1 * F1;
        const double c0  = (F1 * F3 - F2 * F2) / det;
        const double c1  = (F1 * F2 - F0 * F3) / det;
        // Roots of u^2 + c1 u + c0, computed without cancellation.
        const double disc = std::sqrt(c1 * c1 - 4.0 * c0);
        const double big  = 0.5 * (-c1 + disc); // c1 < 0, so both terms add
        u[0]              = c0 / big;
        u[1]              = big;
        w[0]              = (F1 - u[1] * F0) / (u[0] - u[1]);
        w[1]              = F0 - w[0];
    }
}

/** Rys quadrature: at each node, the recurrences in each direction, then
 *  the weighted sum of the products, then contraction, then hrr_to_block().
 */
template<int L>
inline void rys_kernel(const EriPair& bra, const EriPair& ket, double thr,
                       const double* boys_data, double* out,
                       const BlockStrides& st) {
    constexpr int nr = L / 2 + 1;
    const auto& T    = cart_table();
    const int Lab = bra.la + bra.lb, Lcd = ket.la + ket.lb;
    const int ne = n_hermite(Lab), nf = n_hermite(Lcd);
    auto& S = hrr_scratch();
    std::fill_n(grow(S.g, std::size_t(ne) * nf), std::size_t(ne) * nf, 0.0);
    bool any = false;
    // I[d][e_d][f_d] at one node.
    double I[nr][3][hrr_max_l + 1][hrr_max_l + 1];
    for(unsigned i = 0; i < bra.size(); ++i)
        for(unsigned k = 0; k < ket.size(); ++k) {
            if(std::min(bra.S[i] * ket.V[k], bra.V[i] * ket.S[k]) < thr)
                continue;
            any            = true;
            const auto g   = quartet_geometry(bra, i, ket, k);
            const double s = g.p + g.q, wp = g.q / s, wq = g.p / s;
            double u[nr], w[nr];
            if constexpr(nr <= 2) {
                rys_roots_from_moments<nr>(boys_data, g.T, u, w);
            } else {
                rys_roots(nr, g.T, u, w);
            }
            for(int r = 0; r < nr; ++r)
                for(int d = 0; d < 3; ++d) {
                    const double c0  = g.PA[d] - wp * g.X[d] * u[r];
                    const double c0p = g.QC[d] + wq * g.X[d] * u[r];
                    const double b1  = (1.0 - wp * u[r]) / (2.0 * g.p);
                    const double b1p = (1.0 - wq * u[r]) / (2.0 * g.q);
                    const double b0  = u[r] / (2.0 * s);
                    auto& J          = I[r][d];
                    J[0][0]          = 1.0;
                    for(int e = 0; e < Lab; ++e)
                        J[e + 1][0] =
                          c0 * J[e][0] + (e > 0 ? e * b1 * J[e - 1][0] : 0.0);
                    for(int f = 0; f < Lcd; ++f)
                        for(int e = 0; e <= Lab; ++e)
                            J[e][f + 1] =
                              c0p * J[e][f] +
                              (f > 0 ? f * b1p * J[e][f - 1] : 0.0) +
                              (e > 0 ? e * b0 * J[e - 1][f] : 0.0);
                }
            for(int e = n_hermite(bra.la - 1); e < ne; ++e)
                for(int fi = n_hermite(ket.la - 1); fi < nf; ++fi) {
                    const auto& pe = T.pw[e];
                    const auto& pf = T.pw[fi];
                    double sum     = 0.0;
                    for(int r = 0; r < nr; ++r)
                        sum += w[r] * I[r][0][pe[0]][pf[0]] *
                               I[r][1][pe[1]][pf[1]] * I[r][2][pe[2]][pf[2]];
                    S.g[e * nf + fi] += g.pre * sum;
                }
        }
    if(!any) {
        std::fill(out, out + std::size_t(bra.nab) * ket.nab, 0.0);
        return;
    }
    const HrrQuartet hq{&bra, &ket, out, st};
    hrr_to_blocks<1>(&hq, 1, S.g.data(), nf, S);
}

/// A kernel which ends with hrr_to_block(): writes the block (ab|cd) of the
/// pairs bra and ket to out with strides st, if any quartet survives.
using hrr_kernel_t = void (*)(const EriPair& bra, const EriPair& ket,
                              double thr, const double* boys_data, double* out,
                              const BlockStrides& st);

template<int... L>
constexpr std::array<hrr_kernel_t, sizeof...(L)> hgp_kernel_table(
  std::integer_sequence<int, L...>) {
    return {&hgp_kernel<L>...};
}

template<int... L>
constexpr std::array<hrr_kernel_t, sizeof...(L)> rys_kernel_table(
  std::integer_sequence<int, L...>) {
    return {&rys_kernel<L>...};
}

/// Batches of Head-Gordon-Pople quartets of one class (see hgp_batch).
using hgp_batch_t = void (*)(const HgpQuartet* qs, std::size_t n,
                             const double* boys_data);

template<int... L>
constexpr std::array<hgp_batch_t, sizeof...(L)> hgp_batch_table(
  std::integer_sequence<int, L...>) {
    return {&hgp_batch<L>...};
}

/// The batch kernels for the sum of the four angular momenta, up to 12.
inline constexpr auto hgp_batches =
  hgp_batch_table(std::make_integer_sequence<int, 13>{});

/// The kernels for the sum of the four angular momenta, up to 12.
inline constexpr auto hgp_kernels =
  hgp_kernel_table(std::make_integer_sequence<int, 13>{});
inline constexpr auto rys_kernels =
  rys_kernel_table(std::make_integer_sequence<int, 13>{});

} // namespace integrals::vibe_ints::detail
