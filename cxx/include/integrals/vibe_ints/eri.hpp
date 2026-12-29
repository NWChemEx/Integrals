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
#include "detail/eri_hrr.hpp"
#include "detail/eri_md.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <utility>

/** @file eri.hpp
 *
 *  Electron repulsion integrals (ab|cd), in chemists' notation, over
 *  contracted Cartesian Gaussians, L <= 3.
 *
 *  Accuracy contract: every element is within `tau`, in hartree, of the exact
 *  integral of the libint-normalized basis functions (see shell.hpp).
 *
 *  The error has two sources:
 *
 *  - Screening, at most tau / 4 for any element. For a pair of primitives
 *    with n = l_a + l_b, R = |A - B|, and p = alpha + beta, let
 *
 *        S = |c_a c_b| (pi / p)^(3/2) g_n (R + p^(-1/2))^n exp(-mu R^2),
 *        V = |c_a c_b| (2 pi / p) g_n (R + s_n)^n exp(-mu R^2),
 *        s_n = (1 + sqrt(n / (2 e))) p^(-1/2).
 *
 *    S bounds the integral of |g_a g_b| (the overlap's bound), and V bounds
 *    the integral of |g_a g_b| / |r - C| for every C (the nuclear
 *    attraction's bound). Hence a quartet of primitives contributes at most
 *    min(S_ab V_cd, V_ab S_cd) to each element of its block (LeanEST
 *    `LeanEST/Approx/EriScreening.lean`). A quartet is dropped only when this
 *    is below tau / (4 K_a K_b K_c K_d), K the numbers of primitives, so the
 *    dropped terms of any element sum to less than tau / 4. Pairs of
 *    primitives which are dropped in every quartet are dropped ahead of time,
 *    and so are quartets of shells whose largest bounds are too small.
 *
 *    Independently, a quartet of shells is dropped whole when
 *    Q_ab Q_cd < tau / 4 (EriOptions::schwarz). By the Cauchy-Schwarz
 *    inequality |(ab|cd)| <= sqrt((ab|ab)) sqrt((cd|cd)) (LeanEST
 *    `abs_exactEri_le_sqrt` and `abs_eri_le_of_schwarz` in
 *    `LeanEST/Proofs/EriSchwarz.lean`), each element it drops is below
 *    tau / 4 if Q_ab^2 bounds every diagonal element of (ab|ab). Q_ab^2 is
 *    the largest computed diagonal element, by an engine with tolerance
 *    1e-30, times 1 + 1e-4 for rounding, plus that engine's error.
 *  - Rounding, and the approximate Boys functions (see boys.hpp). As for the
 *    one-electron integrals, the contract does not cover contractions whose
 *    primitives nearly cancel.
 *
 *  Algorithms (EriAlgorithm): McMurchie-Davidson (detail/eri_md.hpp), and
 *  Head-Gordon-Pople and Rys quadrature (detail/eri_hrr.hpp). All share the
 *  pair data and the screening, and are exact in exact arithmetic, so all
 *  meet the contract. `automatic` picks, for each class of quartet (l_a,
 *  l_b, l_c, l_d), the one that is fastest on this machine for this basis,
 *  by timing each on sample quartets when the engine is built.
 */

namespace integrals::vibe_ints {

/// The algorithms for electron repulsion integrals.
enum class EriAlgorithm {
    mcmurchie_davidson, ///< Hermite expansions (detail/eri_md.hpp)
    head_gordon_pople,  ///< Obara-Saika, then HRR (detail/eri_hrr.hpp)
    rys,                ///< Rys quadrature, then HRR (detail/eri_hrr.hpp)
    automatic           ///< The fastest of these, for each class, timed
};

/// Options for the electron repulsion integrals.
struct EriOptions {
    /// Absolute tolerance on every element, in hartree.
    double tau = 1.0e-10;
    /// The algorithm.
    EriAlgorithm algorithm = EriAlgorithm::mcmurchie_davidson;
    /// Whether to drop quartets of shells by the Cauchy-Schwarz bound.
    bool schwarz = true;
};

/** @brief Computes blocks of electron repulsion integrals.
 *
 *  Construction normalizes the shells and prepares every ordered pair of
 *  shells; compute() then evaluates any quartet. All members are const after
 *  construction, so one engine may be used by several threads.
 */
class EriEngine {
public:
    /** @param[in] shells The basis, as raw basis-set data.
     *  @param[in] opts Options, including the tolerance.
     *
     *  @throw std::invalid_argument if a shell is malformed.
     */
    explicit EriEngine(const std::vector<Shell>& shells,
                       const EriOptions& opts = {}) :
      m_shells_(shells), m_boys_(detail::boys_table()) {
        const std::size_t ns = shells.size();
        std::vector<std::vector<double>> c(ns);
        m_offset_.resize(ns + 1, 0);
        std::size_t kmax = 1;
        for(std::size_t i = 0; i < ns; ++i) {
            c[i]             = libint_normalized_coefficients(shells[i]);
            m_offset_[i + 1] = m_offset_[i] + n_cartesian(shells[i].l);
            kmax             = std::max(kmax, shells[i].exponents.size());
        }
        m_tau4_ = 0.25 * opts.tau;
        // Classes absent from the basis keep McMurchie-Davidson.
        m_choice_.fill(opts.algorithm == EriAlgorithm::automatic ?
                         EriAlgorithm::mcmurchie_davidson :
                         opts.algorithm);
        // The largest S and V of any pair of primitives.
        double Sg = 0.0, Vg = 0.0;
        const long nl = static_cast<long>(ns);
#pragma omp parallel for schedule(dynamic) reduction(max : Sg, Vg)
        for(long ia = 0; ia < nl; ++ia)
            for(std::size_t b = 0; b < ns; ++b) {
                const std::size_t a = static_cast<std::size_t>(ia);
                const auto& A       = shells[a];
                const auto& B       = shells[b];
                double R2           = 0.0;
                for(int d = 0; d < 3; ++d)
                    R2 +=
                      (A.center[d] - B.center[d]) * (A.center[d] - B.center[d]);
                for(std::size_t i = 0; i < c[a].size(); ++i)
                    for(std::size_t j = 0; j < c[b].size(); ++j) {
                        auto [S, V] = detail::eri_pair_bounds(
                          A.l + B.l, A.exponents[i], B.exponents[j], R2);
                        const double w = std::abs(c[a][i] * c[b][j]);
                        Sg             = std::max(Sg, S * w);
                        Vg             = std::max(Vg, V * w);
                    }
            }
        using fill_t =
          void (*)(detail::EriPair&, const Shell&, const Shell&,
                   const std::vector<double>&, const std::vector<double>&,
                   const std::function<bool(double, double)>&);
        static constexpr fill_t fills[4][4] = {
          {fill<0, 0>, fill<0, 1>, fill<0, 2>, fill<0, 3>},
          {fill<1, 0>, fill<1, 1>, fill<1, 2>, fill<1, 3>},
          {fill<2, 0>, fill<2, 1>, fill<2, 2>, fill<2, 3>},
          {fill<3, 0>, fill<3, 1>, fill<3, 2>, fill<3, 3>}};
        m_pairs_.resize(ns * ns);
        const double km2 = 1.0 / (double(kmax) * double(kmax));
#pragma omp parallel for schedule(dynamic)
        for(long ia = 0; ia < nl; ++ia)
            for(std::size_t b = 0; b < ns; ++b) {
                const std::size_t a = static_cast<std::size_t>(ia);
                // In any quartet with this pair, the threshold is at least
                // tau / (4 K_a K_b kmax^2), and the other pair's bounds are at
                // most Sg and Vg.
                const double thr =
                  m_tau4_ * km2 / (double(c[a].size()) * double(c[b].size()));
                fills[shells[a].l][shells[b].l](
                  m_pairs_[a * ns + b], shells[a], shells[b], c[a], c[b],
                  [&](double S, double V) {
                      return !(std::min(S * Vg, V * Sg) < thr);
                  });
            }
        // Whether the Gaussian products of a pair are nearer its second
        // center, weighting each pair of primitives by its bound S. On one
        // center nothing cancels, and the higher momentum first leaves the
        // horizontal recurrence less to do.
        m_reverse_.assign(ns * ns, 0);
        for(std::size_t i = 0; i < ns * ns; ++i) {
            const auto& P = m_pairs_[i];
            if(P.AB[0] == 0.0 && P.AB[1] == 0.0 && P.AB[2] == 0.0) {
                m_reverse_[i] = P.la < P.lb;
                continue;
            }
            double toward_b = 0.0;
            for(unsigned k = 0; k < P.size(); ++k)
                toward_b += P.S[k] * (2.0 * P.fb[k] - 1.0);
            m_reverse_[i] = toward_b > 0.0;
        }
        m_schwarz_.assign(ns * ns, std::numeric_limits<double>::infinity());
        if(opts.algorithm == EriAlgorithm::automatic) tune();
        if(opts.schwarz) set_schwarz();
    }

    /// The number of basis functions.
    std::size_t nbf() const { return m_offset_.back(); }

    /// The index of the first basis function of shell @p s.
    std::size_t offset(std::size_t s) const { return m_offset_[s]; }

    /// The algorithm used for quartets of shells with these momenta.
    EriAlgorithm algorithm(unsigned la, unsigned lb, unsigned lc,
                           unsigned ld) const {
        return m_choice_[class_index(la, lb, lc, ld)];
    }

    /** @brief Writes the block (ab|cd) to @p out, row-major: the last index
     *  runs fastest. Every element is written.
     */
    void compute(std::size_t a, std::size_t b, std::size_t c, std::size_t d,
                 double* out) const {
        compute(m_choice_[class_index(m_shells_[a].l, m_shells_[b].l,
                                      m_shells_[c].l, m_shells_[d].l)],
                a, b, c, d, out);
    }

    /** @brief Writes the blocks of quartets @p q[0], ..., @p q[n - 1] to
     *  @p out, one after another, each as compute() writes it.
     *
     *  The results are those of compute(). It is faster for many quartets:
     *  those which use Head-Gordon-Pople are grouped by class and computed
     *  several at a time, in SIMD lanes.
     */
    void compute_batch(const std::array<std::size_t, 4>* q, std::size_t n,
                       double* out) const {
        thread_local std::array<std::vector<detail::HgpQuartet>, 256> bucket;
        thread_local std::vector<detail::HgpQuartet> sorted;
        const std::size_t ns = m_shells_.size();
        for(std::size_t x = 0; x < n; ++x) {
            const auto [a, b, c, d] = q[x];
            const auto& bra         = m_pairs_[a * ns + b];
            const auto& ket         = m_pairs_[c * ns + d];
            const auto alg =
              m_choice_[class_index(bra.la, bra.lb, ket.la, ket.lb)];
            const std::size_t m = std::size_t(bra.nab) * ket.nab;
            if(alg == EriAlgorithm::head_gordon_pople) {
                detail::HgpQuartet h;
                if(prepare(a, b, c, d, out, h, true)) {
                    const auto &B = *h.h.bra, &K = *h.h.ket;
                    bucket[class_index(B.la, B.lb, K.la, K.lb)].push_back(h);
                }
            } else {
                compute(alg, a, b, c, d, out);
            }
            out += m;
        }
        for(std::size_t k = 0; k < 256; ++k) {
            auto& v = bucket[k];
            if(v.empty()) continue;
            const std::size_t L = k / 64 + k / 16 % 4 + k / 4 % 4 + k % 4;
            // Sorted by number of quartets of primitives, up to 8, most
            // first: those with as many share lanes (see hgp_batch).
            auto key = [](const detail::HgpQuartet& h) {
                return std::min<std::size_t>(8, std::size_t(h.h.bra->size()) *
                                                  h.h.ket->size());
            };
            std::array<std::size_t, 9> at{};
            for(const auto& h : v) ++at[key(h)];
            for(std::size_t i = 8, o = 0; i + 1 > 0; --i) {
                const std::size_t c = at[i];
                at[i]               = o;
                o += c;
            }
            sorted.resize(v.size());
            for(const auto& h : v) sorted[at[key(h)]++] = h;
            detail::hgp_batches[L](sorted.data(), sorted.size(), m_boys_);
            v.clear();
        }
    }

    /** @brief Calls f(q, block) for one quartet of shells q = {a, b, c, d}
     *  of each set of eight equal quartets, with its block as compute()
     *  writes it. Quartets left out are zero within the tolerance; a block
     *  may also be all zeros.
     *
     *  This is the fastest way to all the unique blocks. The pairs of
     *  shells are grouped by their momenta and sorted by a bound, so the
     *  quartets kept are found without testing the others, and they come in
     *  long runs of one class, as compute_batch() computes them fastest. With
     *  OpenMP, f is called from several threads at once.
     */
    template<class F>
    void for_each_unique(F&& f) const {
        const std::size_t ns = m_shells_.size();
        // The pairs (a, b) with l_a > l_b, or l_a = l_b and a >= b, which
        // some quartet may keep, by class l_a * 4 + l_b, each sorted by
        // Q = sqrt(Smax Vmax), largest first. The test of a quartet,
        // min(S_ab V_cd, V_ab S_cd) < tau / (4 n_ab n_cd), holds wherever
        // Q_ab Q_cd < tau / (4 n_ab n), n the most primitive pairs of the
        // class of (c, d), since the minimum is at most the geometric mean.
        struct UPair {
            double q, np, S, V, I;
            std::uint32_t a, b;
        };
        std::array<std::vector<UPair>, 16> pc;
        double qmax = 0.0, npmax = 1.0;
        for(std::size_t a = 0; a < ns; ++a)
            for(std::size_t b = 0; b < ns; ++b) {
                const unsigned la = m_shells_[a].l, lb = m_shells_[b].l;
                if(la < lb || (la == lb && a < b)) continue;
                const auto& P = m_pairs_[a * ns + b];
                if(P.size() == 0) continue;
                const double q = std::sqrt(P.Smax * P.Vmax);
                pc[la * 4 + lb].push_back({q, P.nprim, P.Smax, P.Vmax,
                                           m_schwarz_[a * ns + b],
                                           std::uint32_t(a), std::uint32_t(b)});
                qmax  = std::max(qmax, q);
                npmax = std::max(npmax, P.nprim);
            }
        std::array<double, 16> npc{};
        for(std::size_t k = 0; k < 16; ++k) {
            auto& v = pc[k];
            std::erase_if(v, [&](const UPair& x) {
                return x.q * qmax < m_tau4_ / (x.np * npmax);
            });
            std::sort(v.begin(), v.end(),
                      [](const UPair& x, const UPair& y) { return x.q > y.q; });
            for(const auto& x : v) npc[k] = std::max(npc[k], x.np);
        }
        // The kept partners of bra pair x of class kb in class kk: the first
        // n of the sorted list.
        auto partners = [&](std::size_t kb, std::size_t x, std::size_t kk) {
            const auto& vk        = pc[kk];
            const UPair& p        = pc[kb][x];
            const double t        = m_tau4_ / (p.np * npc[kk]);
            const std::size_t end = kb == kk ? x + 1 : vk.size();
            return std::size_t(std::partition_point(vk.begin(),
                                                    vk.begin() + end,
                                                    [&](const UPair& y) {
                                                        return !(p.q * y.q < t);
                                                    }) -
                               vk.begin());
        };
        // Tasks: runs of bra pairs of one class with about `chunk` quartets,
        // all with ket pairs of one class.
        struct Task {
            std::uint32_t kb, kk, x0, x1;
        };
        std::vector<Task> tasks;
        std::array<std::size_t, 16> nblk{};
        for(std::size_t k = 0; k < 16; ++k)
            nblk[k] = n_cartesian(k / 4) * n_cartesian(k % 4);
        for(std::size_t kb = 0; kb < 16; ++kb)
            for(std::size_t kk = 0; kk <= kb; ++kk) {
                if(pc[kb].empty() || pc[kk].empty()) continue;
                const std::size_t chunk = std::clamp<std::size_t>(
                  (1u << 18) / (nblk[kb] * nblk[kk]), 64, 1024);
                std::size_t x0 = 0, n = 0;
                for(std::size_t x = 0; x < pc[kb].size(); ++x) {
                    n += partners(kb, x, kk);
                    if(n >= chunk) {
                        tasks.push_back({std::uint32_t(kb), std::uint32_t(kk),
                                         std::uint32_t(x0),
                                         std::uint32_t(x + 1)});
                        x0 = x + 1;
                        n  = 0;
                    }
                }
                if(n > 0)
                    tasks.push_back({std::uint32_t(kb), std::uint32_t(kk),
                                     std::uint32_t(x0),
                                     std::uint32_t(pc[kb].size())});
            }
        const long nt = static_cast<long>(tasks.size());
#pragma omp parallel
        {
            std::vector<std::array<std::size_t, 4>> qs;
            std::vector<double> out;
#pragma omp for schedule(dynamic)
            for(long t = 0; t < nt; ++t) {
                const Task& T = tasks[t];
                qs.clear();
                for(std::size_t x = T.x0; x < T.x1; ++x) {
                    const UPair& p      = pc[T.kb][x];
                    const std::size_t n = partners(T.kb, x, T.kk);
                    for(std::size_t y = 0; y < n; ++y) {
                        // The tests of prepare(), which drops the rest.
                        const UPair& r = pc[T.kk][y];
                        if(std::min(p.S * r.V, p.V * r.S) <
                             m_tau4_ / (p.np * r.np) ||
                           p.I * r.I < m_tau4_)
                            continue;
                        qs.push_back({p.a, p.b, r.a, r.b});
                    }
                }
                const std::size_t m = nblk[T.kb] * nblk[T.kk];
                if(out.size() < qs.size() * m) out.resize(qs.size() * m);
                compute_batch(qs.data(), qs.size(), out.data());
                for(std::size_t i = 0; i < qs.size(); ++i)
                    f(qs[i], out.data() + i * m);
            }
        }
    }

private:
    static std::size_t class_index(unsigned la, unsigned lb, unsigned lc,
                                   unsigned ld) {
        return ((la * 4 + lb) * 4 + lc) * 4 + ld;
    }

    /* If screening drops the whole quartet, zeroes the block of (ab|cd) at
     * out and returns false. Otherwise sets h to what the recurrence kernels
     * need and returns true. The recurrences expand about the first center
     * of each pair, which should be the one the Gaussian products are near:
     * otherwise the horizontal recurrence cancels large terms. If it is the
     * second, the reversed pair is used and its strides swapped. If orient,
     * bra and ket are swapped too where hgp_swap() says so.
     */
    bool prepare(std::size_t a, std::size_t b, std::size_t c, std::size_t d,
                 double* out, detail::HgpQuartet& h, bool orient) const {
        const std::size_t ns = m_shells_.size();
        const auto& bra      = m_pairs_[a * ns + b];
        const auto& ket      = m_pairs_[c * ns + d];
        h.thr                = m_tau4_ / (bra.nprim * ket.nprim);
        if(bra.size() == 0 || ket.size() == 0 ||
           std::min(bra.Smax * ket.Vmax, bra.Vmax * ket.Smax) < h.thr ||
           m_schwarz_[a * ns + b] * m_schwarz_[c * ns + d] < m_tau4_) {
            std::fill(out, out + std::size_t(bra.nab) * ket.nab, 0.0);
            return false;
        }
        const bool sb = m_reverse_[a * ns + b], sk = m_reverse_[c * ns + d];
        const std::size_t sc  = n_cartesian(ket.lb);
        const std::size_t sbs = ket.nab, sa = n_cartesian(bra.lb) * sbs;
        h.h.bra = sb ? &m_pairs_[b * ns + a] : &bra;
        h.h.ket = sk ? &m_pairs_[d * ns + c] : &ket;
        h.h.out = out;
        h.h.st  = {sb ? sbs : sa, sb ? sa : sbs, sk ? 1 : sc, sk ? sc : 1};
        if(orient && detail::hgp_swap(h.h.bra->la, h.h.bra->lb, h.h.ket->la,
                                      h.h.ket->lb)) {
            std::swap(h.h.bra, h.h.ket);
            h.h.st = {h.h.st.c, h.h.st.d, h.h.st.a, h.h.st.b};
        }
        return true;
    }

    // Q_ab for the Cauchy-Schwarz test of prepare(), from the diagonal of
    // (ab|ab) computed without that test at a tolerance far below any tau.
    // The diagonal elements are within tau_d / 4 of exact; the factor
    // 1 + rel is for rounding.
    void set_schwarz() {
        constexpr double tau_d = 1.0e-30, rel = 1.0e-4;
        EriOptions o;
        o.tau                = tau_d;
        o.algorithm          = EriAlgorithm::head_gordon_pople;
        o.schwarz            = false;
        const std::size_t ns = m_shells_.size();
        const EriEngine diag(m_shells_, o);
        const long n = static_cast<long>(ns);
#pragma omp parallel
        {
            std::vector<double> blk;
#pragma omp for schedule(dynamic)
            for(long ia = 0; ia < n; ++ia) {
                const std::size_t a = static_cast<std::size_t>(ia);
                for(std::size_t b = 0; b <= a; ++b) {
                    const std::size_t m = m_pairs_[a * ns + b].nab;
                    if(m_pairs_[a * ns + b].size() == 0) continue;
                    blk.resize(m * m);
                    diag.compute(a, b, a, b, blk.data());
                    double dmax = 0.0;
                    for(std::size_t i = 0; i < m; ++i)
                        dmax = std::max(dmax, blk[i * m + i]);
                    const double q =
                      std::sqrt(dmax * (1.0 + rel) + 0.25 * tau_d);
                    m_schwarz_[a * ns + b] = q;
                    m_schwarz_[b * ns + a] = q;
                }
            }
        }
    }

    // compute() with the given algorithm, which is not automatic.
    void compute(EriAlgorithm alg, std::size_t a, std::size_t b, std::size_t c,
                 std::size_t d, double* out) const {
        detail::HgpQuartet h;
        if(!prepare(a, b, c, d, out, h, alg == EriAlgorithm::head_gordon_pople))
            return;
        const auto& bra  = *h.h.bra;
        const auto& ket  = *h.h.ket;
        const unsigned L = bra.la + bra.lb + ket.la + ket.lb;
        if(alg == EriAlgorithm::mcmurchie_davidson) {
            const std::size_t ns = m_shells_.size();
            std::fill(out, out + std::size_t(bra.nab) * ket.nab, 0.0);
            detail::md_kernels[L](m_pairs_[a * ns + b], m_pairs_[c * ns + d],
                                  h.thr, m_boys_, out);
            return;
        }
        const auto& kernels =
          alg == EriAlgorithm::rys ? detail::rys_kernels : detail::hgp_kernels;
        kernels[L](bra, ket, h.thr, m_boys_, out, h.h.st);
    }

    // For each class present, times each algorithm on up to four sample
    // quartets and keeps the fastest. The samples pair kept pairs of shells
    // spread over the basis, so they see its contractions and geometry.
    void tune() {
        using clock                    = std::chrono::steady_clock;
        const std::size_t ns           = m_shells_.size();
        constexpr std::size_t n_sample = 4;
        std::array<std::vector<std::pair<std::size_t, std::size_t>>, 16> g;
        for(std::size_t a = 0; a < ns; ++a)
            for(std::size_t b = 0; b < ns; ++b)
                if(m_pairs_[a * ns + b].size() > 0)
                    g[m_shells_[a].l * 4 + m_shells_[b].l].emplace_back(a, b);
        for(auto& v : g)
            if(v.size() > n_sample) {
                std::vector<std::pair<std::size_t, std::size_t>> s;
                for(std::size_t i = 0; i < n_sample; ++i)
                    s.push_back(v[i * (v.size() - 1) / (n_sample - 1)]);
                v = s;
            }
        constexpr EriAlgorithm algs[] = {EriAlgorithm::mcmurchie_davidson,
                                         EriAlgorithm::head_gordon_pople,
                                         EriAlgorithm::rys};
        std::vector<double> blk(10000);
        for(std::size_t gb = 0; gb < 16; ++gb)
            for(std::size_t gk = 0; gk < 16; ++gk) {
                const auto &vb = g[gb], &vk = g[gk];
                if(vb.empty() || vk.empty()) continue;
                const std::size_t nq = std::max(vb.size(), vk.size());
                auto run             = [&](EriAlgorithm alg, std::size_t reps) {
                    const auto t0 = clock::now();
                    for(std::size_t r = 0; r < reps; ++r)
                        for(std::size_t i = 0; i < nq; ++i) {
                            const auto [a, b] = vb[i % vb.size()];
                            const auto [c, d] = vk[i % vk.size()];
                            compute(alg, a, b, c, d, blk.data());
                        }
                    return std::chrono::duration<double>(clock::now() - t0)
                      .count();
                };
                // Enough repetitions for about 10 microseconds of the first.
                const double t1 = run(algs[0], 1);
                const auto reps = std::size_t(std::clamp(1e-5 / t1, 1.0, 1e3));
                double best     = std::numeric_limits<double>::infinity();
                for(const auto alg : algs) {
                    double t = std::numeric_limits<double>::infinity();
                    for(int trial = 0; trial < 2; ++trial)
                        t = std::min(t, run(alg, reps));
                    if(t < best) {
                        best                    = t;
                        m_choice_[gb * 16 + gk] = alg;
                    }
                }
            }
    }

    template<int LA, int LB>
    static void fill(detail::EriPair& P, const Shell& a, const Shell& b,
                     const std::vector<double>& ca,
                     const std::vector<double>& cb,
                     const std::function<bool(double, double)>& keep) {
        detail::eri_pair_fill<LA, LB>(P, a, b, ca, cb, keep);
    }

    std::vector<Shell> m_shells_;
    const double* m_boys_;
    std::vector<std::size_t> m_offset_;
    std::vector<detail::EriPair> m_pairs_; // [a * nshells + b]
    double m_tau4_ = 0.0;
    std::array<EriAlgorithm, 256> m_choice_; // [class_index(la, ...)]
    std::vector<unsigned char> m_reverse_;   // [a * nshells + b]: use (b, a)
    std::vector<double> m_schwarz_;          // [a * nshells + b]: Q_ab
};

/** @brief Computes all electron repulsion integrals.
 *
 *  @param[in] shells The basis, as raw basis-set data.
 *  @param[out] I Storage for the nbf^4 integrals, row-major: (ij|kl) is
 *              I[((i nbf + j) nbf + k) nbf + l]. Every element is written.
 *  @param[in] opts Options, including the tolerance.
 *
 *  Each of the eight equal integrals is computed once and copied.
 *
 *  @throw std::invalid_argument if a shell is malformed.
 */
inline void eri_tensor(const std::vector<Shell>& shells, double* I,
                       const EriOptions& opts = {}) {
    const EriEngine E(shells, opts);
    const std::size_t ns = shells.size(), n = E.nbf();
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    for(std::size_t a = 0; a < ns; ++a)
        for(std::size_t b = 0; b <= a; ++b) pairs.emplace_back(a, b);
    const long np = static_cast<long>(pairs.size());
#pragma omp parallel
    {
        std::vector<double> blk(10000);
#pragma omp for schedule(dynamic)
        for(long x = 0; x < np; ++x)
            for(long y = 0; y <= x; ++y) {
                const auto [a, b] = pairs[x];
                const auto [c, d] = pairs[y];
                E.compute(a, b, c, d, blk.data());
                const std::size_t na = n_cartesian(shells[a].l),
                                  nb = n_cartesian(shells[b].l),
                                  nc = n_cartesian(shells[c].l),
                                  nd = n_cartesian(shells[d].l);
                std::size_t e        = 0;
                for(std::size_t i = E.offset(a); i < E.offset(a) + na; ++i)
                    for(std::size_t j = E.offset(b); j < E.offset(b) + nb; ++j)
                        for(std::size_t k = E.offset(c); k < E.offset(c) + nc;
                            ++k)
                            for(std::size_t l = E.offset(d);
                                l < E.offset(d) + nd; ++l) {
                                const double v = blk[e++];
                                auto at = [&](std::size_t p, std::size_t q,
                                              std::size_t r,
                                              std::size_t s) -> double& {
                                    return I[((p * n + q) * n + r) * n + s];
                                };
                                at(i, j, k, l) = v;
                                at(j, i, k, l) = v;
                                at(i, j, l, k) = v;
                                at(j, i, l, k) = v;
                                at(k, l, i, j) = v;
                                at(l, k, i, j) = v;
                                at(k, l, j, i) = v;
                                at(l, k, j, i) = v;
                            }
            }
    }
}

} // namespace integrals::vibe_ints
