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
#include "overlap_cases.hpp"
#include <algorithm>
#include <array>
#include <integrals/vibe_ints/eri.hpp>
#include <random>

/** @file eri_cases.hpp
 *
 *  Inputs which stress the electron repulsion integrals, the quartets of
 *  shells LeanEST's checker samples from them, and the error each may have.
 */

namespace integrals::vibe_ints::testing {

/// The shell indices of a block (ab|cd).
using Quartet = std::array<std::size_t, 4>;

/** Names understood by eri_cases(). Every n-th system of a name is also
 *  called `<name>:<i>/<n>`, starting from the i-th, because the checker is
 *  slow.
 */
inline const std::vector<std::string> eri_case_names = {
  "water",  "l_mix",       "exponent_range", "domain",
  "tight",  "far",         "cutoffs",        "contracted_cutoffs",
  "gencon", "cancel_1e-2", "boys_range"};

/// The screening bound V for a unit charge (see nuclear_cases.hpp).
inline double eri_v_bound(unsigned n, double x, double y, double R) {
    const double p = x + y;
    const double s = (1.0 + std::sqrt(n / (2.0 * M_E))) / std::sqrt(p);
    const double g = 2.0 * std::tgamma((n + 3) / 2.0) / std::sqrt(M_PI);
    return 2.0 * M_PI / p * g * std::pow(R + s, n) *
           std::exp(-x * y / p * R * R);
}

/** The distances at which a primitive pair of @p A and @p B is dropped, for
 *  each primitive pair with one shell of each, in the system of the two
 *  fragments.
 *
 *  This repeats the test of the constructor of EriEngine, with the bounds
 *  written out again.
 */
inline std::vector<double> eri_cutoffs(const Fragment& A, const Fragment& B,
                                       double tau) {
    std::size_t kmax = 1;
    for(const auto* F : {&A, &B})
        for(const auto& s : *F) kmax = std::max(kmax, s.exponents.size());
    // The largest S and V, which come from pairs on one center: the pairs of
    // A and B are much smaller at the cutoffs.
    double Sg = 0.0, Vg = 0.0;
    for(const auto* F : {&A, &B})
        for(const auto& a : *F) {
            const auto ca = libint_normalized_coefficients(a);
            for(const auto& b : *F) {
                const auto cb = libint_normalized_coefficients(b);
                for(std::size_t i = 0; i < ca.size(); ++i)
                    for(std::size_t j = 0; j < cb.size(); ++j) {
                        const double w = std::abs(ca[i] * cb[j]);
                        const auto n   = a.l + b.l;
                        const double x = a.exponents[i], y = b.exponents[j];
                        Sg = std::max(Sg, w * overlap_bound(n, x, y, 0.0));
                        Vg = std::max(Vg, w * eri_v_bound(n, x, y, 0.0));
                    }
            }
        }
    std::vector<double> out;
    for(const auto& a : A)
        for(const auto& b : B) {
            const auto ca = libint_normalized_coefficients(a);
            const auto cb = libint_normalized_coefficients(b);
            const double t =
              0.25 * tau / double(kmax * kmax) / double(ca.size() * cb.size());
            for(std::size_t i = 0; i < ca.size(); ++i)
                for(std::size_t j = 0; j < cb.size(); ++j) {
                    const double w = std::abs(ca[i] * cb[j]);
                    const auto n   = a.l + b.l;
                    const double x = a.exponents[i], y = b.exponents[j];
                    auto bound = [&](double R) {
                        return std::min(w * overlap_bound(n, x, y, R) * Vg,
                                        w * eri_v_bound(n, x, y, R) * Sg);
                    };
                    // The last distance on a grid at which the pair is kept,
                    // then bisection.
                    double lo = -1.0;
                    for(double R = 0.0; R < 200.0; R += 0.01)
                        if(!(bound(R) < t)) lo = R;
                    if(lo < 0.0) continue;
                    double hi = lo + 0.01;
                    for(int k = 0; k < 60; ++k) {
                        const double mid           = 0.5 * (lo + hi);
                        (bound(mid) < t ? hi : lo) = mid;
                    }
                    out.push_back(hi);
                }
        }
    return out;
}

/// A shell with its center.
inline Shell eri_shell(unsigned l, std::array<double, 3> center,
                       std::vector<double> exponents,
                       std::vector<double> coefficients) {
    return {center, l, std::move(exponents), std::move(coefficients)};
}

/** The systems called @p name (see eri_case_names). Those around the
 *  cutoffs depend on @p tau.
 *
 *  @throw std::invalid_argument if there are no such systems.
 */
inline std::vector<System> eri_cases(const std::string& name, double tau) {
    if(const auto colon = name.find(':'); colon != std::string::npos) {
        const auto all = eri_cases(name.substr(0, colon), tau);
        const auto i   = std::stoul(name.substr(colon + 1));
        const auto n   = std::stoul(name.substr(name.find('/') + 1));
        std::vector<System> part;
        for(auto k = i; k < all.size(); k += n) part.push_back(all[k]);
        return part;
    }
    const auto& S = eri_shell;
    if(name == "water") // STO-3G
        return {
          {S(0, {0, 0, 0.2217}, {130.70932, 23.808861, 6.4436083},
             {0.15432897, 0.53532814, 0.44463454}),
           S(0, {0, 0, 0.2217}, {5.0331513, 1.1695961, 0.380389},
             {-0.09996723, 0.39951283, 0.70011547}),
           S(1, {0, 0, 0.2217}, {5.0331513, 1.1695961, 0.380389},
             {0.15591627, 0.60768372, 0.39195739}),
           S(0, {0, 1.4309, -0.8867}, {3.42525091, 0.62391373, 0.1688554},
             {0.15432897, 0.53532814, 0.44463454}),
           S(0, {0, -1.4309, -0.8867}, {3.42525091, 0.62391373, 0.1688554},
             {0.15432897, 0.53532814, 0.44463454})}};
    if(name == "l_mix") // s to f on four centers, and a contracted d
        return {{S(0, {0, 0, 0}, {1.3}, {1.0}),
                 S(1, {0.3, -1.1, 1.7}, {0.7}, {1.0}),
                 S(2, {-1.2, 0.4, -0.5}, {2.1}, {1.0}),
                 S(3, {2.0, 1.0, -1.0}, {0.45}, {1.0}),
                 S(2, {0.5, 0.5, 0.5}, {4.0, 1.0, 0.25}, {0.3, 0.5, 0.4})}};
    if(name == "exponent_range")
        return {{S(0, {0, 0, 0}, {1.0e5, 1.0e3}, {0.4, 0.7}),
                 S(1, {0, 0, 0.9}, {30.0}, {1.0}),
                 S(0, {0.1, 0.8, -0.3}, {0.02}, {1.0}),
                 S(2, {1.5, -0.4, 0.2}, {0.08, 3.0}, {0.6, 0.5})}};
    if(name == "domain") // near the edge of the box
        return {
          {S(0, {40.0, -45.0, 30.0}, {1.0e5, 1.5e4, 2.0e3}, {0.3, 0.5, 0.4}),
           S(1, {40.3, -45.2, 30.1}, {8.0e4}, {1.0}),
           S(2, {39.8, -44.9, 29.9}, {2.5e3, 40.0}, {0.7, 0.4}),
           S(3, {41.0, -44.0, 31.0}, {0.01}, {1.0}),
           S(3, {40.1, -45.0, 30.2}, {1.0e5}, {1.0}),
           S(1, {-48.0, 49.0, -47.0}, {0.05, 1.0e4}, {1.0, 0.2})}};
    if(name == "tight") // nearly one center: every element is large
        return {{S(0, {40.0, -45.0, 30.0}, {1.0e5}, {1.0}),
                 S(1, {40.0, -45.0, 30.0}, {8.0e4, 1.0e4}, {0.6, 0.5}),
                 S(2, {40.001, -45.0, 30.0}, {2.5e3}, {1.0}),
                 S(3, {40.0, -45.002, 30.001}, {1.0e4}, {1.0})}};
    if(name == "far") // two pairs 16 bohr apart
        return {{S(0, {0, 0, 0}, {1.0}, {1.0}), S(1, {0, 0, 1.0}, {0.8}, {1.0}),
                 S(0, {12, -9, 6}, {1.2}, {1.0}),
                 S(1, {12.5, -9, 6.3}, {0.6}, {1.0})}};
    if(name == "gencon") // like cc-pVDZ's oxygen; the 2s changes sign
        return {{S(0, {0, 0, 0.2217},
                   {11720.0, 1759.0, 400.8, 113.7, 37.03, 13.27, 5.025, 1.013,
                    0.3023},
                   {-0.00016, -0.001263, -0.006267, -0.025716, -0.085092,
                    -0.18533, -0.37218, 0.4436, 0.80998}),
                 S(1, {0, 0, 0.2217}, {17.7, 3.854, 1.046, 0.2753},
                   {0.043018, 0.228913, 0.508728, 0.460531}),
                 S(0, {0, 1.4309, -0.8867}, {13.01, 1.962, 0.4446, 0.122},
                   {0.019685, 0.137977, 0.478148, 0.50124}),
                 S(2, {0, -1.4309, -0.8867}, {1.185}, {1.0})}};
    if(name == "cancel_1e-2") // each contraction cancels to about 1%
        return {{S(0, {0, 0, 0}, {1.0, 1.01}, {1.0, -0.99}),
                 S(1, {0.2, -0.3, 0.4}, {0.8, 0.808}, {1.0, -0.99}),
                 S(2, {-0.5, 0.1, 0.3}, {1.5, 1.515}, {1.0, -0.99}),
                 S(3, {0.4, 0.6, -0.2}, {0.9, 0.909}, {1.0, -0.99})}};
    if(name == "boys_range") {
        // f shells with exponent 1: a pair on one center has p = 2, so two
        // such pairs R apart have T = R^2, here from 21 to 69, where the
        // Boys function of order 12 needs its large-T formula with care.
        System out;
        for(double x : {0.0, 4.6, 5.5, 6.5, 7.5, 8.3})
            out.push_back(S(3, {x, 0.1 * x, -0.05 * x}, {1.0}, {1.0}));
        return {out};
    }
    auto cutoffs = [tau](const Fragment& A, const Fragment& B) {
        return eri_cutoffs(A, B, tau);
    };
    // Along the direction with no zero components only, because the checker
    // is slow. A has an s shell as well, the ket of eri_check_quartets().
    const Shell ket_s{{}, 0, {1.0}, {1.0}};
    if(name == "cutoffs") {
        std::vector<System> out;
        for(unsigned la = 0; la <= max_l; ++la)
            for(unsigned lb = 0; lb <= max_l; ++lb)
                for(auto [x, y] :
                    {std::array{0.3, 0.5}, std::array{1e-2, 1e-2},
                     std::array{1e5, 1e-2}, std::array{20.0, 0.05},
                     std::array{1e5, 1e5}}) {
                    const Fragment A{{{}, la, {x}, {1.0}}, ket_s};
                    const Fragment B{{{}, lb, {y}, {1.0}}};
                    add_around(out, A, B, directions[1], cutoffs(A, B));
                }
        return out;
    }
    if(name == "contracted_cutoffs") {
        std::vector<System> out;
        for(unsigned la = 0; la <= max_l; ++la)
            for(unsigned lb = 0; lb <= max_l; ++lb) {
                const Fragment A{{{}, la, {9.0, 0.4}, {0.6, 0.5}}, ket_s};
                const Fragment B{{{}, lb, {1.5, 0.12}, {0.3, 0.8}}};
                add_around(out, A, B, directions[1], cutoffs(A, B));
            }
        return out;
    }
    throw std::invalid_argument("no ERI cases called " + name);
}

/** The quartets of @p shells, a system called @p name, which LeanEST's
 *  checker gets: for the systems around the cutoffs, those with a pair which
 *  straddles a cutoff in the bra and the s shell of A twice in the ket, and
 *  otherwise at most @p max quartets, chosen at random but always the same.
 */
inline std::vector<Quartet> eri_check_quartets(const std::string& name,
                                               const System& shells,
                                               std::size_t max) {
    if(name.find("cutoffs") != std::string::npos)
        return {{0, 2, 1, 1}, {1, 2, 1, 1}};
    if(name == "boys_range") // the pairs on one center
        return {{0, 0, 1, 1}, {0, 0, 2, 2}, {0, 0, 5, 5}, {2, 2, 4, 4}};
    const std::size_t n = shells.size();
    std::vector<Quartet> all;
    for(std::size_t a = 0; a < n; ++a)
        for(std::size_t b = 0; b < n; ++b)
            for(std::size_t c = 0; c < n; ++c)
                for(std::size_t d = 0; d < n; ++d) all.push_back({a, b, c, d});
    std::shuffle(all.begin(), all.end(), std::mt19937(7));
    if(all.size() > max) all.resize(max);
    return all;
}

/** The error an electron repulsion integral of @p systems may have at
 *  tolerance @p tau.
 *
 *  Screening may cost tau / 4. Rounding is not proven. It is allowed 16
 *  epsilon times the size of the largest terms, which is the square root of
 *  the largest exponent, times the square of the condition number of the
 *  worst shell: normalizing a shell magnifies the rounding errors of the
 *  function by about the square root of the condition number, and there are
 *  four shells.
 */
inline double eri_error_bound(const std::vector<System>& systems, double tau) {
    double k = 1.0, a = 1.0;
    for(const auto& sys : systems)
        for(const auto& s : sys) {
            k = std::max(k, condition(s));
            for(double e : s.exponents) a = std::max(a, e);
        }
    return 0.25 * tau + 16.0 * 0x1p-52 * std::sqrt(a) * k * k;
}

/// The number of basis functions of @p s.
inline std::size_t n_functions(const Shell& s) { return n_cartesian(s.l); }

/// The size of the block (ab|cd) of @p shells.
inline std::size_t block_size(const System& shells, const Quartet& q) {
    return n_functions(shells[q[0]]) * n_functions(shells[q[1]]) *
           n_functions(shells[q[2]]) * n_functions(shells[q[3]]);
}

} // namespace integrals::vibe_ints::testing
