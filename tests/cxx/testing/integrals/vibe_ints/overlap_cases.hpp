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
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <integrals/vibe_ints/overlap.hpp>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

/** @file overlap_cases.hpp
 *
 *  Inputs which stress the overlap code, and the error each may have.
 *
 *  The same inputs are used twice: the unit tests compare vibe_ints with
 *  libint, and `export_overlap_cases` writes vibe_ints' results for LeanEST's
 *  proven checker. Neither changes the inputs, which do not depend on the
 *  platform.
 */

namespace integrals::vibe_ints::testing {

/// The shells of one overlap matrix.
using System = std::vector<Shell>;

/// Shells which share a center. The centers stored in them are ignored.
using Fragment = std::vector<Shell>;

/// Names understood by overlap_cases().
inline const std::vector<std::string> case_names = {
  "l_pairs",        "cutoffs",    "contracted_cutoffs", "contractions",
  "exponent_range", "random",     "cancel_1e-1",        "cancel_1e-2",
  "cancel_3e-3",    "cancel_1e-4"};

/// Portable random numbers (the standard distributions are not).
class Random {
public:
    explicit Random(std::uint64_t seed) : m_rng_(seed) {}

    /// Uniform in [a, b).
    double uniform(double a, double b) {
        return a + (b - a) * static_cast<double>(m_rng_() >> 11) * 0x1p-53;
    }

    /// Log-uniform in [a, b).
    double log_uniform(double a, double b) {
        return std::exp(uniform(std::log(a), std::log(b)));
    }

    /// Uniform in {0, ..., n - 1}.
    unsigned below(unsigned n) { return static_cast<unsigned>(m_rng_() % n); }

private:
    std::mt19937_64 m_rng_;
};

/// @p A at the origin, and @p B at distance @p R along the unit vector @p u.
inline System place(const Fragment& A, const Fragment& B,
                    const std::array<double, 3>& u, double R) {
    System s;
    for(auto a : A) {
        a.center = {0.0, 0.0, 0.0};
        s.push_back(a);
    }
    for(auto b : B) {
        b.center = {R * u[0], R * u[1], R * u[2]};
        s.push_back(b);
    }
    return s;
}

/** The distances at which the planned path starts to drop a primitive pair of
 *  @p A and @p B, for the integral @p Op of <A|Op|B>.
 */
template<typename Op = detail::OverlapOp>
std::vector<double> planned_cutoffs(const Fragment& A, const Fragment& B,
                                    double tau, const Op& op = {}) {
    const auto P =
      detail::prepare<Op>(place(A, B, {1.0, 0.0, 0.0}, 1.0), tau / 2, 0.0, op);
    const auto nt = P.types.size();
    std::vector<double> out;
    for(std::size_t i = 0; i < P.centers[0].n_groups; ++i)
        for(std::size_t j = 0; j < P.centers[1].n_groups; ++j) {
            const auto ta = P.groups[P.centers[0].first_group + i].type;
            const auto tb = P.groups[P.centers[1].first_group + j].type;
            const auto& T = P.tpairs[ta * nt + tb];
            for(unsigned q = 0; q < T.npp; ++q)
                out.push_back(std::sqrt(T.r2c[q]));
        }
    return out;
}

/** The distances at which a path without setup starts to drop a primitive
 *  pair of @p A and @p B, i.e., the largest root of (screening bound) =
 *  threshold, found by bisection.
 *
 *  @p bound is called with l_a, l_b, both exponents, and the distance, and
 *  returns the screening bound without the coefficients. It must decrease
 *  beyond sqrt((l_a + l_b + @p extra) / (2 mu)).
 */
template<typename Bound>
std::vector<double> direct_cutoffs(const Fragment& A, const Fragment& B,
                                   double tau, unsigned extra, Bound&& bound) {
    std::vector<double> out;
    for(const auto& a : A)
        for(const auto& b : B) {
            const auto ca    = libint_normalized_coefficients(a);
            const auto cb    = libint_normalized_coefficients(b);
            const unsigned n = a.l + b.l + extra;
            const double thr = tau / 4.0 / static_cast<double>(ca.size()) /
                               static_cast<double>(cb.size());
            for(std::size_t k = 0; k < ca.size(); ++k)
                for(std::size_t l = 0; l < cb.size(); ++l) {
                    const double x = a.exponents[k], y = b.exponents[l];
                    auto dropped = [&](double R) {
                        return std::abs(ca[k] * cb[l]) *
                                 bound(a.l, b.l, x, y, R) <=
                               thr;
                    };
                    double lo = std::sqrt(n * (x + y) / (2.0 * x * y));
                    if(dropped(lo)) continue;
                    double hi = lo + 1.0;
                    while(!dropped(hi)) hi *= 2.0;
                    for(int i = 0; i < 100; ++i) {
                        const double m         = 0.5 * (lo + hi);
                        (dropped(m) ? hi : lo) = m;
                    }
                    out.push_back(hi);
                }
        }
    return out;
}

/// The screening bound on an overlap of total angular momentum @p n.
inline double overlap_bound(unsigned n, double x, double y, double R) {
    const double p = x + y;
    const double g = 2.0 * std::tgamma((n + 3) / 2.0) / std::sqrt(M_PI);
    return std::pow(M_PI / p, 1.5) * g * std::pow(R + 1.0 / std::sqrt(p), n) *
           std::exp(-x * y / p * R * R);
}

/// The distances at which the overlap's direct path drops a primitive pair.
inline std::vector<double> direct_cutoffs(const Fragment& A, const Fragment& B,
                                          double tau) {
    return direct_cutoffs(
      A, B, tau, 0, [](unsigned la, unsigned lb, double x, double y, double R) {
          return overlap_bound(la + lb, x, y, R);
      });
}

/// The distances at which either path of the overlap drops a primitive pair.
inline std::vector<double> overlap_cutoffs(const Fragment& A, const Fragment& B,
                                           double tau) {
    auto out     = planned_cutoffs(A, B, tau);
    const auto d = direct_cutoffs(A, B, tau);
    out.insert(out.end(), d.begin(), d.end());
    return out;
}

/// Adds systems just inside and just outside each of @p distances.
inline void add_around(std::vector<System>& out, const Fragment& A,
                       const Fragment& B, const std::array<double, 3>& u,
                       const std::vector<double>& distances) {
    for(double R : distances)
        for(double f : {1.0 - 1e-6, 1.0 + 1e-6})
            out.push_back(place(A, B, u, R * f));
}

/** How much normalizing @p s magnifies rounding errors: the sum of the
 *  magnitudes of the terms of its self-overlap, over the self-overlap. It is
 *  1 if no terms cancel.
 */
inline double condition(const Shell& s) {
    const auto c = libint_normalized_coefficients(s);
    double sum = 0.0, mag = 0.0;
    for(std::size_t p = 0; p < c.size(); ++p)
        for(std::size_t q = 0; q < c.size(); ++q) {
            const double t =
              c[p] * c[q] *
              std::pow(s.exponents[p] + s.exponents[q], -(s.l + 1.5));
            sum += t;
            mag += std::abs(t);
        }
    return mag / sum;
}

/** The error an element of @p systems may have at tolerance @p tau.
 *
 *  Screening may cost tau / 4: LeanEST proves this, although the accuracy
 *  contract promises only tau / 2. Mixed precision may cost another tau / 4.
 *  Rounding in double precision is not proven. It is allowed 16 epsilon times
 *  the condition number of the worst shell, which was chosen after measuring
 *  at most 6 epsilon times that number.
 */
inline double error_bound(const std::vector<System>& systems, double tau,
                          bool mixed) {
    double k = 1.0;
    for(const auto& sys : systems)
        for(const auto& s : sys) k = std::max(k, condition(s));
    return (mixed ? 0.5 : 0.25) * tau + 16.0 * 0x1p-52 * k;
}

/// Two directions: one along which x^L functions overlap most, and one with
/// no zero components.
inline constexpr std::array<std::array<double, 3>, 2> directions = {
  {{1.0, 0.0, 0.0}, {1.0 / 3.0, -2.0 / 3.0, 2.0 / 3.0}}};

/// Every ordered pair (l_a, l_b), segmented, at ordinary distances.
inline std::vector<System> l_pair_cases() {
    std::vector<System> out;
    for(unsigned la = 0; la <= max_l; ++la)
        for(unsigned lb = 0; lb <= max_l; ++lb) {
            const Fragment p1{{{}, la, {0.8}, {1.0}}};
            const Fragment q1{{{}, lb, {0.3}, {1.0}}};
            const Fragment p3{{{}, la, {5.0, 1.1, 0.25}, {0.2, 0.5, 0.4}}};
            const Fragment q2{{{}, lb, {2.4, 0.4}, {-0.1, 1.0}}};
            for(const auto& u : directions)
                for(double R : {0.0, 1e-7, 0.9, 3.7}) {
                    out.push_back(place(p1, q1, u, R));
                    out.push_back(place(p3, q2, u, R));
                }
        }
    return out;
}

/** Pairs of primitives on either side of the distances @p cutoffs, which is
 *  called with the two fragments.
 */
template<typename Cutoffs>
std::vector<System> cutoff_cases(Cutoffs&& cutoffs) {
    std::vector<System> out;
    for(unsigned la = 0; la <= max_l; ++la)
        for(unsigned lb = 0; lb <= max_l; ++lb)
            for(auto [x, y] : {std::array{0.3, 0.5}, std::array{1e-2, 1e-2},
                               std::array{1e5, 1e-2}, std::array{20.0, 0.05},
                               std::array{1e5, 1e5}}) {
                const Fragment A{{{}, la, {x}, {1.0}}}, B{{{}, lb, {y}, {1.0}}};
                for(const auto& u : directions)
                    add_around(out, A, B, u, cutoffs(A, B));
            }
    return out;
}

/// Contracted shells on either side of every primitive pair's cutoff.
template<typename Cutoffs>
std::vector<System> contracted_cutoff_cases(Cutoffs&& cutoffs) {
    std::vector<System> out;
    for(unsigned la = 0; la <= max_l; ++la)
        for(unsigned lb = 0; lb <= max_l; ++lb) {
            const Fragment A{{{}, la, {9.0, 0.4}, {0.6, 0.5}}};
            const Fragment B{{{}, lb, {1.5, 0.12}, {0.3, 0.8}}};
            add_around(out, A, B, directions[0], cutoffs(A, B));
        }
    return out;
}

/** General contractions: m shells with the same exponents, for several m, so
 *  that every remainder of the register blocks occurs. Some coefficients are
 *  zero, some shells are repeated, and one more shell on each center makes
 *  the center's cutoff differ from the group's. @p cutoffs returns the
 *  distances at which the planned path drops a primitive pair of two
 *  fragments.
 */
template<typename PlannedCutoffs>
std::vector<System> contraction_cases(PlannedCutoffs&& cutoffs) {
    Random r(20261221);
    auto fragment = [&](unsigned l, unsigned m, double scale) {
        Fragment f;
        for(unsigned i = 0; i < m; ++i) {
            Shell s{{}, l, {6.0, 0.9, 0.12}, {}};
            for(auto& e : s.exponents) e *= scale;
            for(std::size_t k = 0; k < s.exponents.size(); ++k)
                s.coefficients.push_back(r.below(4) ? r.uniform(0.05, 1.0) :
                                                      0.0);
            s.coefficients[i % 3] = 0.7;
            f.push_back(m > 2 && i == m - 1 ? f[0] : s);
        }
        f.push_back({{}, (l + 1) % 4, {0.2 * scale}, {1.0}});
        return f;
    };
    std::vector<System> out;
    for(unsigned la = 0; la <= max_l; ++la)
        for(unsigned lb = 0; lb <= max_l; ++lb)
            for(auto [ma, mb] :
                {std::array{1u, 2u}, std::array{3u, 1u}, std::array{5u, 1u}}) {
                const auto A = fragment(la, ma, 1.0);
                const auto B = fragment(lb, mb, 1.3);
                const auto c = cutoffs(A, B);
                out.push_back(place(A, B, directions[1], ma > 1 ? 2.2 : 0.0));
                add_around(out, A, B, directions[0],
                           {*std::max_element(c.begin(), c.end())});
            }
    return out;
}

/** Exponents at both ends of the domain, [1e-2, 1e5], alone and within one
 *  contraction, on centers from 1e-3 to 173 bohr apart.
 */
inline std::vector<System> exponent_range_cases() {
    std::vector<System> out;
    const std::vector<std::vector<double>> exps = {
      {1e-2}, {1.0}, {1e5}, {1e5, 30.0, 1e-2}};
    for(const auto& ea : exps)
        for(const auto& eb : exps) {
            System s;
            for(unsigned l = 0; l <= max_l; ++l) {
                const std::vector<double> ca(ea.size(), 1.0);
                const std::vector<double> cb(eb.size(), 1.0);
                s.push_back({{50.0, 50.0, 50.0}, l, ea, ca});
                s.push_back({{50.0, 50.0, 50.001}, l, eb, cb});
                s.push_back({{47.5, 50.0, 46.0}, l, eb, cb});
                s.push_back({{-50.0, -50.0, -50.0}, l, eb, cb});
            }
            out.push_back(s);
        }
    return out;
}

/// Random contracted shells, several to a center, on random centers.
inline std::vector<System> random_cases() {
    Random r(20261222);
    std::vector<System> out;
    for(int i = 0; i < 8; ++i) {
        System s;
        for(int c = 0; c < 5; ++c) {
            const std::array<double, 3> xyz{
              r.uniform(-6.0, 6.0), r.uniform(-6.0, 6.0), r.uniform(-6.0, 6.0)};
            for(int k = 0; k < 3; ++k) {
                Shell sh{xyz, r.below(4), {}, {}};
                for(unsigned p = r.below(5) + 1; p > 0; --p) {
                    sh.exponents.push_back(r.log_uniform(1e-2, 1e5));
                    sh.coefficients.push_back(r.uniform(-1.0, 1.0));
                }
                s.push_back(sh);
            }
        }
        out.push_back(s);
    }
    return out;
}

/** Contractions of two primitives which nearly cancel: exponents 1 and
 *  1 + @p delta, coefficients 1 and -1. The condition number is about
 *  1 / delta^2.
 */
inline std::vector<System> cancel_cases(double delta) {
    std::vector<System> out;
    for(unsigned la = 0; la <= max_l; ++la)
        for(unsigned lb = 0; lb <= max_l; ++lb) {
            const Fragment A{{{}, la, {1.0, 1.0 + delta}, {1.0, -1.0}}};
            const Fragment B{{{}, lb, {0.7}, {1.0}}};
            for(double R : {0.0, 1.3}) {
                out.push_back(place(A, B, directions[1], R));
                auto C = A;
                C[0].l = lb;
                out.push_back(place(A, C, directions[1], R));
            }
        }
    return out;
}

/** The systems called @p name (see case_names). Some depend on the tolerance
 *  @p tau, because they are built around the cutoffs.
 *
 *  @throw std::invalid_argument if there are no such systems.
 */
inline std::vector<System> overlap_cases(const std::string& name, double tau) {
    if(name == "l_pairs") return l_pair_cases();
    auto cutoffs = [tau](const Fragment& A, const Fragment& B) {
        return overlap_cutoffs(A, B, tau);
    };
    if(name == "cutoffs") return cutoff_cases(cutoffs);
    if(name == "contracted_cutoffs") return contracted_cutoff_cases(cutoffs);
    if(name == "contractions")
        return contraction_cases([tau](const Fragment& A, const Fragment& B) {
            return planned_cutoffs(A, B, tau);
        });
    if(name == "exponent_range") return exponent_range_cases();
    if(name == "random") return random_cases();
    if(name.rfind("cancel_", 0) == 0)
        return cancel_cases(std::stod(name.substr(7)));
    throw std::invalid_argument("no overlap cases named " + name);
}

} // namespace integrals::vibe_ints::testing
