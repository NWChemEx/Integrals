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

#include "../../../performance/integrals/vibe_ints/libint_baseline.hpp"
#include "../../../testing/integrals/vibe_ints/eri_cases.hpp"
#include "../../../testing/integrals/vibe_ints/matrices.hpp"
#include "../../../testing/integrals/vibe_ints/molecules.hpp"
#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <integrals/vibe_ints/eri.hpp>
#include <map>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <vector>

using namespace integrals::vibe_ints;
using namespace integrals::vibe_ints::testing;

namespace {

const std::string basis_dir = VIBE_BASIS_DIR;

/// Every algorithm, and its name.
constexpr std::array<EriAlgorithm, 4> algorithms{
  EriAlgorithm::mcmurchie_davidson, EriAlgorithm::head_gordon_pople,
  EriAlgorithm::rys, EriAlgorithm::automatic};
constexpr std::array<const char*, 4> algorithm_names{
  "McMurchie-Davidson", "Head-Gordon-Pople", "Rys", "automatic"};

/// For each algorithm, the largest difference between vibe_ints and libint
/// over all quartets.
std::array<double, 4> max_diff_libint(const System& shells, double tau) {
    std::vector<EriEngine> E;
    for(auto alg : algorithms) E.emplace_back(shells, EriOptions{tau, alg});
    const LibintEri L(shells);
    const std::size_t n = shells.size();
    std::vector<double> x(10000), y(10000);
    std::array<double, 4> diff{};
    for(std::size_t a = 0; a < n; ++a)
        for(std::size_t b = 0; b < n; ++b)
            for(std::size_t c = 0; c < n; ++c)
                for(std::size_t d = 0; d < n; ++d) {
                    L.compute(a, b, c, d, y.data());
                    const auto m = block_size(shells, {a, b, c, d});
                    for(std::size_t k = 0; k < E.size(); ++k) {
                        E[k].compute(a, b, c, d, x.data());
                        for(std::size_t i = 0; i < m; ++i)
                            diff[k] = std::max(diff[k], std::abs(x[i] - y[i]));
                    }
                }
    return diff;
}

/// The rounding error libint may make because it computes P - Q from
/// absolute coordinates (see test_overlap.cpp).
double libint_error_bound(const std::vector<System>& systems) {
    double x = 0.0, a = 0.0;
    for(const auto& sys : systems)
        for(const auto& s : sys) {
            for(double c : s.center) x = std::max(x, std::abs(c));
            for(double e : s.exponents) a = std::max(a, e);
        }
    return eri_error_bound(systems, 0.0) * (1.0 + 4.0 * x * std::sqrt(a));
}

} // namespace

TEST_CASE("vibe_ints eri: known values") {
    // s primitives with exponent a: g_a^2 is a normalized Gaussian density
    // with exponent 2a. Two of them repel by erf(sqrt(a) R) / R, and by
    // 2 sqrt(a / pi) on one center.
    const double a = 0.8, R = 1.3;
    const System one{{{0.1, 0.2, 0.3}, 0, {a}, {1.0}}};
    const System two{{{0.1, 0.2, 0.3}, 0, {a}, {1.0}},
                     {{0.6, -1.0, 0.3}, 0, {a}, {1.0}}};
    for(std::size_t k = 0; k < algorithms.size(); ++k) {
        INFO(algorithm_names[k]);
        double v = 0.0;
        EriEngine(one, {1e-14, algorithms[k]}).compute(0, 0, 0, 0, &v);
        CHECK(std::abs(v - 2.0 * std::sqrt(a / M_PI)) < 1e-14);
        EriEngine(two, {1e-14, algorithms[k]}).compute(0, 0, 1, 1, &v);
        CHECK(std::abs(v - std::erf(std::sqrt(a) * R) / R) < 1e-14);
    }
}

TEST_CASE("vibe_ints eri: molecules") {
    const auto atoms = water_cluster(1);
    for(const char* b : {"6-31g**", "cc-pvdz"}) {
        const auto shells =
          make_shells(atoms, read_g94(basis_dir + "/" + b + ".g94"));
        for(double tau : {1e-8, 1e-10, 1e-12}) {
            const auto diff = max_diff_libint(shells, tau);
            for(std::size_t k = 0; k < algorithms.size(); ++k) {
                INFO(b << ", tau = " << tau << ", " << algorithm_names[k]);
                CHECK(diff[k] <= 0.5 * tau);
            }
        }
    }
}

// LeanEST checks samples of the same systems against its proven oracle; see
// export_eri_cases.cpp. These tests do not need Lean.
TEST_CASE("vibe_ints eri: stress cases") {
    for(const auto& name : eri_case_names)
        for(double tau : {1e-4, 1e-7, 1e-10, 1e-16}) {
            const auto systems = eri_cases(name, tau);
            REQUIRE_FALSE(systems.empty());
            std::array<double, 4> diff{};
            for(const auto& shells : systems) {
                const auto d = max_diff_libint(shells, tau);
                for(std::size_t k = 0; k < d.size(); ++k)
                    diff[k] = std::max(diff[k], d[k]);
            }
            const double bound =
              eri_error_bound(systems, tau) + libint_error_bound(systems);
            for(std::size_t k = 0; k < algorithms.size(); ++k) {
                INFO(name << ", tau = " << tau << ", " << algorithm_names[k]);
                CHECK(diff[k] <= bound);
            }
        }
}

TEST_CASE("vibe_ints eri: batches") {
    // compute_batch() over every quartet, in an order which mixes classes
    // and reversed pairs, against compute(). Only the order of the sums of
    // contraction may differ, which matters where contractions cancel: the
    // allowance is twice the rounding part of eri_error_bound().
    std::vector<std::pair<std::string, System>> systems;
    for(const char* b : {"6-31g**", "cc-pvdz"})
        systems.emplace_back(
          b, make_shells(water_cluster(1),
                         read_g94(basis_dir + "/" + b + ".g94")));
    for(const auto& name : eri_case_names)
        for(const auto& sys : eri_cases(name, 1e-10))
            systems.emplace_back(name, sys);
    for(const auto& [name, shells] : systems)
        for(std::size_t k = 0; k < algorithms.size(); ++k) {
            INFO(name << ", " << algorithm_names[k]);
            const EriEngine E(shells, {1e-10, algorithms[k]});
            const std::size_t n = shells.size();
            std::vector<std::array<std::size_t, 4>> q;
            for(std::size_t a = 0; a < n; ++a)
                for(std::size_t b = 0; b < n; ++b)
                    for(std::size_t c = 0; c < n; ++c)
                        for(std::size_t d = 0; d < n; ++d)
                            q.push_back({d, b, a, c});
            std::size_t total = 0;
            for(const auto& x : q) total += block_size(shells, x);
            std::vector<double> got(total, 1.0), want(10000);
            E.compute_batch(q.data(), q.size(), got.data());
            double diff = 0.0, big = 0.0;
            std::size_t at = 0;
            for(const auto& [a, b, c, d] : q) {
                E.compute(a, b, c, d, want.data());
                for(std::size_t i = 0; i < block_size(shells, {a, b, c, d});
                    ++i, ++at) {
                    diff = std::max(diff, std::abs(got[at] - want[i]));
                    big  = std::max(big, std::abs(want[i]));
                }
            }
            INFO("largest element " << big);
            CHECK(diff <= 1e-13 * std::max(1.0, big) +
                            2.0 * eri_error_bound({shells}, 0.0));
        }
}

TEST_CASE("vibe_ints eri: unique blocks") {
    // for_each_unique() reports each set of eight equal quartets at most
    // once, each block as compute() writes it, and leaves out only quartets
    // whose elements are within tau of zero.
    std::vector<std::pair<std::string, System>> systems;
    for(const char* b : {"sto-3g", "cc-pvdz"})
        systems.emplace_back(
          b, make_shells(water_cluster(b[0] == 's' ? 2 : 1),
                         read_g94(basis_dir + "/" + b + ".g94")));
    for(const auto& name : eri_case_names)
        for(const auto& sys : eri_cases(name, 1e-10))
            systems.emplace_back(name, sys);
    using Q = std::array<std::size_t, 4>;
    // The same key for all eight equal quartets.
    auto canon = [](Q q) {
        if(q[0] < q[1]) std::swap(q[0], q[1]);
        if(q[2] < q[3]) std::swap(q[2], q[3]);
        if(std::pair(q[0], q[1]) < std::pair(q[2], q[3]))
            q = {q[2], q[3], q[0], q[1]};
        return q;
    };
    for(const auto& [name, shells] : systems)
        for(double tau : {1e-6, 1e-10})
            for(std::size_t k = 0; k < algorithms.size(); ++k) {
                INFO(name << ", tau = " << tau << ", " << algorithm_names[k]);
                const EriEngine E(shells, {tau, algorithms[k]});
                // The quartets left out, without the Cauchy-Schwarz test of
                // compute(), which would zero them too.
                const EriEngine R(shells, {tau, algorithms[k], false});
                // For each quartet reported, by its key: the largest
                // difference from compute() and the largest element.
                std::map<Q, std::pair<double, double>> got;
                std::size_t repeats = 0;
                E.for_each_unique([&](const Q& q, const double* blk) {
                    std::vector<double> w(block_size(shells, q));
                    E.compute(q[0], q[1], q[2], q[3], w.data());
                    double d = 0.0, big = 0.0;
                    for(std::size_t i = 0; i < w.size(); ++i) {
                        d   = std::max(d, std::abs(w[i] - blk[i]));
                        big = std::max(big, std::abs(w[i]));
                    }
#pragma omp critical
                    repeats += !got.try_emplace(canon(q), d, big).second;
                });
                CHECK(repeats == 0);
                const std::size_t n = shells.size();
                std::vector<double> w(10000);
                double diff = 0.0, big = 0.0, left = 0.0;
                for(std::size_t a = 0; a < n; ++a)
                    for(std::size_t b = 0; b <= a; ++b)
                        for(std::size_t c = 0; c <= a; ++c)
                            for(std::size_t d = 0; d <= (c == a ? b : c); ++d) {
                                const Q q{a, b, c, d};
                                if(auto it = got.find(q); it != got.end()) {
                                    diff = std::max(diff, it->second.first);
                                    big  = std::max(big, it->second.second);
                                    continue;
                                }
                                R.compute(a, b, c, d, w.data());
                                for(std::size_t i = 0;
                                    i < block_size(shells, q); ++i)
                                    left = std::max(left, std::abs(w[i]));
                            }
                INFO("largest element " << big);
                CHECK(diff <= 1e-13 * std::max(1.0, big) +
                                2.0 * eri_error_bound({shells}, 0.0));
                CHECK(left <= tau);
            }
}

TEST_CASE("vibe_ints eri: Cauchy-Schwarz") {
    // The quartets the Cauchy-Schwarz test drops are within tau / 4 of
    // zero: against an engine without the test, at tau = 1e-16, the
    // difference is at most tau / 4 and that engine's error. The others are
    // computed as without the test, up to rounding. Some quartets must be
    // dropped, or the test shows nothing.
    std::vector<std::pair<std::string, System>> systems;
    for(const char* b : {"sto-3g", "cc-pvdz"})
        systems.emplace_back(
          b, make_shells(water_cluster(b[0] == 's' ? 2 : 1),
                         read_g94(basis_dir + "/" + b + ".g94")));
    for(const auto& name : eri_case_names)
        for(const auto& sys : eri_cases(name, 1e-10))
            systems.emplace_back(name, sys);
    std::size_t dropped_total = 0;
    for(const auto& [name, shells] : systems)
        for(double tau : {1e-6, 1e-10})
            for(std::size_t k = 0; k < algorithms.size(); ++k) {
                INFO(name << ", tau = " << tau << ", " << algorithm_names[k]);
                const EriEngine E(shells, {tau, algorithms[k]});
                const EriEngine off(shells, {tau, algorithms[k], false});
                const EriEngine ref(shells, {1e-16, algorithms[k], false});
                const std::size_t n = shells.size();
                std::vector<double> x(10000), y(10000), z(10000);
                double drop = 0.0, kept = 0.0, big = 0.0;
                for(std::size_t a = 0; a < n; ++a)
                    for(std::size_t b = 0; b < n; ++b)
                        for(std::size_t c = 0; c < n; ++c)
                            for(std::size_t d = 0; d < n; ++d) {
                                const auto m = block_size(shells, {a, b, c, d});
                                E.compute(a, b, c, d, x.data());
                                off.compute(a, b, c, d, y.data());
                                ref.compute(a, b, c, d, z.data());
                                const bool zero = std::all_of(
                                  x.begin(), x.begin() + m,
                                  [](double v) { return v == 0.0; });
                                const bool was = std::all_of(
                                  y.begin(), y.begin() + m,
                                  [](double v) { return v == 0.0; });
                                for(std::size_t i = 0; i < m; ++i) {
                                    big = std::max(big, std::abs(z[i]));
                                    if(zero && !was)
                                        drop = std::max(drop, std::abs(z[i]));
                                    else
                                        kept =
                                          std::max(kept, std::abs(x[i] - y[i]));
                                }
                                dropped_total += zero && !was;
                            }
                INFO("largest element " << big);
                CHECK(drop <= 0.25 * tau + eri_error_bound({shells}, 1e-16));
                // automatic tunes each engine anew, so the two may use
                // different algorithms.
                CHECK(kept <= 1e-13 * std::max(1.0, big) +
                                2.0 * eri_error_bound({shells}, 0.0));
            }
    CHECK(dropped_total > 0);
}

TEST_CASE("vibe_ints eri: screening") {
    // A pair of primitives is dropped just outside of its cutoff, and kept
    // just inside. This fails if screening is too tight or too loose. The
    // Cauchy-Schwarz test, which drops quartets earlier, is off.
    for(auto alg : algorithms)
        for(double tau : {1e-4, 1e-7})
            for(unsigned la = 0; la <= max_l; ++la)
                for(unsigned lb = 0; lb <= max_l; ++lb) {
                    const Fragment A{{{}, la, {0.3}, {1.0}}};
                    const Fragment B{{{}, lb, {0.5}, {1.0}}};
                    auto is_zero = [&](double R) {
                        const auto s = place(A, B, directions[1], R);
                        const EriEngine E(s, {tau, alg, false});
                        std::vector<double> x(10000);
                        for(std::size_t c = 0; c < 2; ++c)
                            for(std::size_t d = 0; d < 2; ++d) {
                                E.compute(0, 1, c, d, x.data());
                                const auto m = block_size(s, {0, 1, c, d});
                                for(std::size_t i = 0; i < m; ++i)
                                    if(x[i] != 0.0) return false;
                            }
                        return true;
                    };
                    INFO("la = " << la << ", lb = " << lb << ", tau = " << tau
                                 << ", " << algorithm_names[std::size_t(alg)]);
                    const auto cutoff = eri_cutoffs(A, B, tau);
                    REQUIRE(cutoff.size() == 1);
                    CHECK_FALSE(is_zero(cutoff[0] * (1.0 - 1e-6)));
                    CHECK(is_zero(cutoff[0] * (1.0 + 1e-6)));
                }
}

TEST_CASE("vibe_ints eri: the tensor") {
    // eri_tensor computes each of eight equal integrals once and copies it.
    // Every element must be that of its own block, and threads must not
    // change anything. The automatic algorithm is tuned anew by each engine,
    // so its choices, and the last bits of its results, may differ between
    // engines.
    for(std::size_t ka = 0; ka < algorithms.size(); ++ka)
        for(const auto& name : {"l_mix", "water"}) {
            const EriOptions opts{1e-16, algorithms[ka]};
            const auto shells  = eri_cases(name, 1e-16)[0];
            const double bound = eri_error_bound({shells}, 1e-16);
            const EriEngine E(shells, opts);
            const std::size_t n = E.nbf(), ns = shells.size();
            std::vector<double> I(n * n * n * n, -7.0);
            eri_tensor(shells, I.data(), opts);
            std::vector<double> blk(10000);
            double diff = 0.0;
            for(std::size_t a = 0; a < ns; ++a)
                for(std::size_t b = 0; b < ns; ++b)
                    for(std::size_t c = 0; c < ns; ++c)
                        for(std::size_t d = 0; d < ns; ++d) {
                            E.compute(a, b, c, d, blk.data());
                            std::size_t e = 0;
                            for(auto i = E.offset(a); i < E.offset(a + 1); ++i)
                                for(auto j = E.offset(b); j < E.offset(b + 1);
                                    ++j)
                                    for(auto k = E.offset(c);
                                        k < E.offset(c + 1); ++k)
                                        for(auto l = E.offset(d);
                                            l < E.offset(d + 1); ++l) {
                                            const double v =
                                              I[((i * n + j) * n + k) * n + l];
                                            diff = std::max(
                                              diff, std::abs(v - blk[e++]));
                                        }
                        }
            INFO(name << ", " << algorithm_names[ka]);
            CHECK(diff <= 2.0 * bound);

            const int nthreads = omp_get_max_threads();
            std::vector<double> J(I.size(), 0.0);
            omp_set_num_threads(1);
            eri_tensor(shells, J.data(), opts);
            omp_set_num_threads(nthreads);
            if(algorithms[ka] != EriAlgorithm::automatic) {
                CHECK(J == I);
            } else {
                double d = 0.0;
                for(std::size_t i = 0; i < I.size(); ++i)
                    d = std::max(d, std::abs(J[i] - I[i]));
                CHECK(d <= 2.0 * bound);
            }
        }
}

TEST_CASE("vibe_ints eri: malformed shells") {
    CHECK_THROWS_AS(EriEngine({{{0.0, 0.0, 0.0}, 0, {-1.0}, {1.0}}}),
                    std::invalid_argument);
}
