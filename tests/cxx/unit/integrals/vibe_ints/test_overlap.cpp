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
#include "../../../testing/integrals/vibe_ints/molecules.hpp"
#include "../../../testing/integrals/vibe_ints/overlap_cases.hpp"
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <integrals/vibe_ints/overlap.hpp>
#include <omp.h>
#include <random>
#include <string>

using namespace integrals::vibe_ints;
using namespace integrals::vibe_ints::testing;

namespace {

const std::string basis_dir = VIBE_BASIS_DIR;

double max_diff_vs_libint(const std::vector<Shell>& shells, double tau,
                          double libint_tau, bool mixed = false,
                          Path path = Path::automatic) {
    const auto N = nbf(shells);
    std::vector<double> Sl(N * N, 0.0), Sv(N * N, 0.0);
    LibintBaseline(shells, libint_tau).run(Sl.data(), N);
    overlap_matrix(shells, Sv.data(), N, OverlapOptions{tau, mixed, path});
    double m = 0.0;
    for(std::size_t i = 0; i < N * N; ++i)
        m = std::max(m, std::abs(Sl[i] - Sv[i]));
    return m;
}

std::vector<double> run(const System& shells, const OverlapOptions& opts) {
    const auto N = nbf(shells);
    std::vector<double> S(N * N, 0.0);
    overlap_matrix(shells, S.data(), N, opts);
    return S;
}

/** The rounding error libint may make for @p systems. Besides the error
 *  vibe_ints may make, libint computes P - A from absolute coordinates, which
 *  costs about epsilon |A| in units of the function's width, a^(-1/2).
 *  LeanEST's check of the same systems does not need this allowance.
 */
double libint_error_bound(const std::vector<System>& systems) {
    double x = 0.0, a = 0.0;
    for(const auto& sys : systems)
        for(const auto& s : sys) {
            for(double c : s.center) x = std::max(x, std::abs(c));
            for(double e : s.exponents) a = std::max(a, e);
        }
    return error_bound(systems, 0.0, false) + 8.0 * 0x1p-52 * x * std::sqrt(a);
}

/// Every way to run the code, at tolerance @p tau.
std::vector<OverlapOptions> all_options(double tau) {
    return {{tau, false, Path::direct},
            {tau, false, Path::planned},
            {tau, true, Path::planned}};
}

} // namespace

TEST_CASE("vibe_ints overlap") {
    SECTION("matches libint for a water molecule, tiny tau") {
        for(const char* b : {"cc-pvdz", "cc-pvtz", "6-31g"}) {
            const auto lib    = read_g94(basis_dir + "/" + b + ".g94");
            const auto shells = make_shells(water_cluster(1), lib);
            REQUIRE(max_diff_vs_libint(shells, 1e-14, 0.0) < 1e-12);
        }
    }

    SECTION("x^L components are normalized") {
        const auto lib    = read_g94(basis_dir + "/cc-pvtz.g94");
        const auto shells = make_shells(water_cluster(1), lib);
        const auto N      = nbf(shells);
        std::vector<double> S(N * N, 0.0);
        overlap_matrix(shells, S.data(), N, OverlapOptions{1e-14});
        std::size_t bf = 0;
        for(const auto& s : shells) {
            REQUIRE(std::abs(S[bf * N + bf] - 1.0) < 1e-12);
            bf += n_cartesian(s.l);
        }
    }

    SECTION("screened cluster stays within tau of libint") {
        const double tau  = 1e-7;
        const auto lib    = read_g94(basis_dir + "/cc-pvdz.g94");
        const auto shells = make_shells(water_cluster(3), lib);
        REQUIRE(max_diff_vs_libint(shells, tau, 0.0) <= tau);
    }

    SECTION("both paths stay within tau of libint") {
        const double tau = 1e-7;
        for(const char* b : {"/6-31g*.g94", "/cc-pvtz.g94"}) {
            const auto lib    = read_g94(basis_dir + b);
            const auto shells = make_shells(water_cluster(2), lib);
            for(auto path : {Path::planned, Path::direct})
                REQUIRE(max_diff_vs_libint(shells, tau, 0.0, false, path) <=
                        tau);
        }
    }

    SECTION("mixed precision stays within tau of libint") {
        const double tau  = 1e-7;
        const auto lib    = read_g94(basis_dir + "/ano-rcc.g94");
        const auto shells = make_shells(water_cluster(2), lib);
        REQUIRE(max_diff_vs_libint(shells, tau, 0.0, true, Path::planned) <=
                tau);
        REQUIRE(max_diff_vs_libint(shells, tau, 0.0, false) <= tau);
    }

    SECTION("random single primitives across the domain, s through f") {
        std::mt19937_64 rng(20261217);
        std::uniform_real_distribution<double> le(std::log(1e-2),
                                                  std::log(1e5));
        std::uniform_real_distribution<double> x(-6.0, 6.0);
        std::vector<Shell> shells;
        for(int i = 0; i < 64; ++i)
            shells.push_back(Shell{{x(rng), x(rng), x(rng)},
                                   static_cast<unsigned>(i % 4),
                                   {std::exp(le(rng))},
                                   {1.0}});
        REQUIRE(max_diff_vs_libint(shells, 1e-14, 0.0) < 1e-12);
    }
}

// LeanEST checks the same systems against its proven oracle; see
// export_overlap_cases.cpp. These tests do not need Lean.
TEST_CASE("vibe_ints overlap: stress cases") {
    for(const auto& name : case_names)
        for(double tau : {1e-4, 1e-7, 1e-10, 1e-16}) {
            const auto systems = overlap_cases(name, tau);
            REQUIRE_FALSE(systems.empty());
            const double libint_error = libint_error_bound(systems);
            // Of the direct, planned, and mixed-precision paths: the largest
            // difference from libint, and the largest |S_ij - S_ji| within a
            // group of shells the planned path handles together, and elsewhere.
            std::array<double, 3> diff{}, asym_group{}, asym{};
            for(const auto& shells : systems) {
                const auto N = nbf(shells);
                std::vector<double> ref(N * N, 0.0);
                LibintBaseline(shells, 0.0).run(ref.data(), N);
                const auto opts = all_options(tau);
                for(std::size_t o = 0; o < opts.size(); ++o) {
                    const auto S = run(shells, opts[o]);
                    for(std::size_t i = 0; i < N * N; ++i)
                        diff[o] = std::max(diff[o], std::abs(S[i] - ref[i]));
                    std::vector<const Shell*> of; // shell of each function
                    for(const auto& s : shells)
                        of.insert(of.end(), n_cartesian(s.l), &s);
                    for(std::size_t i = 0; i < N; ++i)
                        for(std::size_t j = 0; j < i; ++j) {
                            const auto &a = *of[i], &b = *of[j];
                            const bool group = &a != &b && a.l == b.l &&
                                               a.center == b.center &&
                                               a.exponents == b.exponents;
                            auto& m = group ? asym_group[o] : asym[o];
                            m       = std::max(m,
                                               std::abs(S[i * N + j] - S[j * N + i]));
                        }
                }
            }
            INFO(name << ", tau = " << tau);
            const double bound = error_bound(systems, tau, false);
            CHECK(diff[0] <= bound + libint_error);
            CHECK(diff[1] <= bound + libint_error);
            CHECK(diff[2] <= error_bound(systems, tau, true) + libint_error);
            // Permutational symmetry, (a|b) = (b|a). It is exact, except that
            // the planned path computes both blocks of two shells of a group
            // which share a center, so they are rounded differently.
            CHECK(asym == std::array{0.0, 0.0, 0.0});
            CHECK(asym_group[0] == 0.0);
            CHECK(asym_group[1] <= error_bound(systems, 0.0, false));
            CHECK(asym_group[2] <= error_bound(systems, tau, false));
        }
}

TEST_CASE("vibe_ints overlap: screening") {
    // A pair of primitives is dropped just outside of its cutoff, and only
    // there. This fails if screening is too tight or too loose.
    for(double tau : {1e-4, 1e-7, 1e-10})
        for(unsigned la = 0; la <= max_l; ++la)
            for(unsigned lb = 0; lb <= max_l; ++lb) {
                const Fragment A{{{}, la, {0.3}, {1.0}}};
                const Fragment B{{{}, lb, {0.5}, {1.0}}};
                const auto& x = directions[0];
                auto is_zero  = [&](double R, Path path) {
                    const auto N = nbf(place(A, B, x, R));
                    const auto S = run(place(A, B, x, R), {tau, false, path});
                    for(std::size_t i = 0; i < n_cartesian(la); ++i)
                        for(std::size_t j = n_cartesian(la); j < N; ++j)
                            if(S[i * N + j] != 0.0) return false;
                    return true;
                };
                const auto planned = planned_cutoffs(A, B, tau);
                const auto direct  = direct_cutoffs(A, B, tau);
                REQUIRE(planned.size() == 1);
                REQUIRE(direct.size() == 1);
                CHECK_FALSE(is_zero(planned[0] * (1.0 - 1e-6), Path::planned));
                CHECK(is_zero(planned[0] * (1.0 + 1e-6), Path::planned));
                CHECK_FALSE(is_zero(direct[0] * (1.0 - 1e-6), Path::direct));
                CHECK(is_zero(direct[0] * (1.0 + 1e-6), Path::direct));
                // The planned cutoff is safe, and not much too safe.
                CHECK(planned[0] >= direct[0] * (1.0 - 1e-9));
                CHECK(planned[0] <= direct[0] * 1.02);
            }
}

TEST_CASE("vibe_ints overlap: threads and storage") {
    const double tau = 1e-7;
    std::vector<System> systems{overlap_cases("random", tau)[0],
                                overlap_cases("exponent_range", tau)[1]};
    systems.push_back(
      make_shells(water_cluster(2), read_g94(basis_dir + "/cc-pvdz.g94")));

    SECTION("the result does not depend on the number of threads") {
        const int max_threads = omp_get_max_threads();
        for(const auto& shells : systems)
            for(const auto& opts : all_options(tau)) {
                omp_set_num_threads(1);
                const auto serial = run(shells, opts);
                for(int t : {2, 5, 16}) {
                    omp_set_num_threads(t);
                    CHECK(run(shells, opts) == serial);
                }
                omp_set_num_threads(max_threads);
            }
    }

    SECTION("the padding of the rows is not written") {
        for(const auto& shells : systems)
            for(const auto& opts : all_options(tau)) {
                const auto N = nbf(shells), ld = N + 3;
                std::vector<double> S(N * ld, 0.0);
                for(std::size_t i = 0; i < N; ++i)
                    for(std::size_t j = N; j < ld; ++j) S[i * ld + j] = 7.0;
                overlap_matrix(shells, S.data(), ld, opts);
                const auto dense = run(shells, opts);
                bool same = true, padding = true;
                for(std::size_t i = 0; i < N; ++i) {
                    for(std::size_t j = 0; j < N; ++j)
                        same = same && S[i * ld + j] == dense[i * N + j];
                    for(std::size_t j = N; j < ld; ++j)
                        padding = padding && S[i * ld + j] == 7.0;
                }
                CHECK(same);
                CHECK(padding);
            }
    }

    SECTION("the automatic path is one of the two") {
        for(const auto& shells : systems) {
            const auto S    = run(shells, {tau});
            const auto opts = all_options(tau);
            CHECK((S == run(shells, opts[0]) || S == run(shells, opts[1])));
        }
    }
}
