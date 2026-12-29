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
#include "../../../testing/integrals/vibe_ints/kinetic_cases.hpp"
#include "../../../testing/integrals/vibe_ints/matrices.hpp"
#include "../../../testing/integrals/vibe_ints/molecules.hpp"
#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <integrals/vibe_ints/kinetic.hpp>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <vector>

using namespace integrals::vibe_ints;
using namespace integrals::vibe_ints::testing;

namespace {

const std::string basis_dir = VIBE_BASIS_DIR;

std::vector<double> run(const System& shells, double tau,
                        Path path = Path::automatic) {
    const auto N = nbf(shells);
    std::vector<double> T(N * N, 0.0);
    kinetic_matrix(shells, T.data(), N, {tau, path});
    return T;
}

const std::vector<Path> paths = {Path::direct, Path::planned};

std::vector<double> run_libint(const System& shells) {
    const auto N = nbf(shells);
    std::vector<double> T(N * N, 0.0);
    LibintBaseline(shells, 0.0, LibintOperator::kinetic).run(T.data(), N);
    return T;
}

/// The rounding error libint may make because it computes P - A from
/// absolute coordinates (see test_overlap.cpp).
double libint_error_bound(const std::vector<System>& systems) {
    double x = 0.0, a = 0.0;
    for(const auto& sys : systems)
        for(const auto& s : sys) {
            for(double c : s.center) x = std::max(x, std::abs(c));
            for(double e : s.exponents) a = std::max(a, e);
        }
    return kinetic_error_bound(systems, 0.0) * (1.0 + 4.0 * x * std::sqrt(a));
}

/** max_asymmetry() of the matrices of @p shells in both orders, in which the
 *  operator acts on different functions of each pair.
 */
double asymmetry(const System& shells, double tau, Path path) {
    return max_asymmetry(
      shells, run(shells, tau, path),
      run(System(shells.rbegin(), shells.rend()), tau, path));
}

} // namespace

TEST_CASE("vibe_ints kinetic: known values") {
    // Two s primitives: T = mu (3 - 2 mu R^2) S.
    const double a = 0.8, b = 0.3, mu = a * b / (a + b), R2 = 1.69 + 0.25;
    const std::vector<Shell> shells = {{{0.0, 0.0, 0.0}, 0, {a}, {1.0}},
                                       {{1.3, 0.0, -0.5}, 0, {b}, {1.0}}};
    const double S =
      std::pow(2.0 * std::sqrt(a * b) / (a + b), 1.5) * std::exp(-mu * R2);
    for(auto path : paths) {
        const auto T = run(shells, 1e-14, path);
        CHECK(std::abs(T[0] - 1.5 * a) < 1e-14);
        CHECK(std::abs(T[3] - 1.5 * b) < 1e-14);
        CHECK(std::abs(T[1] - mu * (3.0 - 2.0 * mu * R2) * S) < 1e-14);
    }
}

TEST_CASE("vibe_ints kinetic: molecules") {
    for(const char* b : {"cc-pvdz", "cc-pvtz", "ano-rcc"}) {
        const auto lib    = read_g94(basis_dir + "/" + b + ".g94");
        const auto shells = make_shells(water_cluster(2), lib);
        const auto ref    = run_libint(shells);
        for(double tau : {1e-4, 1e-7, 1e-9}) {
            INFO(b << ", tau = " << tau);
            for(auto path : {Path::direct, Path::planned, Path::automatic})
                CHECK(max_diff(run(shells, tau, path), ref) <= 0.5 * tau);
        }
    }
}

// LeanEST checks the same systems against its proven oracle; see
// export_kinetic_cases.cpp. These tests do not need Lean.
TEST_CASE("vibe_ints kinetic: stress cases") {
    for(const auto& name : kinetic_case_names)
        for(double tau : {1e-4, 1e-7, 1e-16}) {
            const auto systems = kinetic_cases(name, tau);
            REQUIRE_FALSE(systems.empty());
            const double bound = kinetic_error_bound(systems, tau);
            for(auto path : paths) {
                double diff = 0.0, asym = 0.0;
                for(const auto& shells : systems) {
                    const auto T = run(shells, tau, path);
                    diff = std::max(diff, max_diff(T, run_libint(shells)));
                    asym = std::max(asym, asymmetry(shells, tau, path));
                }
                INFO(name << ", tau = " << tau
                          << (path == Path::direct ? ", direct" : ", planned"));
                CHECK(diff <= bound + libint_error_bound(systems));
                CHECK(asym <= 2.0 * bound);
            }
        }
}

TEST_CASE("vibe_ints kinetic: planned cutoff") {
    // Past the cutoff the bound is at most half of the threshold, whichever of
    // its terms is the largest (LeanEST, kineticCutoffR2_safe).
    double worst = 0.0;
    for(unsigned la = 0; la <= max_l; ++la)
        for(unsigned lb = 0; lb <= max_l; ++lb)
            for(double a : {1e-2, 0.3, 10.0, 1e5})
                for(double b : {1e-2, 0.3, 10.0, 1e5})
                    for(double thr = 1e-12; thr < 1e6; thr *= 1.3) {
                        const double p = a + b, mu = a * b / p;
                        const double c2 =
                          detail::KineticOp::cutoff(la, lb, a, b, 1.0, thr);
                        for(double x : {0.0, 0.1, 0.5, 1.0, 2.0, 5.0}) {
                            const double R2 = std::max(c2, 0.0) + x / mu;
                            const double r  = std::sqrt(R2) + 1 / std::sqrt(p);
                            worst           = std::max(
                              worst, detail::kinetic_bound(la, lb, b, r) *
                                       std::exp(-mu * R2) / thr);
                        }
                    }
    CHECK(worst <= 0.5 * (1.0 + 1e-10));
    CHECK(worst > 0.25); // the bound is not needlessly loose
}

TEST_CASE("vibe_ints kinetic: screening") {
    // A pair of primitives is dropped just outside of its cutoff, and only
    // there. This fails if screening is too tight or too loose.
    for(double tau : {1e-4, 1e-7})
        for(unsigned la = 0; la <= max_l; ++la)
            for(unsigned lb = 0; lb <= max_l; ++lb) {
                const Fragment A{{{}, la, {0.3}, {1.0}}};
                const Fragment B{{{}, lb, {0.5}, {1.0}}};
                auto is_zero = [&](double R, Path path) {
                    const auto s = place(A, B, directions[0], R);
                    const auto N = nbf(s);
                    const auto T = run(s, tau, path);
                    for(std::size_t i = 0; i < n_cartesian(la); ++i)
                        for(std::size_t j = n_cartesian(la); j < N; ++j)
                            if(T[i * N + j] != 0.0) return false;
                    return true;
                };
                INFO("la = " << la << ", lb = " << lb << ", tau = " << tau);
                const auto direct  = kinetic_direct_cutoffs(A, B, tau);
                const auto planned = kinetic_planned_cutoffs(A, B, tau);
                REQUIRE(direct.size() == 1);
                REQUIRE(planned.size() == 1);
                CHECK_FALSE(is_zero(direct[0] * (1.0 - 1e-6), Path::direct));
                CHECK(is_zero(direct[0] * (1.0 + 1e-6), Path::direct));
                CHECK_FALSE(is_zero(planned[0] * (1.0 - 1e-6), Path::planned));
                CHECK(is_zero(planned[0] * (1.0 + 1e-6), Path::planned));
                // The planned path's cutoff is safe, and not much too large.
                CHECK(planned[0] >= direct[0]);
                CHECK(planned[0] <= 1.1 * direct[0]);
            }
}

TEST_CASE("vibe_ints kinetic: threads and padding") {
    const auto lib     = read_g94(basis_dir + "/cc-pvtz.g94");
    const auto shells  = make_shells(water_cluster(3), lib);
    const auto N       = nbf(shells);
    const auto ld      = N + 3;
    const int nthreads = omp_get_max_threads();
    for(auto path : paths) {
        const auto T = run(shells, 1e-7, path);
        std::vector<double> one(N * ld, 0.0);
        for(std::size_t i = 0; i < N; ++i)
            for(std::size_t j = N; j < ld; ++j) one[i * ld + j] = -7.0;
        omp_set_num_threads(1);
        kinetic_matrix(shells, one.data(), ld, {1e-7, path});
        omp_set_num_threads(nthreads);
        bool same = true, untouched = true;
        for(std::size_t i = 0; i < N; ++i)
            for(std::size_t j = 0; j < ld; ++j)
                if(j < N)
                    same = same && one[i * ld + j] == T[i * N + j];
                else
                    untouched = untouched && one[i * ld + j] == -7.0;
        CHECK(same);
        CHECK(untouched);
    }
}

TEST_CASE("vibe_ints kinetic: malformed shells") {
    double T = 0.0;
    CHECK_THROWS_AS(
      kinetic_matrix({{{0.0, 0.0, 0.0}, 0, {-1.0}, {1.0}}}, &T, 1),
      std::invalid_argument);
}
