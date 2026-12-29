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
#include "../../../testing/integrals/vibe_ints/matrices.hpp"
#include "../../../testing/integrals/vibe_ints/molecules.hpp"
#include "../../../testing/integrals/vibe_ints/nuclear_cases.hpp"
#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <integrals/vibe_ints/nuclear.hpp>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <vector>

using namespace integrals::vibe_ints;
using namespace integrals::vibe_ints::testing;

namespace {

const std::string basis_dir = VIBE_BASIS_DIR;

std::vector<double> run(const System& shells, double tau,
                        const std::vector<PointCharge>& charges = nuclei) {
    const auto N = nbf(shells);
    std::vector<double> V(N * N, 0.0);
    nuclear_matrix(shells, charges, V.data(), N, {tau});
    return V;
}

std::vector<double> run_libint(
  const System& shells, const std::vector<PointCharge>& charges = nuclei) {
    const auto N = nbf(shells);
    std::vector<double> V(N * N, 0.0);
    LibintBaseline(shells, 0.0, LibintOperator::nuclear, charges)
      .run(V.data(), N);
    return V;
}

std::vector<PointCharge> nuclei_of(const std::vector<Atom>& atoms) {
    std::vector<PointCharge> q;
    for(const auto& a : atoms) q.push_back({a.xyz, double(a.Z)});
    return q;
}

/// The rounding error libint may make because it computes P - C from
/// absolute coordinates (see test_overlap.cpp).
double libint_error_bound(const std::vector<System>& systems) {
    double x = 0.0, a = 0.0;
    for(const auto& sys : systems)
        for(const auto& s : sys) {
            for(double c : s.center) x = std::max(x, std::abs(c));
            for(double e : s.exponents) a = std::max(a, e);
        }
    return nuclear_error_bound(systems, 0.0) * (1.0 + 4.0 * x * std::sqrt(a));
}

} // namespace

TEST_CASE("vibe_ints nuclear: known values") {
    // An s primitive with exponent a and itself: the density is a Gaussian
    // with exponent 2a, whose potential is erf(sqrt(2a) R) / R.
    const double a                  = 0.8;
    const std::vector<Shell> shells = {{{0.1, 0.2, 0.3}, 0, {a}, {1.0}}};
    const double at_center          = 2.0 * std::sqrt(2.0 * a / M_PI);
    const double off                = std::erf(std::sqrt(2.0 * a) * 1.3) / 1.3;
    const PointCharge center{{0.1, 0.2, 0.3}, 3.0};
    const PointCharge away{{0.6, -1.0, 0.3}, -2.0}; // R = 1.3
    CHECK(run(shells, 1e-14, {})[0] == 0.0);
    CHECK(std::abs(run(shells, 1e-14, {center})[0] + 3.0 * at_center) < 1e-14);
    CHECK(std::abs(run(shells, 1e-14, {away})[0] - 2.0 * off) < 1e-14);
    CHECK(std::abs(run(shells, 1e-14, {center, away})[0] + 3.0 * at_center -
                   2.0 * off) < 2e-14);
}

TEST_CASE("vibe_ints nuclear: molecules") {
    const auto atoms   = water_cluster(2);
    const auto charges = nuclei_of(atoms);
    for(const char* b : {"cc-pvdz", "cc-pvtz", "ano-rcc"}) {
        const auto shells =
          make_shells(atoms, read_g94(basis_dir + "/" + b + ".g94"));
        const auto ref = run_libint(shells, charges);
        for(double tau : {1e-4, 1e-7, 1e-9}) {
            INFO(b << ", tau = " << tau);
            CHECK(max_diff(run(shells, tau, charges), ref) <= 0.5 * tau);
        }
    }
}

// LeanEST checks the same systems against its proven oracle; see
// export_nuclear_cases.cpp. These tests do not need Lean.
TEST_CASE("vibe_ints nuclear: stress cases") {
    for(const auto& name : nuclear_case_names)
        for(double tau : {1e-4, 1e-7, 1e-16}) {
            const auto systems = nuclear_cases(name, tau);
            REQUIRE_FALSE(systems.empty());
            const double bound = nuclear_error_bound(systems, tau);
            double diff = 0.0, asym = 0.0;
            for(const auto& shells : systems) {
                const auto V = run(shells, tau);
                const auto U = run(System(shells.rbegin(), shells.rend()), tau);
                diff         = std::max(diff, max_diff(V, run_libint(shells)));
                asym         = std::max(asym, max_asymmetry(shells, V, U));
            }
            INFO(name << ", tau = " << tau);
            CHECK(diff <= bound + libint_error_bound(systems));
            CHECK(asym <= 2.0 * bound);
        }
}

TEST_CASE("vibe_ints nuclear: number of nuclei") {
    // The sum over nuclei is done in chunks, the last of them padded.
    const auto shells = random_cases()[0];
    const double tau  = 1e-16;
    Random r(20261223);
    std::vector<PointCharge> charges;
    std::vector<double> sum(nbf(shells) * nbf(shells), 0.0);
    for(int n = 1; n <= 2 * detail::nuclei_width + 1; ++n) {
        charges.push_back(
          {{r.uniform(-9.0, 9.0), r.uniform(-9.0, 9.0), r.uniform(-9.0, 9.0)},
           r.uniform(-9.0, 9.0)});
        const auto one = run(shells, tau, {charges.back()});
        for(std::size_t i = 0; i < sum.size(); ++i) sum[i] += one[i];
        INFO(n << " nuclei");
        CHECK(max_diff(run(shells, tau, charges), sum) <=
              n * nuclear_error_bound({shells}, tau));
    }
}

TEST_CASE("vibe_ints nuclear: screening") {
    // A pair of primitives is dropped just outside of its cutoff, and only
    // there. This fails if screening is too tight or too loose.
    for(double tau : {1e-4, 1e-7})
        for(unsigned la = 0; la <= max_l; ++la)
            for(unsigned lb = 0; lb <= max_l; ++lb) {
                const Fragment A{{{}, la, {0.3}, {1.0}}};
                const Fragment B{{{}, lb, {0.5}, {1.0}}};
                auto is_zero = [&](double R) {
                    const auto s = place(A, B, directions[0], R);
                    const auto N = nbf(s);
                    const auto V = run(s, tau);
                    for(std::size_t i = 0; i < n_cartesian(la); ++i)
                        for(std::size_t j = n_cartesian(la); j < N; ++j)
                            if(V[i * N + j] != 0.0) return false;
                    return true;
                };
                INFO("la = " << la << ", lb = " << lb << ", tau = " << tau);
                const auto cutoff = nuclear_cutoffs(A, B, tau);
                const auto exact  = nuclear_exact_cutoffs(A, B, tau);
                REQUIRE(cutoff.size() == 1);
                REQUIRE(exact.size() == 1);
                CHECK_FALSE(is_zero(cutoff[0] * (1.0 - 1e-6)));
                CHECK(is_zero(cutoff[0] * (1.0 + 1e-6)));
                // The cutoff is safe, and not much too large.
                CHECK(cutoff[0] >= exact[0] * (1.0 - 1e-12));
                CHECK(cutoff[0] <= 1.1 * exact[0]);
            }
}

TEST_CASE("vibe_ints nuclear: threads and padding") {
    const auto atoms   = water_cluster(3);
    const auto charges = nuclei_of(atoms);
    const auto shells =
      make_shells(atoms, read_g94(basis_dir + "/cc-pvdz.g94"));
    const auto N       = nbf(shells);
    const auto ld      = N + 3;
    const int nthreads = omp_get_max_threads();
    const auto V       = run(shells, 1e-7, charges);
    std::vector<double> one(N * ld, 0.0);
    for(std::size_t i = 0; i < N; ++i)
        for(std::size_t j = N; j < ld; ++j) one[i * ld + j] = -7.0;
    omp_set_num_threads(1);
    nuclear_matrix(shells, charges, one.data(), ld, {1e-7});
    omp_set_num_threads(nthreads);
    bool same = true, untouched = true;
    for(std::size_t i = 0; i < N; ++i)
        for(std::size_t j = 0; j < ld; ++j)
            if(j < N)
                same = same && one[i * ld + j] == V[i * N + j];
            else
                untouched = untouched && one[i * ld + j] == -7.0;
    CHECK(same);
    CHECK(untouched);
}

TEST_CASE("vibe_ints nuclear: malformed shells") {
    double V = 0.0;
    CHECK_THROWS_AS(
      nuclear_matrix({{{0.0, 0.0, 0.0}, 0, {-1.0}, {1.0}}}, nuclei, &V, 1),
      std::invalid_argument);
}
