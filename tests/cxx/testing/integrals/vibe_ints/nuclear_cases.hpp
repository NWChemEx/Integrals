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
#include <integrals/vibe_ints/nuclear.hpp>

/** @file nuclear_cases.hpp
 *
 *  Inputs which stress the nuclear attraction code, and the error each may
 *  have. The shells are the overlap's, except that those built around
 *  screening cutoffs use the nuclear attraction's.
 */

namespace integrals::vibe_ints::testing {

/** The nuclei of every case. They are at a center of most systems, near one,
 *  far from all of them, and at a center of exponent_range. One charge is
 *  negative, so that the sum of the charges is not the sum of their
 *  magnitudes.
 */
inline const std::vector<PointCharge> nuclei = {{{0.0, 0.0, 0.0}, 8.0},
                                                {{0.3, -1.1, 1.7}, 1.0},
                                                {{-2.5, 3.0, 0.1}, 26.0},
                                                {{40.0, -30.0, 20.0}, -1.0},
                                                {{50.0, 50.0, 50.0}, 6.0}};

/** Names understood by nuclear_cases(). Every n-th system of a name is also
 *  called `<name>:<i>/<n>`, starting from the i-th, because the checker is
 *  slow.
 */
inline const std::vector<std::string> nuclear_case_names = {
  "l_pairs",      "cutoffs",        "contracted_cutoffs",
  "contractions", "exponent_range", "random",
  "cancel_1e-1",  "cancel_1e-2",    "cancel_3e-3"};

/// The sum of the magnitudes of the charges.
inline double total_charge() {
    double z = 0.0;
    for(const auto& c : nuclei) z += std::abs(c.charge);
    return z;
}

/// The distances at which a primitive pair is dropped.
inline std::vector<double> nuclear_cutoffs(const Fragment& A, const Fragment& B,
                                           double tau) {
    return planned_cutoffs(A, B, tau, detail::NuclearOp(nuclei));
}

/// The same, if the screening bound were evaluated at every distance.
inline std::vector<double> nuclear_exact_cutoffs(const Fragment& A,
                                                 const Fragment& B,
                                                 double tau) {
    const double z = total_charge();
    return direct_cutoffs(
      A, B, tau, 0,
      [z](unsigned la, unsigned lb, double x, double y, double R) {
          const double p = x + y;
          const double n = la + lb;
          const double s = (1.0 + std::sqrt(n / (2.0 * M_E))) / std::sqrt(p);
          const double g = 2.0 * std::tgamma((n + 3) / 2.0) / std::sqrt(M_PI);
          return z * 2.0 * M_PI / p * g * std::pow(R + s, n) *
                 std::exp(-x * y / p * R * R);
      });
}

/** The systems called @p name (see nuclear_case_names).
 *
 *  @throw std::invalid_argument if there are no such systems.
 */
inline std::vector<System> nuclear_cases(const std::string& name, double tau) {
    if(const auto colon = name.find(':'); colon != std::string::npos) {
        const auto all = nuclear_cases(name.substr(0, colon), tau);
        const auto i   = std::stoul(name.substr(colon + 1));
        const auto n   = std::stoul(name.substr(name.find('/') + 1));
        std::vector<System> part;
        for(auto k = i; k < all.size(); k += n) part.push_back(all[k]);
        return part;
    }
    auto cutoffs = [tau](const Fragment& A, const Fragment& B) {
        return nuclear_cutoffs(A, B, tau);
    };
    if(name == "cutoffs") return cutoff_cases(cutoffs);
    if(name == "contracted_cutoffs") return contracted_cutoff_cases(cutoffs);
    if(name == "contractions") return contraction_cases(cutoffs);
    return overlap_cases(name, tau);
}

/** The error a nuclear attraction of @p systems may have at tolerance @p tau.
 *
 *  Screening may cost tau / 4. Rounding is not proven. It is allowed 4 epsilon
 *  times the size of the largest terms, which is the sum of the magnitudes of
 *  the charges times the square root of the largest exponent, times the
 *  condition number of the worst shell.
 */
inline double nuclear_error_bound(const std::vector<System>& systems,
                                  double tau) {
    double k = 1.0, a = 1.0;
    for(const auto& sys : systems)
        for(const auto& s : sys) {
            k = std::max(k, condition(s));
            for(double e : s.exponents) a = std::max(a, e);
        }
    return 0.25 * tau + 4.0 * 0x1p-52 * total_charge() * std::sqrt(a) * k;
}

} // namespace integrals::vibe_ints::testing
