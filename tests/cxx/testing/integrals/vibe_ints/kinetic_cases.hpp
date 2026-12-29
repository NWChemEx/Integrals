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
#include <integrals/vibe_ints/kinetic.hpp>

/** @file kinetic_cases.hpp
 *
 *  Inputs which stress the kinetic energy code, and the error each may have.
 *  They are the overlap's, except that those built around screening cutoffs
 *  use the kinetic energy's.
 */

namespace integrals::vibe_ints::testing {

/** Names understood by kinetic_cases(). Every third system of `contractions`
 *  is also called `contractions_0`, starting from the first, and likewise
 *  `contractions_1` and `contractions_2`, because the checker is slow.
 */
inline const std::vector<std::string> kinetic_case_names = {
  "l_pairs",      "cutoffs",        "contracted_cutoffs",
  "contractions", "exponent_range", "random",
  "cancel_1e-1",  "cancel_1e-2",    "cancel_3e-3"};

/** The distances at which the direct path starts to drop a primitive pair of
 *  @p A and @p B, whose shells must be in that order. The operator then acts
 *  on the shells of @p A, because the lower triangle is what is computed.
 */
inline std::vector<double> kinetic_direct_cutoffs(const Fragment& A,
                                                  const Fragment& B,
                                                  double tau) {
    return direct_cutoffs(
      A, B, tau, 2, [](unsigned la, unsigned lb, double x, double y, double R) {
          const unsigned n = la + lb;
          const double low =
            la < 2 ? 0.0 : 0.5 * la * (la - 1) * overlap_bound(n - 2, x, y, R);
          return low + x * (2 * la + 3) * overlap_bound(n, x, y, R) +
                 6.0 * x * x * overlap_bound(n + 2, x, y, R);
      });
}

/// The same for the planned path.
inline std::vector<double> kinetic_planned_cutoffs(const Fragment& A,
                                                   const Fragment& B,
                                                   double tau) {
    return planned_cutoffs<detail::KineticOp>(B, A, tau);
}

/// The distances at which either path drops a primitive pair.
inline std::vector<double> kinetic_cutoffs(const Fragment& A, const Fragment& B,
                                           double tau) {
    auto out     = kinetic_planned_cutoffs(A, B, tau);
    const auto d = kinetic_direct_cutoffs(A, B, tau);
    out.insert(out.end(), d.begin(), d.end());
    return out;
}

/** The systems called @p name (see kinetic_case_names).
 *
 *  @throw std::invalid_argument if there are no such systems.
 */
inline std::vector<System> kinetic_cases(const std::string& name, double tau) {
    auto cutoffs = [tau](const Fragment& A, const Fragment& B) {
        return kinetic_cutoffs(A, B, tau);
    };
    if(name == "cutoffs") return cutoff_cases(cutoffs);
    if(name == "contracted_cutoffs") return contracted_cutoff_cases(cutoffs);
    const std::string general = "contractions";
    if(name.rfind(general, 0) == 0) {
        const auto all =
          contraction_cases([tau](const Fragment& A, const Fragment& B) {
              return kinetic_planned_cutoffs(A, B, tau);
          });
        if(name == general) return all;
        std::vector<System> third;
        for(auto i = std::stoul(name.substr(general.size() + 1));
            i < all.size(); i += 3)
            third.push_back(all[i]);
        return third;
    }
    return overlap_cases(name, tau);
}

/** The error a kinetic energy of @p systems may have at tolerance @p tau.
 *
 *  Screening may cost tau / 4. Rounding is not proven. It is allowed
 *  2 epsilon times the largest a (2 l + 3), which is the size of the largest
 *  terms, times the condition number of the worst shell.
 */
inline double kinetic_error_bound(const std::vector<System>& systems,
                                  double tau) {
    double k = 1.0, scale = 1.0;
    for(const auto& sys : systems)
        for(const auto& s : sys) {
            k = std::max(k, condition(s));
            for(double e : s.exponents)
                scale = std::max(scale, e * (2 * s.l + 3));
        }
    return 0.25 * tau + 2.0 * 0x1p-52 * scale * k;
}

} // namespace integrals::vibe_ints::testing
