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
#include <cmath>
#include <integrals/vibe_ints/overlap.hpp>
#include <vector>

/** @file matrices.hpp
 *
 *  Comparisons of matrices of integrals.
 */

namespace integrals::vibe_ints::testing {

/// The largest difference between elements of @p x and @p y.
inline double max_diff(const std::vector<double>& x,
                       const std::vector<double>& y) {
    double m = 0.0;
    for(std::size_t i = 0; i < x.size(); ++i)
        m = std::max(m, std::abs(x[i] - y[i]));
    return m;
}

/** The largest violation of permutational symmetry, (a|O|b) = (b|O|a), within
 *  @p T, the matrix of @p shells, and between it and @p U, the matrix of the
 *  same shells in the opposite order.
 */
inline double max_asymmetry(const std::vector<Shell>& shells,
                            const std::vector<double>& T,
                            const std::vector<double>& U) {
    const auto N = nbf(shells);
    std::vector<std::size_t> reversed; // of each function, its place in U
    std::size_t end = N;
    for(const auto& s : shells) {
        end -= n_cartesian(s.l);
        for(std::size_t x = 0; x < n_cartesian(s.l); ++x)
            reversed.push_back(end + x);
    }
    double m = 0.0;
    for(std::size_t i = 0; i < N; ++i)
        for(std::size_t j = 0; j < N; ++j) {
            const double t = T[i * N + j];
            m              = std::max(m, std::abs(t - T[j * N + i]));
            m = std::max(m, std::abs(t - U[reversed[i] * N + reversed[j]]));
        }
    return m;
}

} // namespace integrals::vibe_ints::testing
