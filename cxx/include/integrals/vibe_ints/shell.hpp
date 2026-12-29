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
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

/** @file shell.hpp
 *
 *  Input types for the vibe_ints integrals, and libint's normalization
 *  convention.
 *
 *  A shell is given by its raw basis-set data: the contraction coefficients
 *  are exactly as they appear in the basis-set file. Normalization is part of
 *  the accuracy contract, so it is applied by vibe_ints, not by the caller.
 *  The convention is libint's default: each primitive is scaled so that its
 *  x^L component is unit-normalized, then the contraction is scaled so that
 *  the contracted x^L component has unit norm. Cartesian components are
 *  ordered with decreasing power of x, then decreasing power of y.
 *
 *  This matches LeanEST's `LeanEST/Spec/Normalization.lean`.
 */

namespace integrals::vibe_ints {

/// The largest angular momentum vibe_ints supports.
inline constexpr unsigned max_l = 3;

/// A contracted Cartesian Gaussian shell, as given by a basis set.
struct Shell {
    /// Center, in bohr.
    std::array<double, 3> center;
    /// Total angular momentum, L.
    unsigned l;
    /// Primitive exponents, in bohr^-2. All must be positive.
    std::vector<double> exponents;
    /// Raw contraction coefficients, one per exponent.
    std::vector<double> coefficients;
};

/// Number of Cartesian components of a shell with angular momentum @p l.
constexpr std::size_t n_cartesian(unsigned l) noexcept {
    return (l + 1) * (l + 2) / 2;
}

/// (2k-1)!!, with (-1)!! = 1.
constexpr double double_factorial_odd(unsigned k) noexcept {
    double r = 1.0;
    for(unsigned i = 1; i < 2 * k; i += 2) r *= i;
    return r;
}

/** @brief Applies libint's normalization convention to a shell.
 *
 *  @return The coefficients that multiply each primitive's polynomial times
 *          Gaussian, i.e., the raw coefficients with the primitive and
 *          contraction normalization folded in.
 *
 *  @throw std::invalid_argument if the shell is malformed.
 */
inline std::vector<double> libint_normalized_coefficients(const Shell& s) {
    const auto np = s.exponents.size();
    if(np == 0 || s.coefficients.size() != np)
        throw std::invalid_argument("vibe_ints: malformed shell");
    if(s.l > max_l)
        throw std::invalid_argument("vibe_ints: angular momentum too high");
    constexpr double pi15 = 5.56832799683170784528481798212; // pi^(3/2)
    const double df       = double_factorial_odd(s.l);
    const double two_l    = std::ldexp(1.0, static_cast<int>(s.l));
    std::vector<double> c(np);
    for(std::size_t k = 0; k < np; ++k) {
        const double a = s.exponents[k];
        if(!(a > 0.0))
            throw std::invalid_argument("vibe_ints: exponents must be > 0");
        const double ta = 2.0 * a;
        // N^2 = 2^L (2a)^(L+3/2) / (pi^(3/2) (2L-1)!!)
        const double n2 =
          two_l * std::pow(ta, s.l + 1) * std::sqrt(ta) / (pi15 * df);
        c[k] = s.coefficients[k] * std::sqrt(n2);
    }
    // Self-overlap of the contracted x^L component.
    double norm = 0.0;
    for(std::size_t p = 0; p < np; ++p)
        for(std::size_t q = 0; q < np; ++q) {
            const double g = s.exponents[p] + s.exponents[q];
            norm += df * pi15 * c[p] * c[q] /
                    (two_l * std::pow(g, s.l + 1) * std::sqrt(g));
        }
    const double f = 1.0 / std::sqrt(norm);
    for(auto& x : c) x *= f;
    return c;
}

} // namespace integrals::vibe_ints
