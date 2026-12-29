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
#include <bit>
#include <cmath>
#include <cstdint>

namespace integrals::vibe_ints::detail {

/** @brief exp(x) for x <= 0, written so that OpenMP SIMD loops vectorize it.
 *
 *  x = n ln 2 + r with |r| <= ln(2)/2 (Cody-Waite reduction), exp(r) from
 *  its Taylor series through r^13 (truncation error below 1e-17
 *  relative), and 2^n built from its bits. The relative error is a few
 *  units in the last place. Arguments below -708 are treated as -708, whose
 *  exponential, about 3e-308, is far below any tolerance.
 */
#pragma omp declare simd
inline double fast_exp(double x) {
    constexpr double log2e = 1.4426950408889634074;
    constexpr double ln2hi = 6.93147180369123816490e-01;
    constexpr double ln2lo = 1.90821492927058770002e-10;
    x                      = x < -708.0 ? -708.0 : x;
    const double n         = std::floor(x * log2e + 0.5);
    const double r         = (x - n * ln2hi) - n * ln2lo;
    double p               = 1.0 / 6227020800.0; // 1/13!
    p                      = p * r + 1.0 / 479001600.0;
    p                      = p * r + 1.0 / 39916800.0;
    p                      = p * r + 1.0 / 3628800.0;
    p                      = p * r + 1.0 / 362880.0;
    p                      = p * r + 1.0 / 40320.0;
    p                      = p * r + 1.0 / 5040.0;
    p                      = p * r + 1.0 / 720.0;
    p                      = p * r + 1.0 / 120.0;
    p                      = p * r + 1.0 / 24.0;
    p                      = p * r + 1.0 / 6.0;
    p                      = p * r + 0.5;
    p                      = p * r + 1.0;
    p                      = p * r + 1.0;
    const auto bits =
      static_cast<std::uint64_t>(static_cast<std::int64_t>(n) + 1023) << 52;
    return p * std::bit_cast<double>(bits);
}

} // namespace integrals::vibe_ints::detail
