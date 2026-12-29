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

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <integrals/vibe_ints/boys.hpp>
#include <vector>

using namespace integrals::vibe_ints::detail;

namespace {

/** F_m(T) from its power series, whose terms are positive, or, where the two
 *  differ by less than 1e-40 of the result, from its limit for large T.
 */
long double reference(int m, long double T) {
    if(T > 120.0L) {
        long double f = 0.5L * std::sqrt(std::acos(-1.0L) / T);
        for(int k = 0; k < m; ++k) f *= (2 * k + 1) / (2.0L * T);
        return f;
    }
    long double term = 1.0L / (2 * m + 1), sum = 0.0L;
    for(int k = 1; term > 1e-25L * sum; ++k) {
        sum += term;
        term *= 2.0L * T / (2 * (m + k) + 1);
    }
    return std::exp(-T) * sum;
}

/// Checks F_0 to F_L at every T, in chunks which hold values from all over.
template<int L>
void check(const std::vector<double>& T) {
    constexpr int W = 8;
    const auto n    = T.size() / W;
    double worst    = 0.0;
    for(std::size_t c = 0; c < n; ++c)
        for(std::size_t stride : {std::size_t(1), n}) {
            double t[W], f[L + 1][W];
            const std::size_t first = stride == 1 ? W * c : c;
            for(int i = 0; i < W; ++i) t[i] = T[first + i * stride];
            boys<L, W>(boys_table(), t, f);
            for(int i = 0; i < W; ++i)
                for(int m = 0; m <= L; ++m) {
                    const double r = reference(m, t[i]);
                    // What the large-T formula leaves out, over F_m.
                    const double cut =
                      t[i] < boys_max ? 0.0 : std::exp(-t[i]) / t[i] / r;
                    const double err = std::abs(f[m][i] / r - 1.0) - cut;
                    worst            = std::max(worst, err);
                }
        }
    INFO("L = " << L);
    CHECK(worst <= 32 * 0x1p-52);
}

} // namespace

TEST_CASE("vibe_ints Boys function") {
    std::vector<double> T{0.0, 1e-300, 1e-20, 1e-8};
    // Both sides of the points halfway between two grid points, and of the
    // switch to the large-T formula.
    for(double x : {0.5, 1.5, 100.5, 703.5, boys_max * boys_inv_h})
        for(double y : {x / boys_inv_h})
            for(double z : {std::nextafter(y, 0.0), y, std::nextafter(y, 1e9)})
                T.push_back(z);
    for(double x = 1e-3; x < 1e9; x *= 1.0013) T.push_back(x);
    check<0>(T);
    check<1>(T);
    check<2>(T);
    check<3>(T);
    check<4>(T);
    check<5>(T);
    check<6>(T);
}
