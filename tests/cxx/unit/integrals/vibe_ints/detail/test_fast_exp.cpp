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
#include <integrals/vibe_ints/detail/fast_exp.hpp>
#include <vector>

using integrals::vibe_ints::detail::fast_exp;

TEST_CASE("fast_exp") {
    SECTION("zero") { REQUIRE(fast_exp(0.0) == 1.0); }

    SECTION("the whole range, scalar and vectorized") {
        // Steps of about 0.0007, and small arguments down to 1e-300.
        std::vector<double> x;
        for(int i = 0; i <= 1000000; ++i) x.push_back(-708.0 * (i / 1e6));
        for(int i = 1; i <= 300; ++i) x.push_back(-std::pow(10.0, -i));
        std::vector<double> y(x.size());
#pragma omp simd
        for(std::size_t i = 0; i < x.size(); ++i) y[i] = fast_exp(x[i]);
        double scalar = 0.0, vectorized = 0.0;
        for(std::size_t i = 0; i < x.size(); ++i) {
            const double e = std::exp(x[i]);
            scalar     = std::max(scalar, std::abs(fast_exp(x[i]) / e - 1.0));
            vectorized = std::max(vectorized, std::abs(y[i] / e - 1.0));
        }
        REQUIRE(scalar <= 4.0 * 0x1p-52);
        REQUIRE(vectorized <= 4.0 * 0x1p-52);
    }

    SECTION("arguments below the range") {
        for(double x : {-709.0, -1e4, -1e300}) {
            REQUIRE(fast_exp(x) > 0.0);
            REQUIRE(fast_exp(x) < 1e-307);
        }
    }
}
