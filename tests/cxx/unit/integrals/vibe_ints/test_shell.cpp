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

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <integrals/vibe_ints/shell.hpp>
#include <stdexcept>

using namespace integrals::vibe_ints;
using Catch::Matchers::WithinRel;

TEST_CASE("vibe_ints shell") {
    SECTION("n_cartesian") {
        REQUIRE(n_cartesian(0) == 1);
        REQUIRE(n_cartesian(1) == 3);
        REQUIRE(n_cartesian(2) == 6);
        REQUIRE(n_cartesian(3) == 10);
    }

    SECTION("double_factorial_odd") {
        REQUIRE(double_factorial_odd(0) == 1.0);
        REQUIRE(double_factorial_odd(1) == 1.0);
        REQUIRE(double_factorial_odd(2) == 3.0);
        REQUIRE(double_factorial_odd(3) == 15.0);
    }

    SECTION("libint_normalized_coefficients") {
        // (2 a / pi)^(3/4), whatever the raw coefficient's magnitude.
        const double s = std::pow(2.0 * 0.7 / M_PI, 0.75);
        const auto c   = libint_normalized_coefficients({{}, 0, {0.7}, {1.0}});
        const auto d   = libint_normalized_coefficients({{}, 0, {0.7}, {-3.0}});
        REQUIRE(c.size() == 1);
        REQUIRE_THAT(c[0], WithinRel(s, 1e-14));
        REQUIRE_THAT(d[0], WithinRel(-s, 1e-14));
        // A p function has another factor of 2 sqrt(a).
        const auto p = libint_normalized_coefficients({{}, 1, {0.7}, {1.0}});
        REQUIRE_THAT(p[0], WithinRel(s * 2.0 * std::sqrt(0.7), 1e-14));
    }

    SECTION("malformed shells") {
        auto bad = [](const Shell& s) {
            REQUIRE_THROWS_AS(libint_normalized_coefficients(s),
                              std::invalid_argument);
        };
        bad({{}, 0, {}, {}});
        bad({{}, 0, {1.0, 2.0}, {1.0}});
        bad({{}, max_l + 1, {1.0}, {1.0}});
        bad({{}, 0, {0.0}, {1.0}});
        bad({{}, 0, {-1.0}, {1.0}});
        bad({{}, 0, {std::nan("")}, {1.0}});
    }
}
