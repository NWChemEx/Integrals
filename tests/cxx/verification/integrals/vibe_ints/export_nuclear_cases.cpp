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

/** @file export_nuclear_cases.cpp
 *
 *  Writes vibe_ints' results for the systems of nuclear_cases.hpp, for
 *  LeanEST's checker.
 *
 *  Usage: export_nuclear_cases <cases> <tau> <out.json> [corrupt]
 *
 *  The file's tolerance is nuclear_error_bound(). With a fourth argument, one
 *  element is changed by three times that bound, to test that the checker
 *  rejects the file.
 */

#include "../../../testing/integrals/vibe_ints/leanest_result.hpp"
#include "../../../testing/integrals/vibe_ints/nuclear_cases.hpp"
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace integrals::vibe_ints;
using namespace integrals::vibe_ints::testing;

int main(int argc, char** argv) {
    const double tau = argc < 4 ? 0.0 : std::atof(argv[2]);
    if(!(tau > 0.0)) {
        std::fprintf(stderr, "usage: %s cases tau out.json [corrupt]\n",
                     argv[0]);
        return 1;
    }
    const auto systems = nuclear_cases(argv[1], tau);
    const double bound = nuclear_error_bound(systems, tau);

    LeanestResult result;
    bool corrupt = argc > 4;
    for(const auto& shells : systems) {
        const auto N = nbf(shells);
        std::vector<double> V(N * N, 0.0);
        nuclear_matrix(shells, nuclei, V.data(), N, {tau});
        if(corrupt) V.back() += 3.0 * bound;
        corrupt = false;
        std::vector<LeanestResult::index_pair> pairs;
        for(std::size_t a = 0; a < shells.size(); ++a)
            for(std::size_t b = 0; b < shells.size(); ++b)
                pairs.emplace_back(a, b);
        result.add(shells, V.data(), N, pairs);
    }
    result.write(argv[3], bound, "nuclear", nuclei);
    std::printf("wrote %zu matrices to %s\n", systems.size(), argv[3]);
    return 0;
}
