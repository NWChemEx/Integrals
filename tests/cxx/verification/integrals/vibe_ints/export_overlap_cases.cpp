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

/** @file export_overlap_cases.cpp
 *
 *  Writes vibe_ints' results for the systems of overlap_cases.hpp, for
 *  LeanEST's checker.
 *
 *  Usage: export_overlap_cases <cases> <direct|planned|mixed> <tau> <out.json>
 *                              [corrupt]
 *
 *  Every block of every matrix is written, those of both triangles included.
 *  The file's tolerance is not tau but error_bound(), which is what LeanEST
 *  proves about the screening plus an allowance for rounding.
 *
 *  With a fifth argument, one element is changed by three times that bound,
 *  to test that the checker rejects the file.
 */

#include "../../../testing/integrals/vibe_ints/leanest_result.hpp"
#include "../../../testing/integrals/vibe_ints/overlap_cases.hpp"
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace integrals::vibe_ints;
using namespace integrals::vibe_ints::testing;

int main(int argc, char** argv) {
    if(argc < 5) {
        std::fprintf(stderr,
                     "usage: %s cases direct|planned|mixed tau out.json "
                     "[corrupt]\n",
                     argv[0]);
        return 1;
    }
    const std::string path = argv[2];
    const double tau       = std::atof(argv[3]);
    if((path != "direct" && path != "planned" && path != "mixed") ||
       !(tau > 0.0)) {
        std::fprintf(stderr, "bad path or tau\n");
        return 1;
    }
    const bool mixed = path == "mixed";
    const OverlapOptions opts{tau, mixed,
                              path == "direct" ? Path::direct : Path::planned};
    const auto systems = overlap_cases(argv[1], tau);
    const double bound = error_bound(systems, tau, mixed);

    LeanestResult result;
    bool corrupt = argc > 5;
    for(const auto& shells : systems) {
        const auto N = nbf(shells);
        std::vector<double> S(N * N, 0.0);
        overlap_matrix(shells, S.data(), N, opts);
        if(corrupt) S.back() += 3.0 * bound;
        corrupt = false;
        std::vector<LeanestResult::index_pair> pairs;
        for(std::size_t a = 0; a < shells.size(); ++a)
            for(std::size_t b = 0; b < shells.size(); ++b)
                pairs.emplace_back(a, b);
        result.add(shells, S.data(), N, pairs);
    }
    result.write(argv[4], bound);
    std::printf("wrote %zu matrices to %s\n", systems.size(), argv[4]);
    return 0;
}
